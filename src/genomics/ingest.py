"""Phase 1: VCF text → typed bronze table + quarantine, and sample metadata.

Flow for one VCF file:

    header (plain Python)        → sample names, reference build (checked: Q1)
    spark.read.text              → one row per line: value, source_file
    split + try_cast + tag       → malformed_reason is null for good lines
        good → bronze_variants   (one row per variant; genotypes kept as an array)
        bad  → quarantine        (raw line, source file, reason)       (Q3)

Design choices:
- Read as text, not CSV: the ``##`` header lines and the per-file sample columns
  don't fit a fixed CSV schema, and CSV parse modes would null or drop bad lines.
- ``try_cast`` and ``get`` instead of ``cast`` and ``[i]``: Spark 4 runs in ANSI
  mode, where one bad value or a short line would *fail the whole job*. Nulls let
  us route the line to quarantine instead.
- Genotypes stay an array in bronze (close to the source, ~3,200x fewer rows).
  ``explode_genotypes`` produces the long form when it is needed.
- Malformed lines are counted by aggregating the written quarantine table, not by
  an accumulator: accumulators updated in transformations can over-count.
"""

from __future__ import annotations

import argparse
import gzip
from dataclasses import dataclass
from pathlib import Path

from pyspark.sql import DataFrame, SparkSession
from pyspark.sql import functions as F

from genomics.reference import detect_build

FIXED_COLUMNS = 9  # CHROM POS ID REF ALT QUAL FILTER INFO FORMAT; samples start at the 10th

BRONZE_COLUMNS = [
    ("chrom", "string"),
    ("pos", "int"),
    ("id", "string"),
    ("ref", "string"),
    ("alt", "string"),
    ("qual", "double"),
    ("filter", "string"),
    ("info", "string"),
    ("format", "string"),
    ("genotypes", "array<string>"),
    ("reference_build", "string"),
    ("source_file", "string"),
]

QUARANTINE_COLUMNS = [
    ("raw_line", "string"),
    ("source_file", "string"),
    ("malformed_reason", "string"),
    ("n_fields", "int"),
]

SAMPLE_COLUMNS = [
    ("sample_id", "string"),
    ("family_id", "string"),
    ("father_id", "string"),
    ("mother_id", "string"),
    ("sex", "int"),
    ("population", "string"),
    ("super_population", "string"),
]


class BuildMismatchError(ValueError):
    """The file's reference build is not the one this pipeline run expects (Q1)."""


@dataclass(frozen=True)
class IngestConfig:
    expected_build: str = "GRCh38"
    allow_unknown_build: bool = False  # True only for files with no usable header signal
    # A .vcf.gz is read by ONE task (gzip isn't splittable); spread the rows out
    # before the per-line parsing work.
    n_partitions: int = 8


@dataclass(frozen=True)
class VcfHeader:
    meta: list[str]
    samples: list[str]
    build: str | None


@dataclass(frozen=True)
class IngestResult:
    n_good: int
    n_quarantined: int
    n_samples: int
    build: str


# --------------------------------------------------------------------------- header


def read_header(path: str | Path) -> VcfHeader:
    """Read meta lines and sample names with plain Python, stopping at ``#CHROM``.

    The header is tiny and at the top of the file, so this is far cheaper than a
    Spark scan, which would have to decompress the whole file.
    """
    path = str(path)
    opener = gzip.open if path.endswith(".gz") else open
    meta: list[str] = []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("##"):
                meta.append(line)
            elif line.startswith("#CHROM"):
                samples = line.split("\t")[FIXED_COLUMNS:]
                return VcfHeader(meta=meta, samples=samples, build=detect_build(meta))
            else:
                break
    raise ValueError(f"{path}: no #CHROM header line before the first record")


def check_build(header: VcfHeader, cfg: IngestConfig) -> str:
    """Refuse the file unless its build matches the run's expected build (Q1)."""
    if header.build is None:
        if cfg.allow_unknown_build:
            return cfg.expected_build
        raise BuildMismatchError("Reference build not detectable from header")
    if header.build != cfg.expected_build:
        raise BuildMismatchError(f"File is {header.build}, pipeline expects {cfg.expected_build}")
    return header.build


# --------------------------------------------------------------------------- records


def read_vcf_lines(spark: SparkSession, path: str | Path) -> DataFrame:
    """Every line as text, with the file it came from (lineage).

    ``read.text`` has a fixed schema (one STRING column ``value``), so nothing is
    inferred. ``_metadata.file_path`` is the hidden file-metadata column.
    """
    return spark.read.text(str(path)).select(
        "value", F.col("_metadata.file_path").alias("source_file")
    )


def split_records(
    lines: DataFrame, header: VcfHeader, build: str, cfg: IngestConfig = IngestConfig()
) -> tuple[DataFrame, DataFrame]:
    """Split data lines into (bronze, quarantine). Every data line lands in exactly one."""
    n_samples = len(header.samples)
    expected_fields = FIXED_COLUMNS + n_samples

    fields = F.split("value", "\t")
    tagged = (
        lines.filter(~F.col("value").startswith("#"))
        .repartition(cfg.n_partitions)
        .withColumn("fields", fields)
        .withColumn("n_fields", F.size("fields"))
        # get() returns null out of range; [i] would raise under ANSI mode.
        .withColumn("pos", F.get("fields", 1).try_cast("int"))
        .withColumn(
            "malformed_reason",
            F.when(F.col("n_fields") < expected_fields, "too_few_columns")
            .when(F.col("n_fields") > expected_fields, "extra_columns")
            .when(F.col("pos").isNull(), "non_numeric_pos"),
        )
    )

    good = tagged.filter(F.col("malformed_reason").isNull()).select(
        F.get("fields", 0).alias("chrom"),
        "pos",
        F.get("fields", 2).alias("id"),
        F.get("fields", 3).alias("ref"),
        F.get("fields", 4).alias("alt"),  # multi-allelic stays "A,T" until phase 2
        F.get("fields", 5).try_cast("double").alias("qual"),  # "." → null, legal in VCF
        F.get("fields", 6).alias("filter"),
        F.get("fields", 7).alias("info"),
        F.get("fields", 8).alias("format"),
        F.slice("fields", FIXED_COLUMNS + 1, n_samples).alias("genotypes"),  # 1-based start
        F.lit(build).alias("reference_build"),
        "source_file",
    )
    quarantine = tagged.filter(F.col("malformed_reason").isNotNull()).select(
        F.col("value").alias("raw_line"), "source_file", "malformed_reason", "n_fields"
    )
    return good, quarantine


def explode_genotypes(bronze: DataFrame, samples: list[str]) -> DataFrame:
    """Wide → long: one row per (variant, sample).

    posexplode gives each genotype its position (0 = first sample column); a
    broadcast join to the header's sample list turns positions into sample IDs.
    The sample list is tiny, so broadcasting it avoids shuffling the huge side.
    """
    spark = bronze.sparkSession
    sample_index = spark.createDataFrame(
        list(enumerate(samples)), "sample_index INT, sample_id STRING"
    )
    long = bronze.select(
        "chrom",
        "pos",
        "ref",
        "alt",
        "reference_build",
        F.posexplode("genotypes").alias("sample_index", "gt"),
    )
    return long.join(F.broadcast(sample_index), "sample_index").drop("sample_index")


def ingest_vcf(
    spark: SparkSession, vcf_path: str | Path, out_dir: str | Path, cfg: IngestConfig = IngestConfig()
) -> IngestResult:
    """Write bronze_variants/ and quarantine/ under out_dir as Parquet.

    Idempotent: both outputs use overwrite mode, so a rerun replaces, never appends.
    Counts come from reading the written tables back: exact, and no accumulator.
    """
    header = read_header(vcf_path)
    build = check_build(header, cfg)  # before any Spark work: fail fast on the wrong build
    good, quarantine = split_records(read_vcf_lines(spark, vcf_path), header, build, cfg)

    out = Path(out_dir)
    good.write.mode("overwrite").parquet(str(out / "bronze_variants"))
    quarantine.write.mode("overwrite").parquet(str(out / "quarantine"))

    return IngestResult(
        n_good=spark.read.parquet(str(out / "bronze_variants")).count(),
        n_quarantined=spark.read.parquet(str(out / "quarantine")).count(),
        n_samples=len(header.samples),
        build=build,
    )


# --------------------------------------------------------------------------- samples


def load_samples_1kg(spark: SparkSession, populations_path: str | Path) -> DataFrame:
    """1000 Genomes ``20130606_g1k_3202_samples_ped_population.txt``.

    SPACE-separated (not tab), with a header. FAILFAST: metadata is small and must
    be perfect, so a bad line should stop the run rather than become nulls.
    """
    df = spark.read.csv(
        str(populations_path),
        sep=" ",
        header=True,
        mode="FAILFAST",
        schema=(
            "family_id STRING, sample_id STRING, father_id STRING, mother_id STRING, "
            "sex INT, population STRING, super_population STRING"
        ),
    )
    return _normalise_samples(df)


def load_samples_synthetic(
    spark: SparkSession, samples_path: str | Path, pedigree_path: str | Path
) -> DataFrame:
    """Synthetic generator output: tab-separated samples.tsv + pedigree.ped."""
    meta = spark.read.csv(
        str(samples_path),
        sep="\t",
        header=True,
        mode="FAILFAST",
        schema="sample_id STRING, family_id STRING, population STRING, super_population STRING, sex INT",
    )
    ped = spark.read.csv(
        str(pedigree_path),
        sep="\t",
        header=True,
        mode="FAILFAST",
        schema=(
            "family_id STRING, sample_id STRING, father_id STRING, mother_id STRING, "
            "sex INT, phenotype INT"
        ),
    )
    joined = meta.join(ped.select("sample_id", "father_id", "mother_id"), "sample_id", "left")
    return _normalise_samples(joined)


def _normalise_samples(df: DataFrame) -> DataFrame:
    """One internal schema for both sources; PED's "0" (unknown parent) → null."""

    def parent(c: str):
        return F.when(F.col(c) == "0", None).otherwise(F.col(c)).alias(c)

    return df.select(
        "sample_id",
        "family_id",
        parent("father_id"),
        parent("mother_id"),
        "sex",
        "population",
        "super_population",
    )


# --------------------------------------------------------------------------- CLI


def main(argv: list[str] | None = None) -> None:
    from genomics.spark import get_spark

    parser = argparse.ArgumentParser(description="Ingest one VCF into bronze + quarantine.")
    parser.add_argument("vcf", type=Path)
    parser.add_argument("--out", type=Path, default=Path("data/lake"))
    parser.add_argument("--build", default=IngestConfig.expected_build)
    parser.add_argument("--partitions", type=int, default=IngestConfig.n_partitions)
    args = parser.parse_args(argv)

    cfg = IngestConfig(expected_build=args.build, n_partitions=args.partitions)
    result = ingest_vcf(get_spark(), args.vcf, args.out, cfg)
    print(result)


if __name__ == "__main__":
    main()

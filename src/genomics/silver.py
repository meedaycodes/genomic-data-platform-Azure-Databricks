"""Phase 2: bronze variants → silver variants + silver genotype calls.

Flow:

    bronze_variants (Parquet)
      → build guard            one build, the expected one, before any work   (Q1)
      → width guard            genotype array size == number of samples
      → normalise chrom        "chr22" → "22": the key ignores naming style
      → split multi-allelic    ALT "T,G" → two rows; genotypes downcoded
      → dedup on key           row_number over (chrom, pos, ref, alt)          (Q2)
    silver_variants            one row per (chrom, pos, ref, alt), biallelic
      → explode + derive       one row per (variant, sample)
    silver_genotypes           gt, alt_count (null when missing), is_called    (sets up Q7)

Both silver tables are written partitioned by chrom (see ``genomics.store``).

Design choices:
- The build guard *fails*, never filters. A table holding two builds is an upstream
  bug; filtering would silently drop rows and shrink every count downstream.
- Dedup is deterministic: QUAL DESC, then a hash of the genotypes, then the remaining
  columns. Same input → same winner, whatever the partitioning or row order.
  ``dropDuplicates(key)`` keeps an arbitrary row, which can differ between runs.
- Downcoding (for ALT number k): allele k → 1, any other ALT → 0, missing stays
  missing. Each output row is then an ordinary biallelic site, so downstream code
  only ever sees 0, 1 and ".".
- Missing is never 0. ``./.`` gets ``alt_count = null``, so averages and frequencies
  skip it instead of counting it as two REF alleles (4/16 instead of 4/12).
- INFO is copied unchanged and is NOT split. Per-allele INFO fields (AC, AF) on a
  split row still describe the original multi-allelic record; recompute, don't reuse.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

from pyspark.sql import Column, DataFrame, SparkSession, Window
from pyspark.sql import functions as F

from genomics.ingest import (
    BRONZE_COLUMNS,
    BuildMismatchError,
    explode_genotypes,
    read_header,
)
from genomics.store import read_table, write_partitioned

VARIANT_KEY = ["chrom", "pos", "ref", "alt"]
PARTITION_BY = ["chrom"]  # folders chrom=22/ etc.: queries filter by chromosome

SILVER_VARIANT_COLUMNS = [
    ("chrom", "string"),
    ("pos", "int"),
    ("id", "string"),
    ("ref", "string"),
    ("alt", "string"),  # always a single allele in silver
    ("alt_index", "int"),  # which ALT of the original record this row is (1-based)
    ("n_alts", "int"),  # how many ALTs the original record had (>1 = was multi-allelic)
    ("qual", "double"),
    ("filter", "string"),
    ("info", "string"),
    ("genotypes", "array<string>"),  # GT only, downcoded to 0 / 1 / .
    ("reference_build", "string"),
    ("source_file", "string"),
]

SILVER_GENOTYPE_COLUMNS = [
    ("chrom", "string"),
    ("pos", "int"),
    ("ref", "string"),
    ("alt", "string"),
    ("reference_build", "string"),
    ("sample_id", "string"),
    ("gt", "string"),
    ("alt_count", "int"),  # 0, 1, 2 copies of ALT; null when not called
    ("is_called", "boolean"),
]


class SampleMismatchError(ValueError):
    """Genotype arrays don't line up with the sample list (positions would be lost)."""


@dataclass(frozen=True)
class SilverConfig:
    expected_build: str = "GRCh38"


@dataclass(frozen=True)
class SilverResult:
    n_bronze: int
    n_variants: int
    n_genotypes: int
    build: str


# --------------------------------------------------------------------------- guards


def assert_single_build(df: DataFrame, expected: str) -> str:
    """Q1: fail unless every row's ``reference_build`` equals ``expected``.

    Call this on BOTH sides before any join on position: a join across builds
    raises no error, it just matches the wrong rows. Runs a small Spark job (a
    distinct over one column; Parquet reads only that column).
    """
    found = [r.reference_build for r in df.select("reference_build").distinct().collect()]
    unexpected = sorted(str(b) for b in found if b != expected)
    if unexpected:
        kind = "Mixed builds" if expected in found else "Wrong build"
        raise BuildMismatchError(f"{kind}: expected only {expected}, found {unexpected}")
    return expected


def assert_genotype_width(df: DataFrame, n_samples: int) -> None:
    """Every genotype array must have one entry per sample.

    Why: ``explode_genotypes`` maps positions to sample IDs with an inner join, so a
    position with no matching sample would be dropped silently.
    """
    if df.filter(F.size("genotypes") != n_samples).limit(1).count():
        raise SampleMismatchError(f"Some genotype arrays are not {n_samples} entries long")


# --------------------------------------------------------------------------- transforms


def normalise_chrom(df: DataFrame) -> DataFrame:
    """"chr22" and "22" name the same chromosome; strip the prefix so the key matches.

    Naming style is NOT the build (the build guard handles that), so this is safe.
    """
    return df.withColumn("chrom", F.regexp_replace("chrom", "(?i)^chr", ""))


def downcode_genotype(gt: Column, k: Column) -> Column:
    """One sample's genotype, rewritten for ALT number ``k``.

    "1/2" for k=2 → "0/1"; for k=1 → "0/1" (unphased, so sorted low/high).
    "2|0" for k=2 → "1|0" (phased: order is meaningful, kept). "./." stays "./.".
    """
    call = F.substring_index(gt, ":", 1)  # GT is the first FORMAT field; drop the rest
    alleles = F.transform(
        F.split(call, "[/|]"),
        lambda a: F.when(a == ".", ".").when(a == k.cast("string"), "1").otherwise("0"),
    )
    # array_join takes a literal separator, so choose it with when/otherwise.
    return F.when(call.contains("|"), F.array_join(alleles, "|")).otherwise(
        F.array_join(F.array_sort(alleles), "/")
    )


def split_multiallelic(df: DataFrame) -> DataFrame:
    """One row per ALT allele. Biallelic rows pass through (k=1, genotypes unchanged)."""
    alts = F.split("alt", ",")
    exploded = df.select(
        "*",
        F.size(alts).alias("n_alts"),
        F.posexplode(alts).alias("alt_pos", "alt_single"),  # pos is 0-based
    )
    return (
        exploded.withColumn("alt_index", F.col("alt_pos") + 1)
        .withColumn("alt", F.col("alt_single"))
        .withColumn(
            "genotypes",
            # transform over the array; the lambda can see this row's alt_index.
            F.transform("genotypes", lambda g: downcode_genotype(g, F.col("alt_index"))),
        )
        .select(*[name for name, _ in SILVER_VARIANT_COLUMNS])
    )


def dedup_variants(df: DataFrame) -> DataFrame:
    """Q2: exactly one row per (chrom, pos, ref, alt), chosen deterministically.

    Highest QUAL wins (nulls last). On a tie, a hash of the genotypes gives a fixed,
    arbitrary-but-stable order; the remaining columns break any tie that is left, so
    the winner never depends on row order or partitioning. partitionBy shuffles rows
    so each key's copies meet in one task.
    """
    order = Window.partitionBy(*VARIANT_KEY).orderBy(
        F.col("qual").desc_nulls_last(),
        F.sha2(F.array_join("genotypes", "\t"), 256),
        "alt_index",
        "n_alts",
        "filter",
        "info",
        "id",
        "source_file",
    )
    return df.withColumn("_rn", F.row_number().over(order)).filter("_rn = 1").drop("_rn")


def to_silver_variants(bronze: DataFrame) -> DataFrame:
    """Bronze rows → silver variant rows (no guards; see ``build_silver``)."""
    return dedup_variants(split_multiallelic(normalise_chrom(bronze)))


def genotype_calls(variants: DataFrame, samples: list[str]) -> DataFrame:
    """Long form: one row per (variant, sample) with alt_count and is_called.

    A call is "called" only if every allele is known; "./1" counts as missing.
    """
    long = explode_genotypes(variants, samples)
    alleles = F.split("gt", "[/|]")
    is_called = ~F.exists(alleles, lambda a: a == ".")
    alt_count = F.when(is_called, F.size(F.filter(alleles, lambda a: a == "1")))
    return long.select(
        *VARIANT_KEY,
        "reference_build",
        "sample_id",
        "gt",
        alt_count.cast("int").alias("alt_count"),  # when() without otherwise → null
        is_called.alias("is_called"),
    )


# --------------------------------------------------------------------------- pipeline


def build_silver(
    spark: SparkSession,
    lake_dir: str | Path,
    samples: list[str],
    cfg: SilverConfig = SilverConfig(),
) -> SilverResult:
    """Read ``bronze_variants/``, write ``silver_variants/`` and ``silver_genotypes/``.

    ``samples`` is the VCF header's sample order: bronze stores genotypes by
    position, so the order is what turns position 3 into a sample ID.

    Idempotent: dynamic partition overwrite, so a rerun replaces this chromosome's
    folders and leaves other chromosomes alone (Q8). Guards run before any write.
    """
    lake = Path(lake_dir)
    bronze = read_table(spark, lake / "bronze_variants", BRONZE_COLUMNS)
    build = assert_single_build(bronze, cfg.expected_build)
    assert_genotype_width(bronze, len(samples))

    variants_path = lake / "silver_variants"
    genotypes_path = lake / "silver_genotypes"
    write_partitioned(to_silver_variants(bronze), variants_path, PARTITION_BY)

    # Read the written table back instead of reusing the DataFrame: the genotype
    # step then starts from files, not by re-running the split + window shuffle.
    # read_table also keeps chrom a STRING (a bare read would infer INT from chrom=22).
    variants = read_table(spark, variants_path, SILVER_VARIANT_COLUMNS)
    write_partitioned(genotype_calls(variants, samples), genotypes_path, PARTITION_BY)

    return SilverResult(
        n_bronze=bronze.count(),
        n_variants=variants.count(),
        n_genotypes=read_table(spark, genotypes_path, SILVER_GENOTYPE_COLUMNS).count(),
        build=build,
    )


# --------------------------------------------------------------------------- CLI


def main(argv: list[str] | None = None) -> None:
    from genomics.spark import get_spark

    parser = argparse.ArgumentParser(description="Bronze → silver variants and genotypes.")
    parser.add_argument("lake", type=Path, help="directory holding bronze_variants/")
    parser.add_argument("--vcf", type=Path, required=True, help="source VCF (for sample order)")
    parser.add_argument("--build", default=SilverConfig.expected_build)
    args = parser.parse_args(argv)

    samples = read_header(args.vcf).samples
    result = build_silver(get_spark(), args.lake, samples, SilverConfig(args.build))
    print(result)


if __name__ == "__main__":
    main()

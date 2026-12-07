"""Phase 2: silver guarantees.

Q1 (build guard) and Q2 (one row per variant key) use hand-made rows for exact
edge cases, and the synthetic manifest for "finds exactly the planted defects".
"""

from types import SimpleNamespace

import pytest
from pyspark.sql import functions as F

from genomics.ingest import (
    BRONZE_COLUMNS,
    BuildMismatchError,
    IngestConfig,
    ingest_vcf,
    read_header,
)
from genomics.silver import (
    SILVER_GENOTYPE_COLUMNS,
    SILVER_VARIANT_COLUMNS,
    SampleMismatchError,
    assert_single_build,
    build_silver,
    genotype_calls,
    to_silver_variants,
)
from genomics.store import read_table
from genomics.synthetic import GeneratorConfig, generate

BRONZE_DDL = ", ".join(f"{name} {dtype}" for name, dtype in BRONZE_COLUMNS)
DEFAULT_ROW = {
    "chrom": "chr22",
    "pos": 100,
    "id": ".",
    "ref": "A",
    "alt": "T",
    "qual": 50.0,
    "filter": "PASS",
    "info": ".",
    "format": "GT",
    "genotypes": ["0/1"],
    "reference_build": "GRCh38",
    "source_file": "f.vcf",
}


def bronze(spark, *overrides):
    """Hand-made bronze rows: each argument is a dict of fields that differ from DEFAULT_ROW."""
    rows = [{**DEFAULT_ROW, **o} for o in overrides]
    return spark.createDataFrame(
        [tuple(r[name] for name, _ in BRONZE_COLUMNS) for r in rows], BRONZE_DDL
    )


@pytest.fixture(scope="module")
def lake(spark, tmp_path_factory):
    """Synthetic VCF → bronze (Phase 1) → silver, once for the module."""
    src = tmp_path_factory.mktemp("synthetic")
    manifest = generate(src, GeneratorConfig(n_variants=200, n_trios=3, n_unrelated=4))
    vcf = src / manifest["files"]["vcf"]
    lake_dir = tmp_path_factory.mktemp("lake")
    ingest_vcf(spark, vcf, lake_dir, IngestConfig(n_partitions=4))
    samples = read_header(vcf).samples
    result = build_silver(spark, lake_dir, samples)
    return SimpleNamespace(
        vcf=vcf,
        dir=lake_dir,
        manifest=manifest,
        samples=samples,
        result=result,
        bronze=read_table(spark, lake_dir / "bronze_variants", BRONZE_COLUMNS),
        variants=read_table(spark, lake_dir / "silver_variants", SILVER_VARIANT_COLUMNS),
        genotypes=read_table(spark, lake_dir / "silver_genotypes", SILVER_GENOTYPE_COLUMNS),
    )


# ----------------------------------------------------------------- Q1: build guard


def test_q1_single_matching_build_passes(spark):
    assert assert_single_build(bronze(spark, {}, {"pos": 200}), "GRCh38") == "GRCh38"


def test_q1_mixed_builds_fail_rather_than_filter(spark):
    df = bronze(spark, {}, {"reference_build": "GRCh37"})
    with pytest.raises(BuildMismatchError, match="Mixed builds.*GRCh37"):
        assert_single_build(df, "GRCh38")


def test_q1_wrong_build_fails(spark):
    with pytest.raises(BuildMismatchError, match="Wrong build"):
        assert_single_build(bronze(spark, {"reference_build": "GRCh37"}), "GRCh38")


def test_q1_unknown_build_fails(spark):
    with pytest.raises(BuildMismatchError):
        assert_single_build(bronze(spark, {"reference_build": None}), "GRCh38")


def test_q1_build_silver_refuses_before_writing_anything(spark, tmp_path):
    bronze(spark, {"reference_build": "GRCh37"}).write.parquet(str(tmp_path / "bronze_variants"))
    with pytest.raises(BuildMismatchError):
        build_silver(spark, tmp_path, samples=["S0"])
    assert not (tmp_path / "silver_variants").exists()


# ----------------------------------------------------------------- Q2: one row per key


def test_q2_one_row_per_variant_key(lake):
    per_key = lake.variants.groupBy("chrom", "pos", "ref", "alt").count()
    assert per_key.filter("count > 1").count() == 0


def test_q2_each_planted_duplicate_keeps_its_highest_qual_copy(lake):
    dups = lake.manifest["defects"]["duplicates"]
    assert {d["kind"] for d in dups} == {"exact", "conflicting_qual"}  # premise
    for d in dups:
        at = (F.col("pos") == d["pos"]) & (F.col("ref") == d["ref"]) & (F.col("alt") == d["alt"])
        copies = [r.qual for r in lake.bronze.filter(at).collect()]
        assert len(copies) == 2  # premise: bronze really holds both copies
        kept = lake.variants.filter(at).collect()
        assert len(kept) == 1
        assert kept[0].qual == max(copies)


def test_q2_tie_on_qual_gives_the_same_winner_in_any_order(spark):
    a = {"qual": 50.0, "genotypes": ["0/1", "0/0"], "source_file": "a.vcf"}
    b = {"qual": 50.0, "genotypes": ["1/1", "0/0"], "source_file": "b.vcf"}
    first = to_silver_variants(bronze(spark, a, b)).collect()
    second = to_silver_variants(bronze(spark, b, a).repartition(3)).collect()
    assert len(first) == 1
    assert first == second


def test_q2_result_does_not_depend_on_partitioning(lake):
    one = to_silver_variants(lake.bronze.repartition(1)).orderBy("pos", "alt").collect()
    many = to_silver_variants(lake.bronze.repartition(7)).orderBy("pos", "alt").collect()
    assert one == many


# ----------------------------------------------------------------- multi-allelic split


def test_split_adds_one_row_per_extra_alt(lake):
    multi = lake.manifest["defects"]["multi_allelic"]
    assert multi  # premise: the sample data has at least one multi-allelic site
    extra = sum(len(m["alt"].split(",")) - 1 for m in multi)
    assert lake.variants.count() == lake.manifest["variants_distinct"] + extra
    assert lake.variants.filter("alt LIKE '%,%'").count() == 0


def test_downcoding_rewrites_genotypes_per_alt(spark):
    row = {"alt": "T,G", "genotypes": ["0/2", "1/2", "1|1", "./.", "2|0", "1"]}
    by_alt = {r.alt: r for r in to_silver_variants(bronze(spark, row)).collect()}
    # ALT 1 (T): allele 1 → 1, allele 2 → 0. "1/2" becomes "1/0", sorted to "0/1".
    assert by_alt["T"].genotypes == ["0/0", "0/1", "1|1", "./.", "0|0", "1"]
    assert by_alt["T"].alt_index == 1
    # ALT 2 (G): allele 2 → 1, allele 1 → 0. Phased "2|0" keeps its order: "1|0".
    assert by_alt["G"].genotypes == ["0/1", "0/1", "0|0", "./.", "1|0", "0"]
    assert by_alt["G"].n_alts == 2


def test_chrom_prefix_is_normalised(spark):
    rows = to_silver_variants(bronze(spark, {"chrom": "chr22"}, {"chrom": "22"})).collect()
    assert [r.chrom for r in rows] == ["22"]  # same key → deduplicated to one row


def test_silver_schemas_are_explicit(lake):
    assert lake.variants.dtypes == SILVER_VARIANT_COLUMNS
    assert lake.genotypes.dtypes == SILVER_GENOTYPE_COLUMNS


# ----------------------------------------------------------------- missing ≠ 0


def test_missing_genotypes_become_null_not_zero(lake):
    """Oracle: count ./. in the raw file with plain Python, once per distinct key,
    times the number of ALTs (a split site repeats its missing calls per ALT)."""
    n = len(lake.samples)
    per_key = {}
    for line in lake.vcf.read_text().splitlines():
        f = line.split("\t")
        if line.startswith("#") or len(f) != 9 + n or not f[1].isdigit():
            continue  # header or malformed (quarantined in Phase 1)
        per_key[(f[1], f[3], f[4])] = sum(g == "./." for g in f[9:]) * len(f[4].split(","))
    expected = sum(per_key.values())

    missing = lake.genotypes.filter("NOT is_called")
    assert missing.count() == expected
    assert missing.filter("alt_count IS NOT NULL").count() == 0
    assert lake.genotypes.filter("is_called AND alt_count IS NULL").count() == 0


def test_allele_frequency_skips_missing_calls(spark):
    """3×0/0, 2×0/1, 1×1/1, 2×./. → 4 ALT copies out of 12 seen (not 16)."""
    gts = ["0/0"] * 3 + ["0/1"] * 2 + ["1/1"] + ["./."] * 2
    samples = [f"S{i}" for i in range(len(gts))]
    calls = genotype_calls(to_silver_variants(bronze(spark, {"genotypes": gts})), samples)
    row = calls.agg(
        F.sum("alt_count").alias("alt"),
        F.sum(F.col("is_called").cast("int")).alias("called"),
        F.count("*").alias("all"),
    ).first()
    assert row.alt / (2 * row.called) == pytest.approx(4 / 12)  # correct
    assert row.alt / (2 * row.all) == pytest.approx(4 / 16)  # the bug we avoid


# ----------------------------------------------------------------- guards and rerun


def test_genotype_width_must_match_sample_count(spark, tmp_path):
    bronze(spark, {"genotypes": ["0/1"]}).write.parquet(str(tmp_path / "bronze_variants"))
    with pytest.raises(SampleMismatchError):
        build_silver(spark, tmp_path, samples=["S0", "S1"])


def test_rerun_gives_same_result(spark, lake, tmp_path):
    # Own lake: a rerun deletes old files, which would break the shared fixture's
    # DataFrames (they remember the file list they were created with).
    ingest_vcf(spark, lake.vcf, tmp_path, IngestConfig(n_partitions=4))
    first = build_silver(spark, tmp_path, lake.samples)
    assert build_silver(spark, tmp_path, lake.samples) == first == lake.result
    assert first.n_genotypes == first.n_variants * len(lake.samples)

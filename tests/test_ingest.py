"""Phase 1: ingest guarantees, checked against the synthetic manifest (ground truth)."""

import pytest

from genomics.ingest import (
    BRONZE_COLUMNS,
    SAMPLE_COLUMNS,
    BuildMismatchError,
    IngestConfig,
    check_build,
    explode_genotypes,
    ingest_vcf,
    load_samples_1kg,
    load_samples_synthetic,
    read_header,
    read_vcf_lines,
    split_records,
)
from genomics.synthetic import GeneratorConfig, generate

CFG = IngestConfig(n_partitions=4)


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    out = tmp_path_factory.mktemp("synthetic")
    manifest = generate(out, GeneratorConfig(n_variants=200, n_trios=3, n_unrelated=4))
    return out, manifest


@pytest.fixture(scope="module")
def parsed(spark, synthetic):
    out, manifest = synthetic
    vcf = out / manifest["files"]["vcf"]
    header = read_header(vcf)
    good, bad = split_records(read_vcf_lines(spark, vcf), header, "GRCh38", CFG)
    return header, good, bad


def raw_data_line_count(path):
    """Independent oracle: count non-header lines with plain Python."""
    return sum(1 for line in path.read_text().splitlines() if not line.startswith("#"))


# ----------------------------------------------------------------- Q3: nothing lost


def test_q3_every_data_line_is_either_bronze_or_quarantined(synthetic, parsed):
    out, manifest = synthetic
    _, good, bad = parsed
    total = raw_data_line_count(out / manifest["files"]["vcf"])
    assert good.count() + bad.count() == total
    assert good.count() == manifest["records_well_formed"]


def test_quarantine_reasons_match_planted_defects(synthetic, parsed):
    _, manifest = synthetic
    _, _, bad = parsed
    found = sorted(r.malformed_reason for r in bad.select("malformed_reason").collect())
    expected = sorted(m["kind"] for m in manifest["defects"]["malformed_lines"])
    assert found == expected


def test_quarantine_keeps_raw_line_and_source(parsed):
    _, _, bad = parsed
    for row in bad.collect():
        assert row.raw_line
        assert row.source_file.endswith(".vcf")


# ----------------------------------------------------------------- schema and parsing


def test_bronze_has_explicit_schema(parsed):
    _, good, _ = parsed
    assert good.dtypes == BRONZE_COLUMNS


def test_genotype_array_has_one_entry_per_sample(parsed):
    header, good, _ = parsed
    sizes = {r.n for r in good.selectExpr("size(genotypes) AS n").distinct().collect()}
    assert sizes == {len(header.samples)}


def test_explode_maps_positions_to_the_right_samples(synthetic, parsed):
    """A planted Mendelian error must show parents 0/0 and child 1/1 after exploding."""
    _, manifest = synthetic
    header, good, _ = parsed
    err = manifest["defects"]["mendelian_errors"][0]
    rows = (
        explode_genotypes(good, header.samples)
        .filter(f"pos = {err['pos']}")
        .filter(f"sample_id IN ('{err['child']}', '{err['father']}', '{err['mother']}')")
        .collect()
    )
    gt = {r.sample_id: r.gt for r in rows}
    assert gt == {err["father"]: "0/0", err["mother"]: "0/0", err["child"]: "1/1"}


# ----------------------------------------------------------------- Q1: build guard


def test_main_file_is_detected_as_grch38(synthetic):
    out, manifest = synthetic
    assert read_header(out / manifest["files"]["vcf"]).build == "GRCh38"


def test_wrong_build_file_is_refused(synthetic):
    out, manifest = synthetic
    header = read_header(out / manifest["files"]["vcf_wrong_build"])
    assert header.build == "GRCh37"
    with pytest.raises(BuildMismatchError):
        check_build(header, IngestConfig(expected_build="GRCh38"))


# ----------------------------------------------------------------- Q8: rerun


def test_ingest_rerun_gives_same_counts(spark, synthetic, tmp_path):
    out, manifest = synthetic
    vcf = out / manifest["files"]["vcf"]
    first = ingest_vcf(spark, vcf, tmp_path, CFG)
    second = ingest_vcf(spark, vcf, tmp_path, CFG)  # overwrite, not append
    assert first == second
    assert first.n_good == manifest["records_well_formed"]
    assert first.n_quarantined == len(manifest["defects"]["malformed_lines"])


# ----------------------------------------------------------------- samples


def test_synthetic_samples_load_with_internal_schema(spark, synthetic):
    out, manifest = synthetic
    df = load_samples_synthetic(spark, out / "samples.tsv", out / "pedigree.ped")
    assert df.dtypes == SAMPLE_COLUMNS
    assert df.count() == manifest["n_samples"]
    assert df.filter("father_id IS NOT NULL").count() == manifest["n_trios"]


def test_1kg_samples_are_space_separated(spark, tmp_path):
    path = tmp_path / "pop.txt"
    path.write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "HG00096 HG00096 0 0 1 GBR EUR\n"
        "NA19240 NA19240 NA19239 NA19238 2 YRI AFR\n"
    )
    rows = {r.sample_id: r for r in load_samples_1kg(spark, path).collect()}
    assert rows["HG00096"].father_id is None  # "0" → null
    assert rows["NA19240"].mother_id == "NA19238"
    assert rows["NA19240"].super_population == "AFR"


# ----------------------------------------------------------------- accumulator lesson


def test_accumulator_overcounts_when_recomputed_but_not_when_cached(spark, synthetic, parsed):
    """Why the pipeline doesn't trust accumulators for data-quality counts."""
    out, manifest = synthetic
    header, _, _ = parsed
    n_bad = len(manifest["defects"]["malformed_lines"])
    expected = 9 + len(header.samples)
    data = read_vcf_lines(spark, out / manifest["files"]["vcf"]).filter("value NOT LIKE '#%'")

    def counting_filter(acc):
        def is_bad(row):
            fields = row.value.split("\t")
            bad = len(fields) != expected or not fields[1].isdigit()
            if bad:
                acc.add(1)  # side effect inside a TRANSFORMATION
            return bad

        return is_bad

    acc = spark.sparkContext.accumulator(0)
    bad_rdd = data.rdd.filter(counting_filter(acc))
    bad_rdd.count()
    bad_rdd.count()  # second action recomputes the filter
    assert acc.value == 2 * n_bad

    acc_cached = spark.sparkContext.accumulator(0)
    cached = data.rdd.filter(counting_filter(acc_cached)).cache()
    cached.count()
    cached.count()  # served from cache: filter doesn't run again
    assert acc_cached.value == n_bad
    cached.unpersist()

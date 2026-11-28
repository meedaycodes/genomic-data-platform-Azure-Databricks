"""Phase 0 'done when': Spark can read the synthetic VCF."""

from genomics.synthetic import GeneratorConfig, generate


def test_spark_reads_synthetic_vcf(spark, tmp_path):
    manifest = generate(tmp_path, GeneratorConfig(n_variants=100, n_trios=2, n_unrelated=2))

    # read.text has a fixed schema (one STRING column, "value"), so nothing is inferred.
    lines = spark.read.text(str(tmp_path / manifest["files"]["vcf"]))
    data_lines = lines.filter(~lines.value.startswith("#"))

    # Every non-header line arrives, malformed ones included: nothing silently lost (Q3).
    expected = manifest["records_well_formed"] + len(manifest["defects"]["malformed_lines"])
    assert data_lines.count() == expected

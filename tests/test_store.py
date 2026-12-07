"""Phase 3: partitioned store, views, SQL on files, and Q8 (rerun changes nothing).

Several tests pin down Spark behaviour the design depends on (partition type
inference, static vs dynamic overwrite, stale file listings). If a Spark upgrade
changes that behaviour, these fail first, with a name saying which assumption broke.
"""

import re
from types import SimpleNamespace

import pytest

from genomics.catalog import TABLES, qc_summary, register_views
from genomics.ingest import IngestConfig, ingest_vcf, read_header
from genomics.silver import SILVER_VARIANT_COLUMNS, build_silver
from genomics.store import fingerprint, list_partitions, read_table, write_partitioned
from genomics.synthetic import GeneratorConfig, generate

SMALL = GeneratorConfig(n_variants=200, n_trios=3, n_unrelated=4)
TOY = [("chrom", "string"), ("pos", "int"), ("v", "string")]


def run_pipeline(spark, vcf, lake_dir):
    """Phase 1 + 2 into lake_dir; returns the silver result."""
    ingest_vcf(spark, vcf, lake_dir, IngestConfig(n_partitions=4))
    return build_silver(spark, lake_dir, read_header(vcf).samples)


@pytest.fixture(scope="module")
def lake(spark, tmp_path_factory):
    src = tmp_path_factory.mktemp("synthetic")
    manifest = generate(src, SMALL)
    vcf = src / manifest["files"]["vcf"]
    lake_dir = tmp_path_factory.mktemp("lake")
    result = run_pipeline(spark, vcf, lake_dir)
    return SimpleNamespace(vcf=vcf, dir=lake_dir, result=result)


def toy(spark, rows):
    return spark.createDataFrame(rows, "chrom STRING, pos INT, v STRING")


# ----------------------------------------------------------------- layout and reading


def test_silver_tables_are_partitioned_by_chrom(lake):
    for name in ("silver_variants", "silver_genotypes"):
        assert list_partitions(lake.dir / name) == ["chrom=22"]


def test_bare_read_infers_partition_type_so_read_table_sets_it(spark, lake):
    path = lake.dir / "silver_variants"
    bare = spark.sql(f"SELECT * FROM parquet.`{path}`")  # SQL straight on files
    assert dict(bare.dtypes)["chrom"] == "int"  # "22" from the folder name, inferred
    assert bare.columns[-1] == "chrom"  # partition columns moved to the end

    assert read_table(spark, path, SILVER_VARIANT_COLUMNS).dtypes == SILVER_VARIANT_COLUMNS


def test_filter_on_partition_column_prunes_folders(spark, lake, capsys):
    df = read_table(spark, lake.dir / "silver_variants", SILVER_VARIANT_COLUMNS)
    df.filter("chrom = '22'").explain()
    plan = capsys.readouterr().out
    # Pruning shows up in the scan as a non-empty PartitionFilters list.
    assert re.search(r"PartitionFilters: \[[^\]]*chrom", plan), plan


# ----------------------------------------------------------------- overwrite modes


def test_dynamic_overwrite_keeps_other_chromosomes(spark, tmp_path):
    write_partitioned(toy(spark, [("21", 1, "old"), ("22", 1, "old")]), tmp_path, ["chrom"])
    write_partitioned(toy(spark, [("22", 1, "new")]), tmp_path, ["chrom"])  # rerun chr22 only
    rows = sorted(tuple(r) for r in read_table(spark, tmp_path, TOY).collect())
    assert rows == [("21", 1, "old"), ("22", 1, "new")]


def test_static_overwrite_would_wipe_other_chromosomes(spark, tmp_path):
    """The trap dynamic overwrite avoids: the session default replaces the whole table."""
    assert spark.conf.get("spark.sql.sources.partitionOverwriteMode").lower() == "static"
    toy(spark, [("21", 1, "old"), ("22", 1, "old")]).write.partitionBy("chrom").parquet(
        str(tmp_path / "t")
    )
    toy(spark, [("22", 1, "new")]).write.mode("overwrite").partitionBy("chrom").parquet(
        str(tmp_path / "t")
    )
    assert list_partitions(tmp_path / "t") == ["chrom=22"]  # chr21 is gone


# ----------------------------------------------------------------- Q8: rerun changes nothing


def test_fingerprint_ignores_order_but_not_content(spark):
    df = toy(spark, [("22", 1, "a"), ("22", 2, "b"), ("22", 3, "c")])
    assert fingerprint(df) == fingerprint(df.orderBy("pos", ascending=False).repartition(3))
    changed = toy(spark, [("22", 1, "a"), ("22", 2, "b"), ("22", 3, "X")])
    assert fingerprint(df) != fingerprint(changed)  # one value differs
    assert fingerprint(df) != fingerprint(df.union(df.limit(1)))  # an extra copy


def test_q8_rerunning_the_pipeline_changes_nothing(spark, lake, tmp_path):
    def snapshot():
        return {
            name: (
                fingerprint(read_table(spark, tmp_path / name, columns)),
                list_partitions(tmp_path / name),
            )
            for name, columns in TABLES.items()
        }

    run_pipeline(spark, lake.vcf, tmp_path)
    first = snapshot()
    run_pipeline(spark, lake.vcf, tmp_path)
    assert snapshot() == first


# ----------------------------------------------------------------- views and SQL


def test_stale_view_fails_after_rewrite_and_register_views_fixes_it(spark, lake, tmp_path):
    result = run_pipeline(spark, lake.vcf, tmp_path)
    register_views(spark, tmp_path)
    run_pipeline(spark, lake.vcf, tmp_path)  # rewrites silver: old files deleted

    # The view still holds the OLD file list it was created with.
    with pytest.raises(Exception, match=r"(?i)not exist"):
        spark.sql("SELECT count(*) FROM silver_variants").collect()

    register_views(spark, tmp_path)  # fresh read → fresh file list
    assert spark.sql("SELECT count(*) AS n FROM silver_variants").first().n == result.n_variants


def test_register_views_names_every_table(spark, lake):
    assert register_views(spark, lake.dir) == list(TABLES)


def test_qc_summary_matches_the_silver_tables(spark, lake):
    register_views(spark, lake.dir)
    (row,) = qc_summary(spark).collect()
    n_missing = spark.sql("SELECT count(*) AS n FROM silver_genotypes WHERE NOT is_called")
    assert row.chrom == "22"
    assert row.n_variants == lake.result.n_variants
    assert row.n_genotypes == lake.result.n_genotypes
    assert row.n_missing == n_missing.first().n
    assert row.call_rate == pytest.approx(1 - row.n_missing / row.n_genotypes, abs=1e-4)

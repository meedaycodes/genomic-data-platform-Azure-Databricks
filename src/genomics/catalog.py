"""Phase 3: table names over the lake, and SQL on top of them.

The catalog is the phone book: name → location + schema. Locally Spark's catalog is
not persistent, so ``register_views`` rebuilds the names on every run from config
(the lake directory). On Databricks (phase 9+), Unity Catalog keeps them permanently,
with permissions and lineage.

Why temp views, not tables, for now:
- A temp view stores no data, only a named query; it lives for this SparkSession.
- A *managed* table's files belong to Spark: ``DROP TABLE`` deletes the data.
- An *external* table points at files we own: ``DROP TABLE`` removes only the name.
  Our lake files are written by the pipeline, so views over them behave like
  external tables without needing a persistent metastore.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from pyspark.sql import DataFrame, SparkSession

from genomics.ingest import BRONZE_COLUMNS, QUARANTINE_COLUMNS
from genomics.silver import SILVER_GENOTYPE_COLUMNS, SILVER_VARIANT_COLUMNS
from genomics.store import Columns, read_table

# View name == folder name under the lake directory.
TABLES: dict[str, Columns] = {
    "bronze_variants": BRONZE_COLUMNS,
    "quarantine": QUARANTINE_COLUMNS,
    "silver_variants": SILVER_VARIANT_COLUMNS,
    "silver_genotypes": SILVER_GENOTYPE_COLUMNS,
}

QC_SUMMARY_SQL = """
WITH variants AS (
    SELECT chrom, count(*) AS n_variants
    FROM silver_variants
    GROUP BY chrom
),
calls AS (
    SELECT chrom,
           count(*)                            AS n_genotypes,
           count_if(NOT is_called)             AS n_missing,
           round(avg(CAST(is_called AS INT)), 4) AS call_rate
    FROM silver_genotypes
    GROUP BY chrom
)
SELECT v.chrom, v.n_variants, c.n_genotypes, c.n_missing, c.call_rate
FROM variants v JOIN calls c USING (chrom)
ORDER BY v.chrom
"""


def register_views(spark: SparkSession, lake_dir: str | Path) -> list[str]:
    """(Re)create a temp view for every table that exists under ``lake_dir``.

    Idempotent, and safe to call after any rewrite: each view is built from a fresh
    read, so it never points at files a rerun has deleted. Returns the names made.
    """
    made = []
    for name, columns in TABLES.items():
        path = Path(lake_dir) / name
        if path.exists():
            read_table(spark, path, columns).createOrReplaceTempView(name)
            made.append(name)
    return made


def qc_summary(spark: SparkSession) -> DataFrame:
    """Per-chromosome variant count, genotype count, missing calls and call rate.

    Needs the silver views (call ``register_views`` first). Same-build is already
    guaranteed: both tables come from one guarded silver run.
    """
    return spark.sql(QC_SUMMARY_SQL)


def main(argv: list[str] | None = None) -> None:
    from genomics.spark import get_spark

    parser = argparse.ArgumentParser(description="Register lake views and print QC summary.")
    parser.add_argument("lake", type=Path)
    args = parser.parse_args(argv)

    spark = get_spark()
    print("views:", register_views(spark, args.lake))
    qc_summary(spark).show()


if __name__ == "__main__":
    main()

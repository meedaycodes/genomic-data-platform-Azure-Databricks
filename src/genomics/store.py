"""Phase 3: how tables are laid out on disk and read back.

Three rules, each fixing a real trap:

1. **Partition on disk by a low-cardinality column queries filter on** (``chrom``).
   Each value becomes a folder (``chrom=22/``); ``WHERE chrom = '22'`` then reads
   only that folder (partition pruning). Never by ``pos``: millions of tiny files.

2. **Overwrite only the partitions being written** (dynamic overwrite). The default
   ("static") deletes the WHOLE table first, so rerunning chr22 would silently wipe
   chr21. Set per write, not per session, so it can't leak into unrelated writes.
   Consequence to know: a partition that is absent from new data is never removed.

3. **Read with an explicit schema, then select the canonical column order.**
   A partition value only exists as a folder name, so without a schema Spark
   *infers* its type: ``chrom=22`` comes back as INT, and partition columns are
   moved to the end. Both would break joins and schema checks downstream.
"""

from __future__ import annotations

from decimal import Decimal
from pathlib import Path

from pyspark.sql import DataFrame, SparkSession
from pyspark.sql import functions as F

Columns = list[tuple[str, str]]  # [(name, Spark SQL type)], e.g. BRONZE_COLUMNS


def write_partitioned(df: DataFrame, path: str | Path, partition_by: list[str]) -> None:
    """Overwrite ``path``, replacing only the partitions present in ``df`` (idempotent)."""
    (
        df.write.mode("overwrite")
        .option("partitionOverwriteMode", "dynamic")  # this write only, not the session
        .partitionBy(*partition_by)
        .parquet(str(path))
    )


def read_table(spark: SparkSession, path: str | Path, columns: Columns) -> DataFrame:
    """Read a Parquet table with an explicit schema, columns in the given order.

    Each call lists the folder afresh. A DataFrame (or a temp view built on one)
    remembers the files it saw when it was created; after a rewrite those files are
    gone, so always re-read after writing rather than reusing an old DataFrame.
    """
    ddl = ", ".join(f"`{name}` {dtype}" for name, dtype in columns)
    return spark.read.schema(ddl).parquet(str(path)).select(*[name for name, _ in columns])


def list_partitions(path: str | Path) -> list[str]:
    """Partition folders directly under ``path``, e.g. ``["chrom=21", "chrom=22"]``."""
    return sorted(p.name for p in Path(path).iterdir() if p.is_dir() and "=" in p.name)


def fingerprint(df: DataFrame) -> tuple[int, Decimal | None]:
    """(row count, order-free content hash) for comparing two runs (Q8).

    Each row is hashed over ALL columns; the hashes are SUMMED, and a sum doesn't
    care about order. So: same rows, same number of times, any order → same
    fingerprint; one changed value or one extra copy → different.
    Summed as DECIMAL(38,0): a BIGINT sum of 64-bit hashes overflows, and under
    ANSI mode an overflow is an error.
    """
    row = df.agg(
        F.count("*").alias("n"),
        F.sum(F.xxhash64(*df.columns).cast("decimal(38,0)")).alias("h"),
    ).first()
    return row.n, row.h

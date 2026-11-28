from pyspark.sql import SparkSession


def get_spark(
    app_name: str = "genomics",
    master: str = "local[*]",
    shuffle_partitions: int = 200,
) -> SparkSession:
    """Return a SparkSession. Defaults suit the full local pipeline; tests pass small values."""
    return (
        SparkSession.builder.appName(app_name)
        .master(master)
        .config("spark.sql.shuffle.partitions", shuffle_partitions)
        .getOrCreate()
    )


if __name__ == "__main__":
    spark = get_spark()
    print(spark.version, spark.conf.get("spark.sql.shuffle.partitions"))

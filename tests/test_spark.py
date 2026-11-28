def test_active_spark_session(spark):
    """The fixture yields a working session: a job actually executes."""
    df = spark.createDataFrame([(1, "a"), (2, "b"), (3, "c")], "id INT, label STRING")
    assert df.count() == 3


def test_config_is_applied(spark):
    """Read settings back from the live session; Spark ignores bad or late config silently."""
    assert spark.conf.get("spark.sql.shuffle.partitions") == "2"
    assert spark.sparkContext.master == "local[2]"

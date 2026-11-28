import pytest

from genomics.spark import get_spark


@pytest.fixture(scope="session")
def spark():
    """One SparkSession shared by the whole test run, stopped at the end."""
    session = get_spark(app_name="genomics-tests", master="local[2]", shuffle_partitions=2)
    yield session
    session.stop()

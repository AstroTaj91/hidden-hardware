import os, sys, time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: takes more than ~5 s (N-body runs with many clones)")
    config.addinivalue_line("markers", "network: needs ssd-api.jpl.nasa.gov unless data/raw already has the SBDB files")


@pytest.fixture
def tz():
    """Switch the process time zone; restore it afterwards."""
    old = os.environ.get("TZ")

    def _set(name):
        os.environ["TZ"] = name
        time.tzset()

    yield _set
    if old is None:
        os.environ.pop("TZ", None)
    else:
        os.environ["TZ"] = old
    time.tzset()

"""Shared fixtures. The offline tests need nothing but the repository; the real-data tests need a
filled data store (``DOPPIO_DATA``, see docs/PYTHON.md) and skip when the variable is not set. With
it set, a file the store lacks fails the test: a skip there would hide a store that is empty."""

import json
import os
import pathlib

import pytest

import doppio

CRATES = pathlib.Path(__file__).resolve().parents[2]
IO_DATA = CRATES / "doppio-io" / "tests" / "data"
REFERENCE = pathlib.Path(__file__).parent / "fixtures" / "reference.json"

# the spacecraft pointings of the GR035 schedule
MEX_SOURCES = {"M36*": "mex", "MEXFLYBY": "mex"}


def store_context(config, start, stop):
    """A context from the data store, or a skip when ``DOPPIO_DATA`` is not set."""
    if not os.environ.get("DOPPIO_DATA"):
        pytest.skip("DOPPIO_DATA is not set")
    return doppio.Context(config, start=start, stop=stop)


@pytest.fixture(scope="session")
def reference():
    """What the Rust crate alone computed (examples/reference.rs), every f64 as its bit pattern."""
    return json.loads(REFERENCE.read_text())


@pytest.fixture(scope="session")
def ctx(reference):
    """The context of the Rust reference: built from the configuration the reference records."""
    return store_context(reference["config"], reference["start"], reference["stop"])


@pytest.fixture(scope="session")
def gr035():
    return doppio.Experiment(IO_DATA / "GR035.vix")


@pytest.fixture(scope="session")
def gr035_ctx(reference, gr035):
    """The same configuration over the whole GR035 experiment."""
    return store_context(reference["config"], gr035.start, gr035.stop)

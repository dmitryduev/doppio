"""doppio.fringe on GR035 T6Zc spectra: frifit 2015 with its defects, and the default."""

import re

import pyarrow as pa
import pyarrow.parquet
import pytest

import doppio
from conftest import CRATES, IO_DATA

SPECTRA = CRATES / "doppio-fringe" / "tests" / "data" / "gr035" / "noion"


def test_fringe_cal5(tmp_path):
    exp = doppio.Experiment(IO_DATA / "GR035.vix")
    legacy = doppio.fringe(SPECTRA / "T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5", frifit=["all"])
    t = pa.table(legacy)
    assert t.num_rows == 10
    assert t.column("flagged").to_pylist().count(True) == 1  # frifit drops a tenth, outlier or not
    default = pa.table(doppio.fringe(SPECTRA / "T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5"))
    assert default.column("flagged").to_pylist().count(True) == 0
    assert min(default.column("detection").to_pylist()) > 7
    strict = doppio.fringe(SPECTRA / "T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5", detection=1000)
    assert strict.undetected == 10 and pa.table(strict).column("flagged").to_pylist().count(True) == 10
    assert legacy.undetected == 0
    assert set(default.column("rate").to_pylist()) == {0.0}  # these fringes stand still
    always = pa.table(doppio.fringe(SPECTRA / "T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5", rate_search="always"))
    assert max(abs(r) for r in always.column("rate").to_pylist()) < 0.01
    with pytest.raises(ValueError, match="rate_search"):
        doppio.fringe(SPECTRA / "T6Zc.CAL5.sub5", exp, "T6", "Zc", "CAL5", rate_search="sometimes")
    assert default.column("delay").to_pylist() == t.column("delay").to_pylist()
    delay_txt, phase_txt = legacy.frifit_text()
    assert "2013-12-28T22:42:13.000000     -22.494" in delay_txt
    assert re.search(r"Produced by doppio \S+ on \d{4}-\d\d-\d\dT[\d:.]+ UTC", delay_txt)
    legacy.write_parquet(tmp_path / "cal5.parquet")
    assert pa.parquet.read_table(tmp_path / "cal5.parquet").num_rows == 10
    assert len(legacy.provenance["inputs"]) == 3

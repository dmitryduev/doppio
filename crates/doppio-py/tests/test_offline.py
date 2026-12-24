"""Tests that need no data store: configuration, legacy registry, argument handling, the stub."""

import ast
import datetime
import functools
import inspect
import json
import pathlib
import re
import tomllib
import types

import numpy as np
import pytest
from conftest import CRATES, IO_DATA

import doppio

STUB = pathlib.Path(__file__).parents[1] / "doppio" / "__init__.pyi"


def test_module():
    assert doppio.__version__.count(".") >= 2  # tools/smoke_wheel.sh compares it with Cargo.toml
    assert doppio.GEOCENTER == doppio.GEOCENTRE == "GEOCENTR"  # the second is the name up to 0.4.0
    assert issubclass(doppio.MissingError, LookupError)
    assert all(hasattr(doppio, name) for name in doppio.__all__)


def test_legacy_registry():
    ids = [d.id for d in doppio.DEFECTS]
    assert len(ids) == len(set(ids)) >= 33 and "double-shapiro" in ids
    assert {d.affects for d in doppio.DEFECTS} == {"delay", "doppler", "both"}
    assert all(d.title and d.location and d.effect for d in doppio.DEFECTS)
    # frozen: a registry entry cannot be edited
    with pytest.raises(AttributeError):
        doppio.DEFECTS[0].id = "x"
    # legacy=True enables every defect, in table order
    legacy = doppio.config(legacy=True)
    enabled = re.search(r"^enable = \[(.*?)\]", legacy, re.MULTILINE | re.DOTALL).group(1)
    assert re.findall(r'"([^"]+)"', enabled) == ids
    assert "legacy_double_shapiro = true" in legacy and "legacy_double_shapiro = false" in doppio.config()
    # one defect by id sets the switch it stands for
    one = doppio.config({"legacy": {"enable": ["double-shapiro"]}})
    assert "legacy_double_shapiro = true" in one and "legacy_earth_shapiro = false" in one
    with pytest.raises(doppio.MissingError, match="no-such-defect"):
        doppio.config({"legacy": {"enable": ["no-such-defect"]}})
    # the legacy dump loads again, as text and as a mapping; a key edited against one of its ids is
    # refused with both names (it used to load, with the edit silently undone)
    assert doppio.config(legacy) == doppio.config(tomllib.loads(legacy)) == legacy
    edited = tomllib.loads(legacy)
    edited["model"]["legacy_double_shapiro"] = False
    for form in (edited, legacy.replace("legacy_double_shapiro = true", "legacy_double_shapiro = false")):
        with pytest.raises(ValueError, match=r'legacy_double_shapiro.*"double-shapiro"'):
            doppio.config(form)
    # dropping the id as well is a consistent configuration
    edited["legacy"]["enable"].remove("double-shapiro")
    assert "legacy_double_shapiro = false" in doppio.config(edited)


def test_config_forms(tmp_path):
    default = doppio.config()
    assert doppio.config(None) == doppio.config({}) == doppio.config("") == default
    # the reference file of the Rust crate is the default
    assert doppio.config(CRATES / "doppio" / "config.example.toml") == default
    # a mapping (of any kind), TOML text, a path and a str naming a file say the same thing
    toml = '[model]\ngamma = 0.5\n\n[[spacecraft]]\nname = "mex"\nmission = "mex"\n'
    mapping = {"model": {"gamma": 0.5}, "spacecraft": [{"name": "mex", "mission": "mex"}]}
    path = tmp_path / "job.toml"
    path.write_text(toml)
    full = doppio.config(mapping)
    assert "gamma = 0.5" in full and 'mission = "mex"' in full and full != default
    for form in (toml, path, str(path), types.MappingProxyType(mapping), full):
        assert doppio.config(form) == full
    # nothing is guessed: unknown keys, bad values and missing files are errors
    with pytest.raises(ValueError, match="gama"):
        doppio.config({"model": {"gama": 1.0}})
    with pytest.raises(ValueError, match="gama"):
        doppio.config("[model]\ngama = 1.0")
    with pytest.raises(ValueError):
        doppio.config({"spacecraft": [{"name": "x"}]})  # no orbit source
    with pytest.raises(FileNotFoundError):
        doppio.config(tmp_path / "missing.toml")


def test_experiment():
    exp = doppio.Experiment(IO_DATA / "GR035.vix")
    assert exp.name == "GR035" and exp.scans == 579
    assert ("Hh", "HART") in exp.stations and "MEXFLYBY" in exp.sources
    # 2013-12-28T17:40:00 to 2013-12-29T18:30:00
    assert exp.start == (56654, 63600.0) and exp.stop == (56655, 66600.0)
    assert "GR035" in repr(exp)
    text = (IO_DATA / "GR035.vix").read_text()
    assert doppio.Experiment(text).start == exp.start
    with pytest.raises(ValueError):
        doppio.Experiment("not a VEX file")


def test_read_uplink():
    ramps = doppio.read_uplink(IO_DATA / "ramp.mex")
    assert {"NWNORCIA", "DSS63"} <= set(ramps)
    for segments in ramps.values():
        for start, stop, f0, rate in segments:
            assert start < stop and 7.1e9 < f0 < 7.2e9 and abs(rate) < 1e4
    # DSS-14 was ramping during the flyby
    assert any(rate != 0.0 for *_, rate in ramps["DSS14"])


def test_read_del(tmp_path):
    """A real table against the decode of tools/oracle/io_del.py (struct, no doppio in it)."""
    pa = pytest.importorskip("pyarrow")
    oracle = json.loads((CRATES / "doppio-io" / "tests" / "fixtures" / "del.json").read_text())["real"]
    table = doppio.read_del(IO_DATA / "EC094A_Ef.del")
    assert table.column_names == ["mjd", "sec", "scan", "station", "source", "u", "v", "w", "delay", "phase", "amplitude"]
    t = pa.table(table)
    assert t.num_rows == len(table) == oracle["n_rows"]
    assert t.schema.metadata[b"doppio.product"] == b"SFXC delay table of Ef, V0"
    blocks = [(b["scan"], b["source"]) for b in oracle["scans"] for _ in range(b["n"])]
    assert list(zip(t["scan"].to_pylist(), t["source"].to_pylist())) == blocks
    assert set(t["station"].to_pylist()) == {"Ef"}
    # the same doubles summed in the same order; the first row of the file is 14:00:00 UTC
    assert functools.reduce(lambda total, delay: total + delay, t["delay"].to_pylist()) == oracle["delay_sum"]
    first = [t[name][0].as_py() for name in ("mjd", "sec", "u", "v", "w", "delay", "phase", "amplitude")]
    assert first == [oracle["scans"][0]["mjd"], *oracle["scans"][0]["first"]] and first[:2] == [60236, 50400.0]
    # a file carries no provenance, and what is not a delay table is refused by name
    assert table.provenance["files"] == [] and table.provenance["config_toml"] == ""
    (tmp_path / "not.del").write_bytes(b"\x05\x00\x00\x00 not a delay table")
    with pytest.raises(ValueError, match="SFXC delay table: unsupported header size 5"):
        doppio.read_del(tmp_path / "not.del")
    with pytest.raises(FileNotFoundError):
        doppio.read_del(tmp_path / "missing.del")


def test_missing_data_is_an_error_that_says_what_to_get(tmp_path):
    config = {"data": {"dir": str(tmp_path), "offline": True}}
    with pytest.raises(doppio.MissingError) as missing:
        doppio.Context(config, start="2013-12-29T01:00:00", stop="2013-12-29T02:00:00")
    assert "leap-seconds.list" in str(missing.value) and "http" in str(missing.value)
    assert str(tmp_path) in str(missing.value)


def span_error(start, stop):
    """The two epochs as doppio understood them: a reversed span is refused before any data is
    touched, and the message quotes both."""
    with pytest.raises(ValueError) as refused:
        doppio.Context(start=start, stop=stop)
    return re.findall(r"\d{4}-\d\d-\d\dT[\d:.]+ UTC", str(refused.value))


def test_epoch_forms():
    late = "2013-12-29T02:00:00.500 UTC"
    for start in (
        "2013-12-29T02:00:00.5",
        "2013y363d02h00m00.5s",
        (56655, 7200.5),
        (np.int32(56655), np.float64(7200.5)),
        np.datetime64("2013-12-29T02:00:00.500"),
        np.datetime64("2013-12-29T02:00:00.500000000"),
        datetime.datetime(2013, 12, 29, 2, 0, 0, 500000),
    ):
        assert span_error(start, "2013-12-29T01:00:00") == ["2013-12-29T01:00:00.000 UTC", late], start
    # (mjd, sec) is the one form that can name a leap second
    assert span_error((57753, 86400.5), "2016-12-31")[1] == "2016-12-31T23:59:60.500 UTC"
    # before 1970 the nanosecond count is negative
    assert span_error(np.datetime64("1969-12-31T23:59:59"), "1960-01-01")[1] == "1969-12-31T23:59:59.000 UTC"
    for bad in ("yesterday", np.datetime64("NaT", "ns"), (56655, float("nan")), ["2013-12-29", "2013-12-30"], 56655.5):
        with pytest.raises((ValueError, TypeError)):
            doppio.Context(start=bad, stop="2013-12-29")


def stub_names(node):
    """Public names a stub class or module declares."""
    names = set()
    for item in node.body:
        if isinstance(item, ast.AnnAssign):
            names.add(item.target.id)
        elif isinstance(item, (ast.FunctionDef, ast.ClassDef)):
            names.add(item.name)
    return {n for n in names if not n.startswith("_") or n.startswith("__arrow")}


def parameters(function):
    """Parameter names of a stub function (an `ast.FunctionDef`) or of a function of the module."""
    if isinstance(function, ast.FunctionDef):
        args = function.args
        names = [a.arg for a in args.posonlyargs + args.args + args.kwonlyargs + [a for a in (args.kwarg,) if a]]
    else:
        names = list(inspect.signature(function).parameters)
    return [n for n in names if n not in ("self", "$self")]


def test_stub_matches_module():
    """The stub declares what the module has: names, attributes, and the parameters of every
    function and method (types are checked by mypy, see docs/PYTHON.md)."""
    stub = ast.parse(STUB.read_text())
    aliases = {"ConfigLike", "MjdSec", "EpochLike", "EpochsLike", "TargetLike", "RampSegment", "UplinkLike", "Columns"}
    aliases.add("RequestLike")
    assert stub_names(stub) - aliases == set(doppio.__all__) - {"__version__"}
    checked = 0
    for node in stub.body:
        if isinstance(node, ast.FunctionDef):
            assert parameters(node) == parameters(getattr(doppio, node.name)), node.name
            checked += 1
        if not isinstance(node, ast.ClassDef) or node.name == "MissingError":
            continue
        runtime = getattr(doppio, node.name)
        public = {n for n in vars(runtime) if not n.startswith("_") or n.startswith("__arrow")}
        assert stub_names(node) == public, node.name
        for method in (m for m in node.body if isinstance(m, ast.FunctionDef) and not m.decorator_list):
            target = runtime if method.name == "__init__" else getattr(runtime, method.name)
            if method.name == "__init__" or not method.name.startswith("__"):
                assert parameters(method) == parameters(target), f"{node.name}.{method.name}"
                checked += 1
    assert checked >= 20

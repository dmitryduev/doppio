"""The library, the planner and the proposals files from Python, and the agent example on top of
them (examples/agent_plan.py). The first tests need nothing but the repository; the rest need the
data store (``DOPPIO_DATA``, with the Mars Express kernels of December 2013 and the catalogs of
``doppio data fetch plan``) and skip without it."""

import importlib.util
import json
import math
import os
import threading
import time

import pytest
from conftest import CRATES

import doppio

needs_store = pytest.mark.skipif(not os.environ.get("DOPPIO_DATA"), reason="DOPPIO_DATA is not set")

# the request of docs/CLI.md, "plan"
GR035_NIGHT = {
    "spacecraft": "mex",
    "stations": ["Hh", "On", "Ur", "Hb", "Ys", "T6"],
    "from": "2013-12-28T22:00:00",
    "to": "2013-12-29T06:00:00",
    "duration_h": 4,
}


@pytest.fixture(scope="module")
def agent():
    """examples/agent_plan.py as a module."""
    spec = importlib.util.spec_from_file_location("agent_plan", CRATES.parent / "examples" / "agent_plan.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_request_vocabulary():
    """A request is a mapping, keywords, or both, in the words of the proposals files; an absent
    field is the planner's default and a misspelled one is an error."""
    full = doppio.complete_request(GR035_NIGHT)
    assert full == GR035_NIGHT | {
        "from": "2013-12-28T22:00:00.000",
        "to": "2013-12-29T06:00:00.000",
        "band": "X",
        "min_elevation_deg": 10.0,
        "min_sun_deg": 10.0,
        "max_separation_deg": 5.0,
        "min_flux_jy": 0.05,
        "min_stations": 2,
        "duration_h": 4.0,
        "slew_s": 30.0,
    }
    # keywords (`from_`: `from` is a Python keyword) say the same, and win over the mapping
    assert doppio.complete_request(**{k if k != "from" else "from_": v for k, v in GR035_NIGHT.items()}) == full
    assert doppio.complete_request(GR035_NIGHT, min_stations=3, band="Ka")["min_stations"] == 3
    # a completed request is a request
    assert doppio.complete_request(full) == full
    with pytest.raises(ValueError, match="min_elev_deg"):
        doppio.complete_request(GR035_NIGHT, min_elev_deg=5)
    with pytest.raises(ValueError, match="spacecraft"):
        doppio.plan(network="EVN")
    with pytest.raises(ValueError, match="later"):  # refused before any data is touched
        doppio.plan(GR035_NIGHT, to="2013-12-28T21:00:00")
    with pytest.raises(TypeError):
        doppio.plan("mex")


def test_proposals_and_decision_files(tmp_path):
    """What Python writes the Rust reader takes (the files go through the Rust types), and the
    fixture of the Rust side (`proposals.rs`) reads here."""
    rust = """{ "version": 1, "author": "an agent", "created": "2026-11-23T05:00:00", "question": "JUICE in March 2027",
      "proposals": [ { "id": "a", "title": "EVN evening", "rationale": "longest common window",
        "request": { "spacecraft": "juice", "network": "EVN", "from": "2027-03-01T00:00:00", "to": "2027-03-02T00:00:00",
                     "min_elevation_deg": 15, "duration_h": 6, "calibrator": "J1232-0224" },
        "claims": { "separation_deg": 1.2 } } ] }"""
    path = tmp_path / "plans.json"
    path.write_text(rust)
    file = doppio.read_proposals(path)
    assert file["proposals"][0]["request"]["min_elevation_deg"] == 15.0 and file["version"] == doppio.PROPOSALS_VERSION
    del file["version"]  # filled in
    file["proposals"][0]["claims"] = {"window": ["a", "b"], "in_beam": False, "snr": 12.5, "nothing": None}
    doppio.write_proposals(path, file)
    assert doppio.read_proposals(path) == file | {"version": 1}
    assert [p.name for p in tmp_path.iterdir()] == ["plans.json"]  # written beside, then renamed
    for broken in (file | {"version": 2}, file | {"autor": "x"}, {k: v for k, v in file.items() if k != "question"}):
        with pytest.raises(ValueError, match="proposals"):
            doppio.write_proposals(path, broken)
    decision = {
        "chosen": "a",
        "edited": False,
        "request": doppio.complete_request(file["proposals"][0]["request"]),
        "vex": None,
        "decided": "2026-11-23T06:00:00",
    }
    where = doppio.decision_path(path)
    assert where == tmp_path / "plans.decision.json"
    doppio.write_decision(where, decision)
    assert doppio.read_decision(where) == decision | {"version": 1}  # no note: no key
    assert doppio.read_decision(where).get("note") is None
    with pytest.raises(FileNotFoundError):
        doppio.read_decision(tmp_path / "none.decision.json")


def test_library_without_a_store():
    mex = next(s for s in doppio.spacecraft() if s["slug"] == "mex")
    assert (mex["naif_id"], mex["status"], mex["downlink_hz"]["x"]) == (-41, "active", 8_420_432_000.0)
    assert mex["ephemeris"] == ["esa:MEX", "horizons:-41"] and mex["sources"]["downlink_hz"].startswith("https://")
    assert doppio.BAND_CENTER == {"S": 2295e6, "X": 8425e6, "Ka": 32_050e6}
    assert doppio.BAND_CENTRE is doppio.BAND_CENTER  # the name up to 0.4.0
    with pytest.raises(ValueError, match="band"):
        doppio.calibrators(0.0, 0.0, 1.0, band="Q")


def candidate(event, **fig):
    base = {"separation_range_deg": [1.0, 1.0, 1.0], "snr_weakest": 50.0, "path_error_mm": 0.4, "baseline_hours": 100.0}
    base |= {"beam_mas": 0.8, "antenna_hours": 50.0, "precision_uas": 5.0, "joint_h": 2.0}
    return {"event": event, "fig": base | fig}


def test_the_handful(agent):
    """The selection of the example: one candidate per criterion, a double winner credited twice,
    near-ties decided by the position error, and a second date when all fall on one."""
    close = candidate("A", path_error_mm=0.1)
    big = candidate("A", baseline_hours=900.0, beam_mas=0.5, antenna_hours=170.0)
    nearly = candidate("A", baseline_hours=880.0, beam_mas=0.5, antenna_hours=170.0, precision_uas=3.0)
    lean = candidate("A", antenna_hours=8.0)
    other = candidate("B", precision_uas=9.0)
    worse = candidate("B", precision_uas=12.0)
    kept = agent.keep([close, big, nearly, lean, other, worse], 5)
    # 880 baseline-hours are within 5 % of 900: the smaller position error wins both criteria
    assert [(c, wins) for c, wins in kept] == [
        (close, ["calibrator"]),
        (nearly, ["coverage", "beam"]),
        (lean, ["ask"]),
        (other, ["date"]),
    ]
    assert agent.keep([close, big, lean, other], 2)[1][0] is big and len(agent.keep([close, big, lean, other], 2)) == 2
    # with regions the shared hours are a criterion of their own
    shared = candidate("A", joint_h=4.0)
    kept = agent.keep([close, big, shared], 5, {"Europe": [], "China": []})
    assert (shared, ["joint"]) in kept
    assert agent.times_worse(2.0, 1.0) == 2.0 and agent.times_worse(-50.0, -100.0) == 2.0
    assert agent.times_worse(-0.0, -4.0) == math.inf


def test_shared_hours(agent):
    """`joint`: the stretch in which two antennas of every region are up together."""
    up = lambda a, b: [{"start": f"2027-03-01T{a}:00.000Z", "stop": f"2027-03-01T{b}:00.000Z"}]  # noqa: E731
    stations = [("E1", "00:00", "06:00"), ("E2", "01:00", "06:00"), ("C1", "00:00", "03:00"), ("C2", "00:00", "02:30")]
    plan = {
        "windows": [{"start": "2027-03-01T00:00:00.000Z", "stop": "2027-03-01T06:00:00.000Z"}],
        "stations": [{"name": n, "up": up(a, b)} for n, a, b in stations],
    }
    start, stop, hours = agent.joint(plan, {"Europe": ["E1", "E2"], "China": ["C1", "C2"]})
    assert (agent.iso(start), agent.iso(stop), hours) == ("2027-03-01T01:00:00", "2027-03-01T02:30:00", 1.5)
    assert agent.joint(plan, {"Europe": ["E1", "E2"], "Elsewhere": ["C1"]}) == (None, None, 0.0)


def test_claims_against_the_plan(agent):
    """`against`: a claim is reproduced only if it was compared and agreed, a count, a name and a
    date as much as a float; one there is no figure for is named, not passed."""
    fig = {"calibrator": "J1248-0632", "scans": 13, "stations": 2, "separation_range_deg": [1.2, 1.24, 1.3]}
    fig |= {"window_start": "2027-03-01T01:20:00", "beam_mas": 12.4, "in_beam": False}
    assert agent.against(fig | {"beam_mas": 12.45, "wins": ["beam"], "notes": []}, fig) == ([], [])
    claims = {"calibrator": "wrong", "scans": 999, "separation_range_deg": [80, 80, 80], "stations": 47}
    claims |= {"unknown_value": 0.67, "window_start": "2034-02-03T12:34:56", "beam_mas": 12.4}
    off, unchecked = agent.against(claims, fig)
    assert off == ["calibrator", "scans", "separation_range_deg", "stations", "window_start"]
    assert unchecked == ["unknown_value"]


@needs_store
def test_plan_is_the_planner(tmp_path):
    """`plan` is `doppio plan --json`: the plan of docs/CLI.md, as plain data, and its VEX file."""
    vex = tmp_path / "mex.vex"
    plan = doppio.plan(GR035_NIGHT, vex=vex)
    assert set(plan) >= {"request", "setup", "stations", "track", "windows", "calibrators", "scans", "uv", "precision", "notes"}
    assert plan["calibrator"] == "J1243-0218" and plan["orbit_source"] == "esa:MEX"
    assert (plan["window"]["start"], plan["window"]["stop"]) == ("2013-12-29T00:50:00.000Z", "2013-12-29T04:50:00.000Z")
    assert [c["name"] for c in plan["calibrators"][:2]] == ["J1243-0218", "J1232-0224"]
    assert len(plan["scans"]) == 108 and plan["setup"]["carrier_documented"]
    assert round(plan["precision"]["max_baseline"] / 1e3) == 12501
    experiment = doppio.Experiment(vex)
    assert experiment.scans == 108 and len(experiment.stations) == 6
    # a request that names the scheduled calibrator and states the defaults is the same plan
    again = doppio.plan(doppio.complete_request(GR035_NIGHT, calibrator=plan["calibrator"]))
    assert again["scans"] == plan["scans"] and again["precision"] == plan["precision"]
    with pytest.raises(RuntimeError, match="no schedule"):
        doppio.plan(GR035_NIGHT, max_separation_deg=0.1, vex=tmp_path / "none.vex")
    with pytest.raises(doppio.MissingError, match="spacecraft"):
        doppio.plan(GR035_NIGHT, spacecraft="no such craft")


@needs_store
def test_library_from_the_store():
    """Track, cone search and station metadata are the planner's own."""
    sky = doppio.track("mex", "2013-12-28T22:00:00", "2013-12-29T06:00:00", step=7200.0)
    assert len(sky["track"]) == 5 and sky["orbit_source"] == "esa:MEX" and sky["orbit"]["mission"] == "mex"
    plan = doppio.plan(GR035_NIGHT, config={"spacecraft": [sky["orbit"]]})
    first, same = sky["track"][0], plan["track"][0]
    assert (first["utc"], first["ra"], first["dec"]) == (same["utc"], same["ra"], same["dec"])
    assert first["stations_up"] == 0 and math.isclose(math.degrees(first["sun_separation"]), 87.1, abs_tol=0.1)
    near = doppio.calibrators(first["ra"], first["dec"], 2.5, min_flux_jy=0.05)
    assert [c["name"] for c in near] == ["J1243-0218", "J1232-0224"]
    assert near[0]["separation"] < near[1]["separation"] and near[1]["icrf3"] and near[1]["flux_unresolved"] == 0.232
    ef = next(s for s in doppio.stations() if s["station"] == "EFLSBERG")
    assert (ef["country"], ef["diameter"], ef["code"], ef["sefd"]["X"]) == ("Germany", 100.0, "Ef", 20.0)
    assert "EVN" in ef["networks"] and ef["sefd"]["Ka"] is None and not ef["decommissioned"]
    assert any(s["slug"] == "mex" and s["designation"] for s in doppio.spacecraft(horizons=True))


@needs_store
def test_planning_releases_the_gil():
    done = []
    worker = threading.Thread(target=lambda: done.append(doppio.plan(GR035_NIGHT | {"network": "EVN"})))
    worker.start()
    ticks = 0
    while worker.is_alive():
        ticks += 1
        time.sleep(0.001)
    assert done[0]["scans"] and ticks > 20, ticks


@needs_store
def test_agent_example(agent, tmp_path, monkeypatch, capsys):
    """The example end to end on two days of Mars Express: every figure of every proposal is that
    of the plan of its request, the Rust types take the file, and a decision is acted on."""
    out = tmp_path / "plans.json"
    argv = ["agent_plan.py", "mex", "--from", "2013-12-28", "--days", "2", "--plan-days", "1", "--out", str(out)]
    monkeypatch.setattr("sys.argv", argv)
    assert agent.main() == 0
    file, record = doppio.read_proposals(out), json.loads(out.with_suffix(".search.json").read_text())
    assert 2 <= len(file["proposals"]) <= 5 and record["plans"] >= len(record["candidates"]) >= len(file["proposals"])
    for p in file["proposals"]:
        fig, _ = agent.figures(doppio.plan(p["request"], config=record["config"]), {})
        assert {k: v for k, v in p["claims"].items() if k not in ("wins", "notes")} == fig, p["id"]
        assert p["claims"]["calibrator"] == p["request"]["calibrator"] and p["claims"]["wins"]
        # every number of the rationale's first sentence is a claim
        assert f"{fig['path_error_mm']:.2f} mm" in p["rationale"] or "calibrator" not in p["claims"]["wins"]
    # the scientist takes the first as it stands ...
    chosen = file["proposals"][0]
    decision = {"chosen": chosen["id"], "edited": False, "request": doppio.complete_request(chosen["request"])}
    decision |= {"vex": None, "decided": "2026-11-23T10:00:00"}
    doppio.write_decision(doppio.decision_path(out), decision)
    capsys.readouterr()
    assert agent.act(out) == 0
    assert "every figure claimed is reproduced" in capsys.readouterr().out
    assert doppio.Experiment(tmp_path / f"plans.{chosen['id']}.vex").scans > 10
    # ... or moves it to the night before and keeps the rest: the agent says what that costs
    night = {"from": "2013-12-28T01:00:00.000", "to": "2013-12-28T05:00:00.000"}
    doppio.write_decision(doppio.decision_path(out), decision | {"edited": True, "request": decision["request"] | night})
    assert agent.act(out) == 0
    said = capsys.readouterr().out
    assert "changed against proposal a: from, to" in said and "calibrator: " in said

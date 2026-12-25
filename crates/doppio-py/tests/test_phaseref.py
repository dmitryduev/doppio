"""doppio.phaseref on a simulated run the Rust tests wrote (crates/doppio/tests/phaseref.rs): four
stations nod between a calibrator, a target 0.8 mas east and 0.5 mas south of its phase center,
and a check source at its own, with clocks tens of ns off."""

import json
import pathlib
import warnings

import numpy as np
import pytest

import doppio

NODDING = pathlib.Path(__file__).parent / "fixtures" / "nodding.fits"
SHORT = pathlib.Path(__file__).parent / "fixtures" / "short.fits"
WEAK = pathlib.Path(__file__).parent / "fixtures" / "weak.fits"
ABSENT = pathlib.Path(__file__).parent / "fixtures" / "absent.fits"
LINEAR = pathlib.Path(__file__).parent / "fixtures" / "linear.fits"
TRUTH = (0.8, -0.5)  # the target: east, north [mas]


@pytest.fixture(scope="module")
def run():
    return doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", check="CHECK")


def test_calibration(run):
    assert run.stations == ["MK", "LA", "SC", "BR"] and run.reference == "MK"
    assert run.sources == [("CAL", "calibrator"), ("TARGET", "target"), ("CHECK", "check")]
    assert run.calibrator["name"] == "CAL" and run.calibrator["dec_deg"] == pytest.approx(30)
    assert "PhaseRef(calibrator CAL, reference MK, 78 solutions (0 not found), 72 of 72 gaps bridged" in repr(run)
    summary = run.summary
    connection = summary["connection"]
    # the phases miss their predictions across the gaps by what the errors of the fits say
    assert connection.pop("miss_rms_deg") < 5 and 0.7 < connection.pop("miss_over_sigma_rms") < 1.4
    assert (connection.pop("miss_gaps"), connection.pop("miss_is_random")) == (72, False)
    assert connection.pop("miss_is_beyond_the_errors") is False
    assert connection.pop("miss_rms_of_random_phases_deg") == pytest.approx(103.92, abs=0.01)
    # (two scans bridge every gap: the whole run is not asked about any)
    assert connection.pop("whole_run") is None
    # (and with 13 scans the turns were checked)
    assert connection.pop("unchecked") is None
    solutions = summary["solutions"]
    assert (solutions["weak"], solutions["unsure"], solutions["baselines_left_out"]) == (0, 0, 0)
    assert set(solutions["unsure_why"]) == {"ambiguous", "contradicted", "unsettled", "undetermined", "reference_ambiguous", "untied", "delay_ambiguous"}
    assert summary["solutions"]["solved"] == 78 and connection == {
        "gaps": 72, "connected": 72, "not_unique": 0, "jumps": 0, "sigmas": 3.0, "max_jump_deg": 90.0,
    }  # fmt: skip
    # one hand in the file: read without a note
    assert summary["input"]["polarization"] == "RR" and summary["notes"] == [] and summary["warnings"] == []
    target = summary["sources"][1]
    assert (target["name"], target["visibilities"], target["scans"]) == ("TARGET", 432, 6)
    assert set(target["left_out"].values()) == {0}

    # the table: Los Alamos is 31 ns late an hour before the run and falls behind; a late station
    # has a positive delay
    table = run.solutions
    assert table["reference_station"] == "MK" and len(table["gaps"]) == 72
    late = [s for s in table["solutions"] if s["station"] == "LA" and s["band"] == 0]
    assert len(late) == 13 and all(s["status"] == "solved" for s in late)
    seconds = np.array([s["seconds"] for s in late])
    delay = np.array([s["delay_ns"] for s in late])
    assert delay == pytest.approx(31 + 9e-4 * (seconds - 3600), abs=5 * late[0]["delay_sigma_ns"])
    assert np.median([s["rate_ps_per_s"] for s in late]) == pytest.approx(0.9, abs=0.05)


def test_position_relative_to_the_calibrator(run):
    fit = run.position()
    for got, sigma, truth in zip(fit.offset_mas, fit.sigma_mas, TRUTH):
        assert abs(got - truth) < 3 * sigma and sigma < 0.05
    assert fit.summary["relative_to"]["name"] == "CAL" and fit.summary["reference"]["frame"] == "J2000"
    assert fit.summary["input"]["source"] == "TARGET" and fit.bootstrap_sigma_mas is not None
    # the check source is where it is known to be, within its errors
    check = run.position("check", bootstrap=0)
    assert all(abs(offset) < 3 * sigma for offset, sigma in zip(check.offset_mas, check.sigma_mas))
    assert run.position("CHECK", bootstrap=0).offset_mas == check.offset_mas
    image = run.image(npix=128)
    assert image.image.shape == (128, 128) and image.peak == pytest.approx(0.2, abs=0.02)
    with pytest.raises(ValueError, match="TARGET .target."):
        run.position("NOPE")


def test_visibilities_as_arrays(run):
    data = run.visibilities("target")
    assert set(data) == {"u", "v", "w", "vis", "weight", "time", "scan", "antenna1", "antenna2", "band", "mjd0"}
    assert data["vis"].shape == (432,) and data["vis"].dtype == np.complex128
    assert sorted(set(data["scan"])) == list(range(6)) and set(data["band"]) == {0, 1}
    arrays = {k: data[k] for k in ("u", "v", "vis", "weight", "time")}
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # with the scans given, nothing is guessed and nothing is said
        fit = doppio.position(**arrays, scan=data["scan"])
        same = doppio.position(**arrays, antenna1=data["antenna1"], antenna2=data["antenna2"])
    assert fit.offset_mas == pytest.approx(run.position().offset_mas, abs=1e-9)
    assert fit.bootstrap_sigma_mas == pytest.approx(run.position().bootstrap_sigma_mas, rel=1e-9)
    assert same.bootstrap_sigma_mas == fit.bootstrap_sigma_mas and fit.summary["input"]["scans"] == 6
    assert fit.warnings == []

    # times alone, each baseline stamped a little later than the last: the scans cannot be told
    # from the integrations, and the result says so
    late = data["time"] + 0.01 * (8 * data["antenna1"] + data["antenna2"])
    with pytest.warns(UserWarning, match="from the times alone: 36,"):
        guessed = doppio.position(**{**arrays, "time": late})
    assert guessed.warnings[0].startswith("the scans were found from the times alone") and "give scan" in guessed.warnings[0]
    assert guessed.summary["input"]["scans"] == 36
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no bootstrap, no scans to be wrong about
        doppio.position(**{**arrays, "time": late}, bootstrap=0)
        doppio.position(**{**arrays, "time": late}, scan_gap=100.0)
        doppio.image(**{**arrays, "time": late}, npix=64)
    with pytest.raises(ValueError, match="both antenna1 and antenna2"):
        doppio.position(**arrays, antenna1=data["antenna1"])
    with pytest.raises(ValueError, match="different lengths"):
        doppio.position(**arrays, scan=data["scan"][:5])


def test_files(run, tmp_path):
    run.write(tmp_path / "target.uvf")
    run.write(tmp_path / "check.uvf", "check")
    run.write_solutions(tmp_path / "solutions.json")
    again = doppio.position(tmp_path / "target.uvf")
    assert again.offset_mas == pytest.approx(run.position().offset_mas, abs=1e-3)
    assert again.summary["relative_to"]["name"] == "CAL"
    assert doppio.image(tmp_path / "check.uvf", npix=64).summary["input"]["source"] == "CHECK"
    table = json.loads((tmp_path / "solutions.json").read_text())
    # the file also says that nothing speaks against the positions
    assert [(p["source"], p["status"]) for p in table.pop("positions")] == [("TARGET", None), ("CHECK", None)]
    assert table == run.solutions


def test_options_and_mistakes():
    line = doppio.phaseref(
        NODDING, calibrator="CAL", target="TARGET", reference="LA", solint=30, target_channels=(2, 6), bands=[1]
    )
    assert line.reference == "LA" and line.summary["solutions"]["intervals"] == 26
    assert line.summary["input"]["bands"] == [1] and len(line.visibilities()["vis"]) == 216
    fit = line.position(bootstrap=0)
    assert fit.offset_mas == pytest.approx(TRUTH, abs=0.2)
    # no gap may be bridged: nothing of the target is calibrated, and it is counted
    none = doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", connect_sigma=5000)
    assert none.summary["connection"]["not_unique"] == 72
    assert none.summary["sources"][1]["left_out"]["unconnected_gap"] == 432 and len(none.visibilities()["vis"]) == 0
    with pytest.raises(ValueError, match="no visibilities are calibrated"):
        none.write("never.uvf")
    with pytest.raises(doppio.MissingError, match="TARGET: no visibilities are calibrated"):
        none.position()
    with pytest.raises(doppio.MissingError, match="CAL, TARGET, CHECK"):
        doppio.phaseref(NODDING, calibrator="CAL", target="NOPE")
    with pytest.raises(doppio.MissingError, match="reference station XX"):
        doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", reference="XX")
    with pytest.raises(ValueError):
        doppio.phaseref(NODDING, calibrator="CAL", target="CAL")
    with pytest.raises(ValueError, match="channels"):
        doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", target_channels=(6, 12))
    with pytest.raises(ValueError, match="max_jump_deg"):
        doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", max_jump_deg=180)
    with pytest.raises(ValueError, match="polarization"):
        doppio.phaseref(NODDING, calibrator="CAL", target="TARGET", polarization="ZZ")


def test_bands_and_hands_together():
    """A calibrator too weak for one band in one hand (crates/doppio/tests/combine.rs wrote the file:
    three stations, 4 bands of 32 MHz at 8.4 GHz, RR and LL, a bright source at both ends)."""
    names = dict(calibrator="CAL", target="TARGET", check="CHECK")
    apart = doppio.phaseref(WEAK, **names, connect_run=False)
    solved = [s for s in apart.solutions["solutions"] if s["status"] == "solved"]
    assert {s["station"] for s in solved} == {"BB"} and apart.summary["connection"]["connected"] == 0
    assert len(apart.visibilities()["vis"]) == 0 and apart.coherence == [] and apart.alignment is None
    assert apart.calibration_error() is None and apart.summary["connection"]["whole_run"] is None
    # the gaps that two scans leave open, decided from the whole run (the default)
    whole = doppio.phaseref(WEAK, **names)
    connection = whole.summary["connection"]
    # (one band has 8 scans whose rates happen to miss by more than their errors: the run takes
    # the errors 1.5 times larger there, and its 7 gaps stay open)
    assert (connection["connected"], connection["not_unique"]) == (28, 7)
    by_run = connection["whole_run"]
    assert (by_run["tried"], by_run["bridged"], by_run["jumps"], by_run["min_chi2"]) == (35, 28, 0, 36.0)
    assert (by_run["rate_error_factor"]["median"], by_run["rate_error_factor"]["most"]) == (1.0, 1.5)
    assert by_run["to_bridge_the_rest"] is not None and by_run["scatter_deg"] <= 8
    assert len(whole.visibilities()["vis"]) > 0 and whole.solutions["solutions"] == apart.solutions["solutions"]
    assert any(note.startswith("the whole run bridges 28 of the 35 gaps") for note in whole.summary["notes"])

    run = doppio.phaseref(WEAK, **names, combine="all")
    summary = run.summary
    assert summary["solutions"]["solved"] == 22 and summary["connection"]["connected"] >= 10
    assert summary["combined"]["what"] == "all" and summary["combined"]["hands"] == ["RR", "LL"]
    assert summary["feed_rotation"]["mounts"] == {"AA": "altaz", "BB": "altaz", "CC": "equatorial"}
    assert summary["warnings"] == []
    # aligned on the bright source, which was not named: both of its scans, 8 bands and hands
    alignment = run.alignment
    assert (alignment["source"], alignment["chosen"], len(alignment["scans"])) == ("BRIGHT", True, 2)
    assert len(alignment["offsets"]) == 2 * 8 * 2 and alignment["stations"] == ["AA", "BB", "CC"]
    # the bands and hands add up
    assert [c["station"] for c in run.coherence] == ["BB", "CC"]
    assert all(abs(c["figure"] - 1) < 0.03 and len(c["offsets_deg"]) == 8 for c in run.coherence)
    # one fit of everything: the errors of the strong station are sqrt(8) times smaller
    one = np.median([s["phase_sigma_deg"] for s in solved])
    together = [s for s in run.solutions["solutions"] if s["station"] == "BB"]
    assert all(s["band"] is None for s in together)
    assert one / np.median([s["phase_sigma_deg"] for s in together]) == pytest.approx(8**0.5, rel=0.15)
    # the target where it is, within the errors of the fit and of the calibration together
    fit = run.position(npix=8, bootstrap=0)
    calibration = run.calibration_error()
    for got, sigma, more, truth in zip(fit.offset_mas, fit.sigma_mas, calibration, TRUTH):
        assert more > 0 and abs(got - truth) < 3 * np.hypot(sigma, more)
    assert run.calibration_error("check")[0] > 0

    named = doppio.phaseref(WEAK, **names, combine="all", align="bright", mounts={"cc": "equatorial"})
    assert named.alignment["chosen"] is False and named.summary["solutions"]["solved"] == 22
    # the feeds left in, the hands do not add up, and the run says so
    left_in = doppio.phaseref(WEAK, **names, combine="all", feed_rotation=False)
    assert min(c["figure"] for c in left_in.coherence) < 0.9
    assert any("add up to" in w for w in left_in.summary["warnings"])
    bands = doppio.phaseref(WEAK, **names, combine="bands", polarization="LL")
    assert bands.summary["input"]["polarization"] == "LL" and bands.summary["solutions"]["solved"] >= 20
    with pytest.raises(ValueError, match="combine"):
        doppio.phaseref(WEAK, **names, combine="everything")
    with pytest.raises(ValueError, match="align"):
        doppio.phaseref(WEAK, **names, align="BRIGHT")
    with pytest.raises(ValueError, match="nasmyth-right"):
        doppio.phaseref(WEAK, **names, combine="all", mounts={"CC": "dobsonian"})
    with pytest.raises(doppio.MissingError, match="3C84"):
        doppio.phaseref(WEAK, **names, combine="all", align="3C84")
    # the target is no source to align on; on the calibrator itself the coherence checks nothing
    with pytest.raises(ValueError, match="TARGET is the target"):
        doppio.phaseref(WEAK, **names, combine="all", align="TARGET")
    assert run.alignment["on_calibrator"] is False and run.alignment["missed"]["list"] == []
    own = doppio.phaseref(WEAK, **names, combine="all", align="CAL")
    assert own.alignment["on_calibrator"] is True
    assert any("1 by construction" in note for note in own.summary["notes"])
    # how far the phases miss what the rates predict, over all gaps, bridged or not
    connection = apart.summary["connection"]
    assert connection["miss_gaps"] == connection["gaps"] > 0 and connection["miss_rms_deg"] > 30
    assert connection["miss_is_random"] is False


def test_a_target_that_is_not_there():
    """The run of the test above with a target of no flux (crates/doppio/tests/combine.rs wrote the
    file): the fit of noise gives a flux and a place, and the run gives neither."""
    run = doppio.phaseref(ABSENT, calibrator="CAL", target="TARGET", check="CHECK", combine="all")
    assert len(run.visibilities()["vis"]) > 0
    with pytest.raises(doppio.MissingError, match="TARGET: NOT DETECTED: the fit gives a flux of"):
        run.position(npix=8, bootstrap=0)
    check = run.position("check", npix=8, bootstrap=0)
    assert check.flux == pytest.approx(1.0, abs=0.1)


def test_linear_feeds():
    """The weak run with linear feeds on an X-Y, an equatorial and an alt-azimuth mount, its four
    products under the labels of circular feeds (crates/doppio/tests/linear.rs)."""
    names = dict(calibrator="CAL", target="TARGET", check="CHECK")
    run = doppio.phaseref(LINEAR, **names, combine="all")
    feeds = run.feeds
    assert [(s["station"], s["feeds"], s["known_from"]) for s in feeds["stations"]] == [
        ("AA", "linear", "cross hands"), ("BB", "linear", "cross hands"), ("CC", "linear", "cross hands")]
    assert feeds["source"] == "BRIGHT" and feeds["chosen"] is True and feeds["undetermined"] == []
    # a phase and a delay between X and Y per station and band, in the scan that has them
    assert len(feeds["xy"]) == 12 and all(row["phase_sigma_deg"] < 5 for row in feeds["xy"])
    assert feeds["cross_hands_as_labeled"] > 0.25 > feeds["cross_hands_converted"]
    assert run.summary["solutions"]["solved"] == 22
    assert all(abs(c["figure"] - 1) < 0.05 for c in run.coherence)
    fit = run.position(npix=8, bootstrap=0)
    for got, sigma, more, truth in zip(fit.offset_mas, fit.sigma_mas, run.calibration_error(), TRUTH):
        assert abs(got - truth) < 3 * np.hypot(sigma, more)

    named = doppio.phaseref(LINEAR, **names, combine="all", feeds={"aa": "linear", "BB": "linear", "CC": "linear"})
    assert {s["known_from"] for s in named.feeds["stations"]} == {"named"}
    assert named.summary["solutions"] == run.summary["solutions"]
    # the phase is followed in time, on the calibrator's scans too; nothing steps here
    assert {p["source"] for p in feeds["track"]} == {"BRIGHT", "CAL"} and feeds["steps"] == []
    assert feeds["tone"] is None and all(w["in_a_step"] == 0 for w in feeds["left_out"])
    bright = doppio.phaseref(LINEAR, **names, combine="all", xy_calibrator=False, align="BRIGHT")
    assert {p["source"] for p in bright.feeds["track"]} == {"BRIGHT"}
    # a target said to be a tone that has no line: followed on nothing of it, and said
    tone = doppio.phaseref(LINEAR, **names, combine="all", target_circular="R")
    assert tone.feeds["tone"] is None and any("no band of it has a line" in w for w in tone.summary["warnings"])
    with pytest.raises(ValueError):
        doppio.phaseref(LINEAR, **names, combine="all", target_circular="Q")
    with pytest.raises(ValueError):
        doppio.phaseref(LINEAR, **names, combine="all", tone_file=LINEAR)
    # circular feeds: nothing of the kind
    assert doppio.phaseref(WEAK, **names, combine="all").feeds is None
    with pytest.raises(ValueError, match="linear"):
        doppio.phaseref(LINEAR, **names, combine="all", feeds={"AA": "elliptical"})
    with pytest.raises(ValueError, match="combine"):
        doppio.phaseref(LINEAR, **names, feeds={"AA": "linear"})
    with pytest.raises(doppio.MissingError, match="ZZ"):
        doppio.phaseref(LINEAR, **names, combine="all", feeds={"ZZ": "linear"})
    with pytest.raises(ValueError, match="do not look circular"):
        doppio.phaseref(LINEAR, **names, combine="all", feeds={s: "circular" for s in ("AA", "BB", "CC")})


def test_nothing_is_written_over_an_input(tmp_path, monkeypatch):
    original = NODDING.read_bytes()
    data = tmp_path / "nodding.fits"
    data.write_bytes(original)
    (tmp_path / "link.json").symlink_to(data)
    (tmp_path / "hard.uvf").hardlink_to(data)
    monkeypatch.chdir(tmp_path)
    run = doppio.phaseref("nodding.fits", calibrator="CAL", target="TARGET", check="CHECK")
    image = run.image(npix=32)
    # the paths given are still known from another directory
    (tmp_path / "elsewhere").mkdir()
    monkeypatch.chdir(tmp_path / "elsewhere")
    for path in [data, tmp_path / "link.json", tmp_path / "hard.uvf"]:
        for write in [run.write, run.write_solutions, image.write_fits]:
            with pytest.raises(ValueError, match="give the input and each output a different path"):
                write(path)
            assert data.read_bytes() == original
    run.write(tmp_path / "target.uvf")
    run.write_solutions(tmp_path / "solutions.json")
    assert json.loads((tmp_path / "solutions.json").read_text())["reference_station"] == "MK"


def test_a_position_says_what_speaks_against_it(run, tmp_path):
    names = {"calibrator": "CAL", "target": "TARGET", "check": "CHECK"}
    # three scans of the calibrator: the position is right, and its turns were not checked
    short = doppio.phaseref(SHORT, **names)
    with pytest.warns(UserWarning, match="rests on 3 calibrator scans and could not be checked"):
        fit = short.position()
    assert fit.offset_mas == pytest.approx(TRUTH, abs=0.1)
    assert "rests on 3 calibrator scans" in fit.summary["turns_not_checked"]
    assert fit.summary["do_not_trust"] is False and fit.summary["do_not_trust_because"] == []
    assert fit.summary["turns_not_checked"] in fit.warnings
    # one channel: the noise could put it in another lobe, so there is none
    with pytest.raises(doppio.MissingError, match="TARGET: the lobe is not certain"):
        doppio.phaseref(SHORT, **names, target_channels=(0, 1)).position()
    # the target, 0.9 mas from its phase center, in the place of the check source
    swapped = doppio.phaseref(NODDING, calibrator="CAL", target="CHECK", check="TARGET")
    with pytest.warns(UserWarning, match="do not trust the position of CHECK: the check source TARGET is"):
        fit = swapped.position()
    assert fit.summary["do_not_trust"] is True and "check source TARGET" in fit.summary["do_not_trust_because"][0]
    assert fit.summary["turns_not_checked"] is None
    # the same with its position given (0.8 mas east, 0.5 mas south of 10h, +32 deg): it is there
    known = ("10:00:00.00006289", "+31:59:59.9995")
    given = doppio.phaseref(NODDING, calibrator="CAL", target="CHECK", check="TARGET", check_position=known)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert given.position().summary["do_not_trust"] is False
    check = given.position("check", bootstrap=0).summary
    assert all(abs(x) < 3 for x in check["offset_in_sigma"].values())
    assert all(abs(x) < 0.1 for x in check["offset_from_known_position"].values() if isinstance(x, float))
    assert given.summary["sources"][2]["known_position"]["east_mas"] == pytest.approx(0.8, abs=1e-3)
    with pytest.raises(ValueError, match="check_position"):
        doppio.phaseref(NODDING, **names, check_position=("ten", "+31:59:59.9995"))
    with pytest.raises(ValueError, match="no check source named"):
        doppio.phaseref(NODDING, calibrator="CAL", target="CHECK", check_position=known)
    # nothing to say: nothing is said
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fit = run.position()
    assert fit.summary["do_not_trust"] is False and fit.summary["turns_not_checked"] is None

    # the files carry it
    cases = [(short, "unchecked"), (swapped, "distrust"), (run, None), (given, None)]
    for k, (source, status) in enumerate(cases):
        table, file = tmp_path / f"{k}.json", tmp_path / f"{k}.uvf"
        source.write_solutions(table)
        source.write(file)
        rows = json.loads(table.read_text())["positions"]
        assert (rows[0]["role"], rows[0]["status"]) == ("target", status)
        header = file.read_bytes()[:5760].decode("ascii", "replace")
        assert (f"PHSREFST= '{(status or '').upper()}'" in header) == (status is not None)
        assert ("PHSREFST" in header) == (status is not None)

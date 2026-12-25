"""Independent complex voltages. One reference visit before and after every weak scan."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from doppio.astrometry import Vis, read_idi, solve_carrier, inverse


def field(rng, times, freq, snr, source, *, iono=0., residual_ns=0.):
    stations = ("one", "two", "three")
    t = np.repeat(times, 3)
    a, b = np.tile([0, 2, 1], len(times)), np.tile([1, 0, 2], len(times))
    x = np.array([0., .005, -.003])
    y = np.array([0., -.002, .006])
    hour = t / 10000
    u = np.cos(hour) * (x[a] - x[b]) - np.sin(hour) * (y[a] - y[b])
    v = np.sin(hour) * (x[a] - x[b]) + np.cos(hour) * (y[a] - y[b])
    uvw = np.column_stack((u, v, np.zeros(len(t))))
    # No use of the production incidence matrix, unit or phase helpers.
    f0 = 6e9
    clock = np.array([0., .5, -.55])[None, :] + t[:, None] * [0., .003, -.002]
    arg = ((clock[np.arange(len(t)), b] - clock[np.arange(len(t)), a])[:, None] * freq / f0)
    geometric = np.deg2rad((u * source[0] + v * source[1]) / 3_600_000)
    arg -= 2 * np.pi * geometric[:, None] * freq
    iono, residual_ns = [np.broadcast_to(q, (3,)) for q in (iono, residual_ns)]
    arg += (iono[b] - iono[a])[:, None] * f0 / freq
    arg -= 2 * np.pi * (freq - f0) * (residual_ns[b] - residual_ns[a])[:, None] * 1.e-9
    noise = rng.normal(size=arg.shape) + 1j * rng.normal(size=arg.shape)
    return Vis(stations, t, a, b, uvw, freq, np.exp(1j * arg) + noise / snr,
               np.full(arg.shape, snr**2), np.full((len(t), 2), 1.), (1., .5))


def run(seed):
    rng = np.random.default_rng(seed)
    t = np.arange(41) * 70.
    carrier = field(rng, t, np.array([6.e9]), 50., (.34, -.26), iono=[0, .72, -.45])
    offsets = np.array([-60., -30., 30., 60.]) * 1.e6
    cal = field(rng, t[:-1]+35, 6.e9 + offsets, 3/np.sqrt(12), (0., 0.),
                iono=[0, .72, -.45], residual_ns=[0., .6, -.5])
    track = solve_carrier(carrier, [0], reference="one", max_gap_s=75, max_rate_hz=.002,
                          ionosphere_rad=[0, .72, -.45])
    return track, cal


def test_weak_calibrator_recovers_the_carrier_position():
    errors, delays = [], []
    for seed in range(300):
        track, cal = run(seed)
        result = inverse(track, cal, delay_sigma_ns=2., prior_mas=2.)
        if result.status != "ok":  # noise raised a lobe outside the prior above this one
            continue
        errors.append((result.offset_mas - [.34, -.26]) / np.sqrt(result.covariance_mas2.diagonal()))
        delays.append(result.delay_ns)
    z = np.asarray(errors)
    assert len(z) > 280
    print("z mean, rms, delays", z.mean(axis=0), np.sqrt((z*z).mean(axis=0)), np.mean(delays, axis=0))
    assert np.all(abs(z.mean(axis=0)) < .18)
    assert np.all(abs(np.sqrt((z*z).mean(axis=0)) - 1) < .18)
    assert np.allclose(np.mean(delays, axis=0), [0., .6, -.5], atol=.09)


def test_unconnected_rows_are_flagged_and_check_is_independent():
    track, cal = run(22)
    assert np.allclose(track.rate.mean(axis=0), [0., .003, -.002], atol=1.e-4)
    with pytest.raises(ValueError, match="distinct"):
        inverse(track, cal, delay_sigma_ns=2., check=cal)
    with pytest.raises(ValueError, match="distinct"):
        inverse(track, cal, delay_sigma_ns=2., check=replace(cal, vis=cal.vis.copy()))
    wrapped = (cal.direction[0] + 2 * np.pi, cal.direction[1])
    with pytest.raises(ValueError, match="distinct"):
        inverse(track, cal, delay_sigma_ns=2., check=replace(cal, direction=wrapped))
    with pytest.raises(ValueError, match="distinct"):
        inverse(track, cal, delay_sigma_ns=2., check=replace(cal, direction=(1., np.pi / 2)),
                carrier_direction=(0., np.pi / 2))
    other = replace(run(23)[1], direction=(1.01, .5))
    with pytest.raises(ValueError, match="distinct"):
        inverse(track, cal, delay_sigma_ns=2., check=other, carrier_direction=other.direction)
    result = inverse(track, cal, delay_sigma_ns=2., prior_mas=2., check=other)
    check = inverse(track, other, delay_sigma_ns=2., prior_mas=2.)
    assert np.allclose(result.check_mas, result.offset_mas - check.offset_mas)
    assert np.linalg.norm(result.check_mas) > 0
    assert np.all(track.elevations(cal) == 1)
    assert not track.transfer(replace(cal, time=cal.time - 100.)).weight[0].any()
    with pytest.raises(ValueError, match="bracket"):
        replace(track, valid=~track.valid).transfer(cal)
    with pytest.raises(ValueError, match="weak line"):
        solve_carrier(cal, [0], reference="one", max_gap_s=80, max_rate_hz=.002)


def test_four_product_input_and_model_guard():
    path = Path(__file__).parent / "fixtures" / "linear.fits"
    with pytest.warns(UserWarning, match="no band"):
        run = read_idi(path, carrier="TARGET", calibrator="CAL", hand="R", linear=True)
    assert run["CAL"].vis.shape == (99, 32)
    assert np.isfinite(run["CAL"].vis).all()
    with pytest.raises(ValueError, match="Context"):
        read_idi(path, carrier="TARGET", calibrator="CAL", hand="R", near_field={"TARGET":"orbit"})



def test_whole_second_priors_preserve_fractional_phases():
    _, cal = run(7)
    data = replace(cal, weight=np.full_like(cal.weight, 1.e4),
                   vis=np.exp(1j*(cal.b-cal.a)[:, None]*.48)*np.ones_like(cal.vis))
    a, b = [solve_carrier(data, [0], reference="one", max_gap_s=90, max_rate_hz=.002, delay_s=d)
            for d in [np.zeros(3, dtype=int), 0.]]
    assert np.allclose(a.phase, b.phase)
    assert np.allclose(a.phase[0], [0., .48, .96])



def test_same_idi_weak_calibrator_in_both_directions(tmp_path):
    """One 10 s carrier visit brackets each 30 s calibrator scan with the next."""
    import doppio
    fits = pytest.importorskip("astropy.io.fits")
    template = Path(__file__).parent / "fixtures" / "linear.fits"
    with fits.open(template) as hdu:
        hdu[0] = fits.PrimaryHDU()
        hdu["ARRAY_GEOMETRY"].data["MNTSTA"][:] = 1  # equatorial
        u = hdu["UV_DATA"]
        offsets = hdu["FREQUENCY"].data[0][1]
        freq = np.array([8.4e9 + b + k * 4e6 for b in offsets for k in range(8)])
        line = 16
        rng = np.random.default_rng(42)
        t = np.arange(41) * 70.
        visits = (t[:-1, None] + [25, 35, 45]).ravel()
        cal = field(rng, visits, freq, 3 / np.sqrt(32 * 3 * 3), (0., 0.))
        tone = field(rng, t, freq, 50., (.34, -.26))
        n = len(cal.time) + len(tone.time)
        table = fits.BinTableHDU.from_columns(u.columns, nrows=n, header=u.header)
        v = table.data
        for start, data, src in [(0, cal, 1), (len(cal.time), tone, 2)]:
            sl = slice(start, start + len(data.time))
            v["BASELINE"][sl] = (data.a + 1) * 256 + data.b + 1
            v["TIME"][sl] = (data.time + 5000) / 86400
            v["DATE"][sl] = u.data["DATE"][0]
            v["SOURCE"][sl] = src
            v["INTTIM"][sl] = 10
            v["WEIGHT"][sl] = data.weight[:, :1]
            for k, col in enumerate(["UU", "VV", "WW"]):
                v[col][sl] = data.uvw[:, k]
            z = np.zeros((len(data.time), 32, 4, 2))
            z[:, :, 0, 0] = data.vis.real
            z[:, :, 0, 1] = data.vis.imag
            if src == 2:
                z[:, np.arange(32) != line, 0, :] = rng.normal(size=(len(data.time), 31, 2)) / 50
            z[:, :, 1, :] = z[:, :, 0, :]
            v["FLUX"][sl] = z.reshape(len(data.time), -1)
        table.data = table.data[np.argsort(table.data["TIME"], kind="stable")]
        hdu["UV_DATA"] = table
        path = tmp_path / "inverse.fits"
        hdu.writeto(path)

    ordinary = doppio.phaseref(path, calibrator="CAL", target="TARGET")
    assert len(ordinary.visibilities()["vis"]) == 0
    d = read_idi(path, carrier="TARGET", calibrator="CAL", hand="R")
    track = solve_carrier(d["TARGET"], [line], reference="AA", max_gap_s=75, max_rate_hz=.002)
    result = inverse(track, d["CAL"], delay_sigma_ns=1., prior_mas=2.)
    print(result)
    import json
    import subprocess
    import sys
    command = [
        sys.executable, "-m", "doppio.astrometry", str(path), "--carrier", "TARGET",
        "--calibrator", "CAL", "--channels", str(line), "--reference", "AA", "--hand", "R",
        "--max-gap-s", "75", "--max-rate-hz", ".002", "--delay-sigma-ns", "1", "--model-applied",
    ]
    cli = subprocess.check_output([*command, "--prior-mas", "2"])
    assert json.loads(cli)["status"] == "ok"
    # A lobe 4.5 mas away fits almost as well. A start next to it must not turn it into the answer.
    for start in (["-4", "0"], ["0", "0"], ["-4", "0", "--prior-mas", "3"]):
        run = subprocess.run([*command, "--initial-mas", *start], text=True, capture_output=True)
        report = json.loads(run.stdout)
        assert run.returncode == 5 and report["offset_mas"] is None and report["covariance_mas2"] is None
        expected = "edge" if "3" in start else "ambiguous"
        assert report["status"] == expected and run.stdout.startswith('{"status": "' + expected)
        assert run.stderr.startswith(expected.upper())
        found = np.array([c["offset_mas"] for c in report["candidates"]])
        assert np.linalg.norm(found - [.34, -.26], axis=1).min() < .2
        assert np.linalg.norm(found - [-3.88, 1.37], axis=1).min() < .2

    # The same file with fractional weights, and with weights 100 times too large.
    for name, factor in [("fractional", 1 / 2500.), ("large", 100.)]:
        scaled = tmp_path / f"{name}.fits"
        with fits.open(path) as hdu:
            hdu["UV_DATA"].data["WEIGHT"][:] *= factor
            hdu.writeto(scaled)
        run = subprocess.run([str(scaled) if x == str(path) else x for x in command] + ["--prior-mas", "2"],
                             text=True, capture_output=True)
        if factor < 1:
            assert run.returncode == 1 and "weights are too small" in run.stderr and "graph" not in run.stderr
        else:
            report = json.loads(run.stdout)
            error = np.array(report["offset_mas"]) - [.34, -.26]
            assert error @ np.linalg.solve(report["covariance_mas2"], error) < 9.2
            assert any("weights are too large" in text for text in report["warnings"])
    for invalid in ("CAL", "TARGET"):
        duplicate = subprocess.run([*command, "--check", invalid], text=True, capture_output=True)
        assert duplicate.returncode == 2 and "distinct" in duplicate.stderr and not duplicate.stdout
    assert np.allclose(json.loads(cli)["offset_mas"], result.offset_mas)
    assert result.rows == 360 and result.snr > 15
    assert np.all(abs(result.offset_mas - [.34, -.26]) < np.sqrt(result.covariance_mas2.diagonal()))


def test_missing_epochs_and_multiband_phase_branches():
    rng = np.random.default_rng(21)
    t = np.array([0., 10., 20., 200., 210.])
    sky = field(rng, t, np.array([6.e9]), 100., (0., 0.))
    sky.weight[sky.time == 10] = 0.
    with pytest.warns(UserWarning, match="Excluded 1"):
        track = solve_carrier(sky, [0], reference="one", max_gap_s=25, max_rate_hz=.005)
    assert track.valid.tolist() == [True, False, True]
    other = field(rng, [5., 100., 210.], np.array([6.04e9]), 4., (0., 0.))
    with pytest.warns(UserWarning, match="half a turn"):
        result = track.transfer(other)
    assert (result.weight[:, 0] > 0).tolist() == [True]*3 + [False]*3 + [True]*3


def globe(seed, offset, total_snr, hours, sigma_ns=.3):
    """Tone and continuum on six stations out to 8,000 km, from arrival times alone.

    Stations turn with the Earth. Every phase is -2 pi f (arrival time minus
    the time expected for the catalog direction), second station minus first.
    """
    rng = np.random.default_rng(seed)
    lat, lon = np.deg2rad([(50.5, 6.9), (57.4, 11.9), (44.5, 11.6), (40.5, -3.1), (-25.9, 27.7), (31.1, 121.2)]).T
    radius = 6371e3 / 299792458.
    mas = np.pi / 648e6
    clock = rng.normal(size=6) * sigma_ns * 1.e-9
    drift = rng.normal(size=6) * 3.e-14

    def arrive(t, ra, dec):
        hour = 7.292115e-5 * t[:, None] + lon - ra
        return -radius * (np.cos(lat) * np.cos(dec) * np.cos(hour) + np.sin(lat) * np.sin(dec))

    def observe(t, ra, dec, east, north, freq, snr):
        late = arrive(t, ra + east * mas / np.cos(dec), dec + north * mas) - arrive(t, ra, dec)
        late = late + clock + t[:, None] * drift
        step = 1.e-6
        u = -(arrive(t, ra + step, dec) - arrive(t, ra - step, dec)) / (2 * step * np.cos(dec))
        v = -(arrive(t, ra, dec + step) - arrive(t, ra, dec - step)) / (2 * step)
        a, b = np.triu_indices(6, 1)
        def flat(x):
            return (x[:, a] - x[:, b]).ravel()
        vis = np.exp(2j * np.pi * flat(late)[:, None] * freq)
        vis += (rng.normal(size=vis.shape) + 1j * rng.normal(size=vis.shape)) / snr
        n = len(t)
        return Vis(tuple("ABCDEF"), np.repeat(t, 15), np.tile(a, n), np.tile(b, n),
                   np.column_stack((flat(u), flat(v), np.zeros(15 * n))), freq, vis,
                   np.full(vis.shape, snr**2), np.ones((15 * n, 2)), (ra, dec))

    t = np.arange(int(hours * 30) + 1) * 120.
    freq = 8.4e9 + np.array([-60., -40., -20., -5., 5., 20., 40., 60.]) * 1.e6
    line = observe(t, 1., .44, *offset, np.array([8.4e9]), 50.)
    cal = observe(t[:-1] + 60., 1.0004, .4403, 0., 0., freq, total_snr / np.sqrt(15 * 8 * (len(t) - 1)))
    return solve_carrier(line, [0], reference="A", max_gap_s=121., max_rate_hz=.002), cal


def test_the_search_finds_the_true_lobe_inside_the_prior():
    """The fringe is 0.9 mas here, so a fit from the center lands in another lobe."""
    right = 0
    for seed in range(24):
        prior = (1., 10.)[seed % 2]
        angle = 2.4 * seed
        offset = .85 * prior * np.array([np.cos(angle), np.sin(angle)])
        result = inverse(*globe(seed, offset, 40., 2.), delay_sigma_ns=.3, prior_mas=prior)
        if result.status == "ok":
            error = result.offset_mas - offset
            assert error @ np.linalg.solve(result.covariance_mas2, error) < 25.
            right += 1
    assert right >= 22


def test_a_genuine_ambiguity_is_reported_with_the_true_lobe_among_the_candidates():
    """At 10 sigma in 20 minutes, dozens of lobes fit about equally well."""
    offset = np.array([4., -5.])
    for seed in range(6):
        result = inverse(*globe(100 + seed, offset, 10., 1 / 3), delay_sigma_ns=.3)
        assert result.status == "ambiguous" and "no single position" in result.message
        assert result.offset_mas is None and result.covariance_mas2 is None and result.delay_ns is None
        assert len(result.candidates) > 1 and result.prior_mas == 10.
        assert all(c["inside_prior"] and c["delta_chi2"] < c["margin"] for c in result.candidates[1:])

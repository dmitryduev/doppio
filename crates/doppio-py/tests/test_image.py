"""doppio.image and doppio.position on synthetic visibilities: arrays made here, and a UVFITS file
the Rust tests wrote (crates/doppio/tests/image.rs)."""

import pathlib

import numpy as np
import pytest

import doppio

MAS = np.pi / 180 / 3600e3
SYNTH = pathlib.Path(__file__).parent / "fixtures" / "synth.uvf"
TRUTH = (0.2, -0.1)  # the source of the file: east, north [mas]


def observe(east, north, flux=2.0, noise=0.05, n=3000, scans=30):
    """Visibilities of a point source `east`, `north` [mas] of the phase center."""
    rng = np.random.default_rng(5)
    u, v = rng.normal(0, 1.5e8, (2, n))
    vis = flux * np.exp(-2j * np.pi * (u * east + v * north) * MAS)
    vis += rng.normal(0, noise, n) + 1j * rng.normal(0, noise, n)
    time = np.repeat(np.arange(scans) * 600.0, n // scans) + np.tile(np.arange(n // scans) * 2.0, scans)
    return u, v, vis, np.full(n, noise**-2), time


def test_arrays():
    u, v, vis, weight, time = observe(0.3, -0.15)
    image = doppio.image(u=u, v=v, vis=vis, weight=weight, time=time, npix=256, cell_mas=0.05)
    assert image.image.shape == image.beam.shape == (256, 256) and image.npix == 256
    assert image.cell_mas == pytest.approx(0.05) and image.beam[128, 128] == pytest.approx(1)
    # east is to the left, north is up
    iy, ix = np.unravel_index(np.argmax(image.image), image.image.shape)
    assert (ix, iy) == (128 - 6, 128 - 3)
    assert image.peak == pytest.approx(2.0, abs=0.01)
    assert image.peak_offset_mas == pytest.approx((0.3, -0.15), abs=0.01)
    major, minor, _ = image.restoring_beam
    assert 0.2 < minor <= major < 1.0
    assert image.summary["input"]["visibilities"] == 3000 and image.summary["input"]["scans"] == 30
    assert image.noise == pytest.approx(0.05 / np.sqrt(3000), rel=1e-6)
    with pytest.raises(ValueError, match="phase center"):
        image.write_fits("never.fits")

    fit = doppio.position(u=u, v=v, vis=vis, weight=weight, time=time, scan=time // 600)
    for got, sigma, boot, expected in zip(fit.offset_mas, fit.sigma_mas, fit.bootstrap_sigma_mas, (0.3, -0.15)):
        assert abs(got - expected) < 3 * sigma and sigma < 0.002
        assert 0.6 < boot / sigma < 1.6
    assert fit.flux == pytest.approx(2.0, abs=4 * fit.flux_sigma) and fit.chi2_reduced == pytest.approx(1, abs=0.1)
    assert fit.fwhm_mas is None and fit.ellipse_mas[0] >= fit.ellipse_mas[1]
    assert fit.summary["position"] is None and fit.summary["bootstrap_replicates"] == 200
    # no other lobe is in the running, and the offset is from the phase center of the arrays
    assert fit.ambiguous is False and fit.summary["lobes"]["competing"] == 0
    assert (fit.lobes[0]["east_mas"], fit.lobes[0]["bootstrap_share"]) == (fit.offset_mas[0], 1.0)
    assert fit.summary["reference"]["is"] == "the phase center of the arrays" and fit.summary["epoch"] is None
    # lists and no weights; single precision images the same source
    plain = doppio.position(u=list(u), v=list(v), vis=list(vis), bootstrap=0)
    assert plain.offset_mas == pytest.approx(fit.offset_mas, abs=1e-9) and plain.bootstrap_sigma_mas is None
    alone = doppio.position(u=u, v=v, vis=vis, lobes=1, bootstrap=0)
    assert alone.ambiguous is None and alone.lobes == [] and alone.summary["lobes"] is None
    single = doppio.image(u=u, v=v, vis=vis, npix=256, cell_mas=0.05, precision="f32", method="nufft")
    assert np.abs(single.image - image.image).max() < 1e-4


def test_file(tmp_path):
    image = doppio.image(SYNTH, npix=256, output=tmp_path / "dirty.fits", beam_output=tmp_path / "beam.fits")
    assert image.peak_offset_mas == pytest.approx(TRUTH, abs=0.02)
    info = image.summary["input"]
    assert (info["format"], info["source"], info["visibilities"], len(info["antennas"])) == ("UVFITS", "SYNTH", 360, 6)
    header = (tmp_path / "dirty.fits").read_bytes()[:2880].decode()
    assert "CTYPE1  = 'RA---SIN'" in header and "BUNIT   = 'JY/BEAM '" in header
    assert (tmp_path / "beam.fits").stat().st_size == (tmp_path / "dirty.fits").stat().st_size
    assert "256 x 256 pixels" in repr(image)

    fit = doppio.position(SYNTH, bootstrap=100, seed=3)
    for got, sigma, expected in zip(fit.offset_mas, fit.sigma_mas, TRUTH):
        assert abs(got - expected) < 3 * sigma
    assert fit.summary["position"]["ra"].startswith("19h05m54.93") and "east" in repr(fit)
    reference, epoch = fit.summary["reference"], fit.summary["epoch"]
    assert (reference["is"], reference["frame"]) == ("the phase center of the data", "J2000")
    assert "spacecraft" in reference["meaning"] and epoch["start"] < epoch["mean"] < epoch["stop"]
    assert fit.ambiguous is False
    assert len(fit.summary["provenance"]["inputs"][0]["sha256"]) == 64
    wide = doppio.position(SYNTH, model="gaussian", bootstrap=0)
    assert wide.fwhm_mas is None or wide.fwhm_mas < 0.1


def test_three_stations_are_ambiguous():
    """Three stations for five minutes: many lobes fit nearly as well, and the result says so."""
    lat, lon = np.radians([[19.8, 35.8, 17.8], [-155.5, -106.2, -64.6]])
    xyz = 6371e3 * np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    dec, hour_angle = np.radians(30), np.radians(106.2) + 2 * np.pi / 86164.1 * 30 * np.arange(10)
    u, v = [], []
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        x, y, z = xyz[:, b] - xyz[:, a]
        u.append(x * np.sin(hour_angle) + y * np.cos(hour_angle))
        v.append(-x * np.sin(dec) * np.cos(hour_angle) + y * np.sin(dec) * np.sin(hour_angle) + z * np.cos(dec))
    u, v = np.concatenate(u) * 8.4e9 / 299792458, np.concatenate(v) * 8.4e9 / 299792458
    rng = np.random.default_rng(3)
    vis = np.exp(-2j * np.pi * (u * 0.6 + v * -0.4) * MAS) + rng.normal(0, 0.2, 30) + 1j * rng.normal(0, 0.2, 30)
    fit = doppio.position(u=u, v=v, vis=vis, weight=np.full(30, 25.0), npix=64)
    assert fit.ambiguous is True and fit.summary["lobes"]["competing"] >= 1 and fit.bootstrap_sigma_mas is None
    competing = fit.lobes[: fit.summary["lobes"]["competing"] + 1]
    assert all(lobe["likelihood_ratio"] > 0.01 for lobe in competing) and competing[0]["delta_chi2"] == 0
    # the source is one of them
    assert min(np.hypot(lobe["east_mas"] - 0.6, lobe["north_mas"] + 0.4) for lobe in competing) < 0.1


def test_mistakes(tmp_path):
    u, v, vis, weight, time = observe(0.0, 0.0, n=300)
    with pytest.raises(ValueError, match="a file, or the arrays"):
        doppio.image()
    with pytest.raises(ValueError, match="a file, or the arrays"):
        doppio.image(SYNTH, u=u, v=v, vis=vis)
    with pytest.raises(ValueError, match="different lengths"):
        doppio.image(u=u, v=v[:-1], vis=vis)
    with pytest.raises(ValueError, match="weighting"):
        doppio.image(u=u, v=v, vis=vis, weighting="briggs")
    with pytest.raises(ValueError, match="model"):
        doppio.position(u=u, v=v, vis=vis, model="disc")
    with pytest.raises(ValueError, match="aliased"):
        doppio.image(u=u, v=v, vis=vis, cell_mas=5)
    with pytest.raises(ValueError, match="polarization"):
        doppio.image(SYNTH, polarization="Q")
    with pytest.raises(doppio.MissingError):
        doppio.image(SYNTH, polarization="XX")
    with pytest.raises(doppio.MissingError):
        doppio.image(tmp_path / "none.uvf")
    # input that would be passed over in silence
    with pytest.raises(ValueError, match="band 0 is named twice"):
        doppio.position(SYNTH, bands=[0, 0])
    with pytest.raises(doppio.MissingError, match="UVFITS source NOSUCH"):
        doppio.image(SYNTH, source="NOSUCH")
    with pytest.raises(ValueError, match="robustness"):
        doppio.image(u=u, v=v, vis=vis, weighting="robust", robust=float("nan"))


def test_gaussian_on_a_point_source_and_few_scans():
    """A Gaussian fitted to a point source converges with every bootstrap replicate; a bootstrap
    over fewer than five scans carries a warning."""
    fit = doppio.position(SYNTH, model="gaussian", bootstrap=100)
    assert fit.offset_mas == pytest.approx(TRUTH, abs=0.01) and fit.ambiguous is False
    assert (fit.summary["bootstrap_replicates"], fit.summary["bootstrap_dropped"]) == (100, 0)
    assert fit.warnings == [] and fit.bootstrap_sigma_mas is not None
    assert doppio.image(SYNTH).summary["warnings"] == []

    u, v, vis, weight, time = observe(0.2, -0.1, n=400, scans=4)
    few = doppio.position(u=u, v=v, vis=vis, weight=weight, time=time, bootstrap=50, scan_gap=100)
    assert few.summary["input"]["scans"] == 4 and len(few.warnings) == 1
    assert "draws from 4 scans" in few.warnings[0] and few.summary["warnings"] == few.warnings


def test_clean(tmp_path):
    image = doppio.image(SYNTH, npix=64, cell_mas=0.05)
    assert image.model is image.residual is None
    with pytest.raises(ValueError, match="deconvolve"):
        doppio.image(SYNTH, threshold=0.005)
    restored = doppio.image(SYNTH, npix=64, cell_mas=0.05, deconvolve="clean", threshold=0.005)
    assert restored.model.shape == restored.residual.shape == (64, 64)
    assert np.max(np.abs(restored.residual)) <= 0.005
    assert np.unravel_index(restored.model.argmax(), restored.model.shape) == (30, 28)
    assert restored.model.sum() == pytest.approx(1.5, abs=0.01)
    assert restored.peak_offset_mas == pytest.approx(TRUTH, abs=0.002)
    assert np.array_equal(image.beam, restored.beam)
    summary = restored.summary["reconstruction"]
    assert summary["model_flux_jy"] == pytest.approx(restored.model.sum())
    assert summary["residual_rms_jy_per_beam"] < image.rms
    for plane in ("image", "residual", "model"):
        path = tmp_path / f"{plane}.fits"
        restored.write_fits(path, plane=plane)
        header = path.read_bytes()[:2880].decode()
        assert ("JY/PIXEL" in header) == (plane == "model")
        assert ("BMAJ" in header) == (plane != "model")
        assert ("restored image" in header) == (plane == "image")


def test_image_selfcal():
    u, v, vis, weight, time = observe(0.1, -0.1, noise=0.01, n=600)
    kwargs = dict(npix=48, cell_mas=0.05, deconvolve="clean", threshold=0.05, self_cal=True)
    with pytest.raises(doppio.MissingError, match="antenna"):
        doppio.image(u=u, v=v, vis=vis, **kwargs)
    a, b = np.tile([[4, 6, 11], [6, 11, 4]], 200)
    corrupt = vis * np.exp(0.05j * (a - b))
    with pytest.warns(UserWarning, match="astrometry"):
        result = doppio.image(
            u=u, v=v, vis=corrupt, weight=weight, time=time,
            scan=time // 600, antenna1=a, antenna2=b, **kwargs
        )
    assert result.peak == pytest.approx(2, abs=0.005)
    gains = result.summary["reconstruction"]["phases"]
    assert len(gains) == 90
    for gain in gains:
        assert gain["radians"] == pytest.approx(0.05 * (gain["antenna"] - gain["reference"]), abs=0.01)


@pytest.mark.parametrize("algorithm", ["clean", "rml"])
def test_selfcal_of_noise_is_skipped_and_said(algorithm):
    """Noise and no source: no model, no phases, and the reason as a warning and in the summary."""
    u, v, vis, weight, time = observe(0.0, 0.0, flux=0.0, noise=1.0, n=600)
    a, b = np.tile([[4, 6, 11], [6, 11, 4]], 200)
    with pytest.warns(UserWarning, match="self-calibration was skipped"):
        result = doppio.image(
            u=u, v=v, vis=vis, weight=weight, time=time,
            scan=time // 600, antenna1=a, antenna2=b, npix=48, cell_mas=0.05, deconvolve=algorithm, self_cal=True
        )
    summary = result.summary
    assert summary["reconstruction"]["phases"] == [] and not summary["reconstruction"]["significant"]
    assert not result.model.any()
    assert any("No significant emission" in s for s in summary["warnings"])


def test_positive_rml_model():
    options = dict(npix=32, cell_mas=0.05, deconvolve="rml", iterations=150)
    result = doppio.image(SYNTH, regularization=0.01, smoothness=0.0, **options)
    assert result.peak_offset_mas == pytest.approx(TRUTH, abs=0.003)
    assert result.model.sum() == pytest.approx(1.49, abs=0.03)
    assert result.model.min() >= 0
    stats = result.summary["reconstruction"]["rml"]
    assert stats["objective"] < stats["initial_objective"] * 0.05
    assert stats["regularization_jy"] == 0.01
    with pytest.raises(ValueError, match="threshold"):
        doppio.image(SYNTH, threshold=1, **options)


def test_image_backend():
    for command in (doppio.image, doppio.position):
        with pytest.raises(ValueError, match="direct"):
            command(SYNTH, method="direct", backend="cuda")
        with pytest.raises(ValueError, match="backend"):
            command(SYNTH, backend="invalid")
    implicit = doppio.image(SYNTH, npix=32)
    explicit = doppio.image(SYNTH, npix=32, backend="cpu")
    assert np.array_equal(implicit.image, explicit.image)
    assert implicit.summary == explicit.summary


def test_rml_reports_iteration_cap_and_smoothing_bias(tmp_path):
    image = doppio.image(SYNTH, npix=32, deconvolve="rml", iterations=1, regularization=0.01, smoothness=0.1)
    report = image.summary["reconstruction"]
    assert not report["converged"]
    assert report["rml"]["projected_gradient"] > report["rml"]["tolerance"]
    assert any("did not converge" in s for s in image.summary["warnings"])
    assert any("halo" in s for s in image.summary["warnings"])
    destination = tmp_path / "restored.fits"
    image.write_fits(destination)
    header = destination.read_bytes()
    history = b"".join(header[i + 8 : i + 80] for i in range(0, len(header), 80) if header[i : i + 8] == b"HISTORY ")
    for warning in image.summary["warnings"]:
        assert warning.encode("ascii") in history


def test_image_outputs_protect_input_and_other_planes(tmp_path, monkeypatch):
    source = tmp_path / "cal.uvf"
    source.write_bytes(SYNTH.read_bytes())
    alias = tmp_path / "alias.uvf"
    alias.hardlink_to(source)
    monkeypatch.chdir(tmp_path)
    image = doppio.image("cal.uvf", npix=32)
    monkeypatch.chdir(tmp_path.parent)
    with pytest.raises(ValueError, match="different"):
        image.write_fits(alias)
    assert source.read_bytes() == SYNTH.read_bytes()
    output = tmp_path / "shared.fits"
    (tmp_path / "sub").mkdir()
    with pytest.raises(ValueError, match="different"):
        doppio.image(source, npix=32, output=output, beam_output=tmp_path / "sub" / ".." / output.name)
    assert not output.exists()

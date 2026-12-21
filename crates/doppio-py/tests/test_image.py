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
    """Visibilities of a point source `east`, `north` [mas] of the phase centre."""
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
    with pytest.raises(ValueError, match="phase centre"):
        image.write_fits("never.fits")

    fit = doppio.position(u=u, v=v, vis=vis, weight=weight, time=time)
    for got, sigma, boot, expected in zip(fit.offset_mas, fit.sigma_mas, fit.bootstrap_sigma_mas, (0.3, -0.15)):
        assert abs(got - expected) < 3 * sigma and sigma < 0.002
        assert 0.6 < boot / sigma < 1.6
    assert fit.flux == pytest.approx(2.0, abs=4 * fit.flux_sigma) and fit.chi2_reduced == pytest.approx(1, abs=0.1)
    assert fit.fwhm_mas is None and fit.ellipse_mas[0] >= fit.ellipse_mas[1]
    assert fit.summary["position"] is None and fit.summary["bootstrap_replicates"] == 200
    # lists and no weights; single precision images the same source
    plain = doppio.position(u=list(u), v=list(v), vis=list(vis), bootstrap=0)
    assert plain.offset_mas == pytest.approx(fit.offset_mas, abs=1e-9) and plain.bootstrap_sigma_mas is None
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
    assert len(fit.summary["provenance"]["inputs"][0]["sha256"]) == 64
    wide = doppio.position(SYNTH, model="gaussian", bootstrap=0)
    assert wide.fwhm_mas is None or wide.fwhm_mas < 0.1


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
    with pytest.raises(ValueError, match="polarisation"):
        doppio.image(SYNTH, polarisation="Q")
    with pytest.raises(doppio.MissingError):
        doppio.image(SYNTH, polarisation="XX")
    with pytest.raises(doppio.MissingError):
        doppio.image(tmp_path / "none.uvf")

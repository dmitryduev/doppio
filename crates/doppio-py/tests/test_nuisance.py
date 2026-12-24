"""An independent spherical-Earth simulation with wet paths and a dispersive screen."""

from dataclasses import replace
from itertools import combinations
import numpy as np
import pytest

from doppio.astrometry import Vis
from doppio.nuisance import fit_position


def observation(seed, *, zenith, tec, noise, differential=True, line=None):
    rng = np.random.default_rng(seed)
    stations = ("A", "B", "C", "D", "E")
    lat = np.radians([25., 49., 14., 37., 52.])
    lon = np.radians([-22., 7., 16., -15., 24.])
    dec = np.radians(28.)
    freq = 1e9 * np.array([2.3, 4.9, 8.4, 11.])
    shape = (17, len(stations))
    h = lon + np.radians(np.linspace(-40., 40., shape[0]))[:, None]
    u = np.cos(lat) * np.sin(h)
    v = np.sin(lat) * np.cos(dec) - np.cos(lat) * np.sin(dec) * np.cos(h)
    radius = 6371000.
    coordinates = np.stack([u, v, np.zeros_like(u)], axis=-1) * radius / 299792458.
    pairs = list(combinations(range(len(stations)), 2))
    a, b = np.tile(pairs, (shape[0], 1)).T
    t = np.repeat(np.arange(shape[0]), len(pairs))
    uvw = coordinates[t, b] - coordinates[t, a]

    def pointing(hour, declination):
        return np.arcsin(np.sin(lat) * np.sin(declination) + np.cos(lat) * np.cos(declination) * np.cos(hour))

    el = pointing(h, dec)
    ref = pointing(h - np.radians(3.), dec - np.radians(4.))
    wet_ps, electrons = rng.normal(size=(2, len(stations))) * np.array([zenith, tec])[:, None]

    def station_phase(elevation, at=freq):
        wet = wet_ps * 1e-12 / np.sin(elevation)
        shell = (6371. / 6821.) * np.cos(elevation)
        ion = 40.3 * 1e16 * electrons / (299792458. * np.sqrt(1 - shell**2))
        return -2 * np.pi * (wet[..., None] * at - ion[..., None] / at)

    station = station_phase(el)
    if differential:
        station -= station_phase(ref) if line is None else station_phase(ref, line) * (freq / line)
    truth = np.array([0.18, -0.25])
    delay = np.radians(uvw[:, :2] @ truth / 3600000.)
    phase = station[t, b] - station[t, a] - 2 * np.pi * delay[:, None] * freq
    data = 1.4 * np.exp(1j * phase) + noise * (rng.normal(size=phase.shape) + 1j * rng.normal(size=phase.shape))

    def endpoints(array):
        return np.stack([array[t, a], array[t, b]], axis=1)

    rows = Vis(stations, 1200. * t, a, b, uvw, freq, data, np.full_like(phase, noise**-2), endpoints(el), (1., dec))
    return rows, endpoints(ref) if differential else None, truth, wet_ps, electrons


@pytest.mark.parametrize("differential", [True, False])
def test_station_signs_and_units(differential):
    z, i = (25., 0.4) if differential else (0.5, 0.015)
    data, ref, truth, wet, tec = observation(77, zenith=z, tec=i, noise=1e-5, differential=differential)
    fit = fit_position(data, reference_elevation=ref, zenith_sigma_ps=z, tec_sigma=i)
    np.testing.assert_allclose(fit.offset_mas, truth, atol=0.0003)
    np.testing.assert_allclose(fit.zenith_ps, wet, atol=0.01)
    np.testing.assert_allclose(fit.tec, tec, atol=0.001)
    np.testing.assert_allclose(fit.flux, 1.4, atol=1e-5)
    assert fit.covariance.shape == (12, 12)


def test_check_source_coverage():
    errors, naive = [], []
    for seed in range(120):
        data, ref, truth, _, _ = observation(seed, zenith=28., tec=0.4, noise=0.36)
        fit = fit_position(data, reference_elevation=ref, zenith_sigma_ps=28., tec_sigma=0.4)
        fixed = fit_position(data, reference_elevation=ref, zenith_sigma_ps=1e-6, tec_sigma=1e-6)
        errors.append(np.linalg.solve(np.linalg.cholesky(fit.covariance[:2, :2]), fit.offset_mas - truth))
        naive.append((fixed.offset_mas - truth) / fixed.sigma_mas)
    rms = np.sqrt(np.mean(np.square(errors), axis=0))
    print("check source RMS", rms, "thermal only", np.sqrt(np.mean(np.square(naive), axis=0)))
    assert np.all((0.75 < rms) & (rms < 1.25))
    assert np.sqrt(np.mean(np.square(naive))) > 2.


def test_flags_geometry_priors_and_nondetection():
    data, ref, *_ = observation(2, zenith=25., tec=0.4, noise=0.15)
    kw = dict(reference_elevation=ref, zenith_sigma_ps=25., tec_sigma=0.4)
    weight = data.weight.copy()
    weight[::3] = 0.
    masked = replace(data, weight=weight, vis=np.where(weight, data.vis, np.nan))
    ref_masked = np.where(weight[:, :1], ref, np.nan)
    keep = weight[:, 0] > 0
    a = fit_position(masked, **(kw | dict(reference_elevation=ref_masked)))
    b = fit_position(data.select(keep), **(kw | dict(reference_elevation=ref[keep])))
    np.testing.assert_allclose(a.offset_mas, b.offset_mas)
    with pytest.raises(ValueError, match="elevation"):
        fit_position(data, **(kw | dict(reference_elevation=np.zeros_like(ref))))
    with pytest.raises(ValueError, match="prior"):
        fit_position(data, **(kw | dict(tec_sigma=np.inf)))
    with pytest.raises(ValueError, match="geometry"):
        fit_position(replace(data, uvw=np.zeros_like(data.uvw)), **kw)
    with pytest.raises(ValueError, match="detected"):
        fit_position(replace(data, vis=np.zeros_like(data.vis)), **kw)


def test_reference_line_scaled_as_delay():
    line = 8.09e9
    data, ref, truth, wet, tec = observation(101, zenith=4., tec=0.03, noise=1e-4, line=line)
    kw = dict(reference_elevation=ref, zenith_sigma_ps=5., tec_sigma=0.05, reference_frequency_hz=line)
    fit = fit_position(data, **kw)
    np.testing.assert_allclose(fit.offset_mas, truth, atol=0.0002)
    np.testing.assert_allclose(fit.zenith_ps, wet, atol=0.03)
    np.testing.assert_allclose(fit.tec, tec, atol=0.001)
    swapped = replace(data, a=data.b, b=data.a, vis=data.vis.conj(), uvw=-data.uvw, elevation=data.elevation[:, ::-1])
    reverse = fit_position(swapped, **(kw | dict(reference_elevation=ref[:, ::-1])))
    np.testing.assert_allclose(fit.offset_mas, reverse.offset_mas)
    np.testing.assert_allclose(fit.covariance, reverse.covariance)


def test_reference_line_has_no_leverage_on_common_atmosphere():
    # At the line frequency and the same elevation the station phase cancels.
    # Even a very bright source must leave these priors unchanged.
    data, _, truth, *_ = observation(51, zenith=0., tec=0., noise=1e-6)
    mono = replace(data, vis=data.vis[:, 2:3], weight=data.weight[:, 2:3], freq=data.freq[2:3])
    fit = fit_position(mono, reference_elevation=mono.elevation, reference_frequency_hz=mono.freq[0],
                       zenith_sigma_ps=20., tec_sigma=5., initial_mas=truth)
    np.testing.assert_allclose(fit.offset_mas, truth, atol=1e-6)
    np.testing.assert_allclose(fit.covariance[2:, 2:], np.diag([400.] * 5 + [25.] * 5), atol=1e-10)
    np.testing.assert_allclose(fit.tec, 0., atol=1e-8)

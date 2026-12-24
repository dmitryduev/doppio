"""A moving, frequency-dependent planar station screen across the RA wrap."""

from dataclasses import replace
import numpy as np
import pytest

from doppio.astrometry import Vis
from doppio.multiview import transfer


KW = dict(reference="B", max_gap_s=65., max_rate_hz=0.004, max_gradient_rad_per_rad=40.)


def field(x, y, seconds=(0., 60., 120.), sky_phase=0., seed=None):
    # Inverse tangent projection at RA=0, dec=0. Shift one calibrator past 360 degrees.
    ra = np.arctan(x) % (2 * np.pi)
    dec = np.arctan2(y, np.hypot(x, 1.))
    when = np.repeat(seconds, 3)
    a, b = np.tile([[0, 1], [2, 0], [1, 2]], (len(seconds), 1)).T
    # Some stations cross pi during a bracket and between sources.
    p = (np.array([3.03, 0., -2.92]) + x * np.array([24., 0., -5.])
         + y * np.array([8., 0., 14.]) + when[:, None] * np.array([0.009, 0., -0.01]))
    row = np.arange(len(when))
    z = np.exp(1j * ((p[row, b] - p[row, a])[:, None] * [1., 0.8] + sky_phase))
    if seed is not None:
        rng = np.random.default_rng(seed)
        z += 0.01 * (rng.normal(size=z.shape) + 1j * rng.normal(size=z.shape))
    return Vis(("A", "B", "C"), when, a, b, np.zeros((len(a), 3)), np.array([8.4e9, 8.7e9]),
               z, np.full(z.shape, 1e4), np.ones((len(a), 2)), (ra, dec))


def calibrators():
    return [field(-.015, -.009), field(.018, -.011), field(.002, .016)]


def test_plane_across_turn_and_meridian():
    target = field(0., 0., (12., 82.), sky_phase=0.61)
    cals = calibrators()
    before = target.vis.copy()
    result = transfer(target, cals, **KW)
    assert np.all(result.weight > 0.)
    np.testing.assert_allclose(result.vis, np.exp(0.61j), atol=1e-12)
    np.testing.assert_array_equal(target.vis, before)
    # Ordering of calibrators and their input rows does not select another branch.
    reordered = [c.select(np.arange(len(c.time))[::-1]) for c in cals[::-1]]
    np.testing.assert_allclose(transfer(target, reordered, **KW).vis, result.vis)


def test_noise_and_a_fourth_direction():
    target = field(0., 0., (24., 97.), sky_phase=-0.42)
    offsets = [(-.015, -.009), (.018, -.011), (.002, .016), (-.012, .007)]
    errors = []
    for seed in range(20):
        cals = [field(*xy, seed=seed * 4 + i) for i, xy in enumerate(offsets)]
        result = transfer(target, cals, **KW)
        errors.extend(np.angle(result.vis * np.exp(0.42j)).ravel())
    rms = np.sqrt(np.mean(np.square(errors)))
    print("station plane RMS", rms)
    assert 0.0001 < rms < 0.009


def test_no_spatial_or_temporal_extrapolation():
    target = field(0., 0., (-3., 0., 30., 121.))
    cals = calibrators()
    result = transfer(target, cals, **KW)
    np.testing.assert_array_equal(result.weight[:, 0] > 0, np.repeat([False, True, True, False], 3))
    with pytest.raises(ValueError, match="surround"):
        transfer(target, [field(.01, .01), field(.02, -.01), field(.02, .03)], **KW)
    with pytest.raises(ValueError, match="directions"):
        transfer(target, cals[:2], **KW)
    with pytest.raises(ValueError, match="geometry"):
        transfer(target, [field(x, 0.) for x in [-.01, .01, .02]], **KW)
    with pytest.raises(ValueError, match="frequency"):
        transfer(target, [*cals[:2], replace(cals[2], freq=target.freq[::-1])], **KW)
    with pytest.raises(ValueError, match="gradient"):
        transfer(target, cals, **(KW | dict(max_gradient_rad_per_rad=200.)))
    result = transfer(target, cals, **(KW | dict(max_rate_hz=0.02)))
    np.testing.assert_array_equal(result.weight[:, 0] > 0, target.time == 0.)


def test_disconnected_or_nonclosing_samples_cannot_bridge():
    target = field(0., 0., (30., 120.))
    cals = calibrators()
    bad = cals[0]
    bad.weight[3:6, 0] = 0.
    bad.vis[3:6, 0] = np.nan
    bad.vis[3, 1] *= np.exp(1j)
    result = transfer(target, cals, **KW)
    assert not result.weight[:3].any()
    assert np.all(result.weight[3:] > 0)
    with pytest.raises(ValueError, match="usable"):
        transfer(target.select(target.time == 30.), cals, **KW)


def test_the_target_is_not_a_surrounding_direction():
    target = field(0., 0., (20.,))
    with pytest.raises(ValueError, match="surround"):
        transfer(target, [field(0., 0.), field(-.02, .01), field(-.02, -.01)], **KW)


def test_fitted_gradient_along_the_short_axis_of_a_thin_triangle():
    # Every pair lies almost east-west. A large northward gradient can obey
    # all pairwise phase bounds and still violate the limit on the plane.
    target = field(0., 0., (20.,))
    cals = []
    for x, y in [(-.018, .0004), (.019, .0004), (0., -.0008)]:
        cal = field(x, y)
        steep = np.array([185., 0., -185.]) * y
        cal.vis[:] *= np.exp(1j * (steep[cal.b] - steep[cal.a])[:, None])
        cals.append(cal)
    with pytest.raises(ValueError, match="usable"):
        transfer(target, cals, **KW)

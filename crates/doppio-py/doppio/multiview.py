"""Transfer station phases from a surrounding field of point calibrators."""

from dataclasses import replace

import numpy as np

from .astrometry import TAU, Vis, _phases


def _sky(direction, calibrators, gradient):
    """Project onto the target tangent plane, guarding against spatial extrapolation."""
    if len(calibrators) < 3:
        raise ValueError("need at least three calibrator directions")
    ra0, dec0 = direction
    ra, dec = np.array([cal.direction for cal in calibrators]).T
    if abs(dec0) > np.pi / 2 or np.any(abs(dec) > np.pi / 2):
        raise ValueError("invalid declination")
    # Use trigonometric differences to cross the RA meridian continuously.
    east = np.cos(dec) * np.sin(ra - ra0)
    projected = np.cos(dec) * np.cos(ra - ra0)
    north = np.sin(dec) * np.cos(dec0) - projected * np.sin(dec0)
    forward = np.sin(dec) * np.sin(dec0) + projected * np.cos(dec0)
    if np.any(forward <= 0):
        raise ValueError("calibrators must share the target tangent hemisphere")
    xy = np.column_stack((east / forward, north / forward))
    scale = np.linalg.norm(xy, axis=1).max()
    design = np.column_stack((np.ones(len(xy)), xy / (scale or 1.)))
    if np.linalg.cond(design) > 1e6:
        raise ValueError("calibrator geometry does not determine a plane")
    # A pointing at the target has no bearing. Counting atan2(0, 0) as
    # east could let calibrators to the west alone stand in for a full field.
    away = np.hypot(north, east) > 1e-12
    angles = np.sort(np.arctan2(north[away], east[away]))
    if len(angles) < 3 or np.diff(np.r_[angles, angles[0] + TAU]).max() >= np.pi - 1e-12:
        raise ValueError("calibrators must surround the target")
    distance = np.linalg.norm(xy[:, None] - xy[None, :], axis=-1)
    if np.any(distance * gradient >= np.pi):
        raise ValueError("gradient bound permits a half turn between calibrators")
    return design, np.linalg.pinv(design), distance * gradient, scale * gradient


def _bracket(cal, epochs, ref, min_snr, max_gap, rate):
    """Solve a phase per integration and channel, then bracket each target epoch."""
    times, group = np.unique(cal.time, return_inverse=True)
    shape = (len(times), cal.freq.size, len(cal.stations))
    angles = np.zeros(shape)
    variance = np.full(shape, np.inf)
    base = cal.incidence()
    snr = np.abs(np.where(cal.weight > 0., cal.vis, 0.)) * np.sqrt(cal.weight)
    order = np.argsort(group, kind="stable")
    for t, rows in enumerate(np.split(order, np.cumsum(np.bincount(group))[:-1])):
        for k in range(cal.freq.size):
            edges = rows[snr[rows, k] >= min_snr]
            if len(edges) < len(cal.stations) - 1:
                continue
            try:
                phase, cov = _phases(base[edges], cal.vis[edges, k], snr[edges, k]**-2, ref)
            except (ValueError, np.linalg.LinAlgError):
                # A disconnected graph or inconsistent closure leaves this channel unusable.
                continue
            angles[t, k] = phase
            variance[t, k] = cov.diagonal()

    hi = np.minimum(np.searchsorted(times, epochs), len(times) - 1)
    lo = np.where(epochs == times[hi], hi, np.maximum(0, hi - 1))
    dt = times[hi] - times[lo]
    interval = ((epochs >= times[lo]) & (epochs <= times[hi]) & (dt <= max_gap))[:, None, None]
    step = np.angle(np.exp(1j * (angles[hi] - angles[lo])))
    limit = (TAU * rate * dt)[:, None, None] + 3. * np.sqrt(variance[lo] + variance[hi])
    good = interval & (limit < np.pi) & (np.abs(step) <= limit)
    x = (epochs - times[lo])[:, None, None] / np.where(dt > 0., dt, 1.)[:, None, None]
    left = np.where(good, variance[lo], 0.)
    right = np.where(good, variance[hi], 0.)
    return angles[lo] + step * x, left * (1 - x)**2 + right * x**2, good


def transfer(target: Vis, calibrators, *, reference, max_gap_s, max_rate_hz,
             max_gradient_rad_per_rad, min_snr=7.) -> Vis:
    """Interpolate a phase plane in each channel, removing its intercept at the target.

    All Vis inputs must share station order, frequency grid and UTC origin.
    Use point calibrators at their known phase centers, with any known source
    structure or position already removed. Supply independent upper bounds
    on the residual station rate and spatial gradient relative to reference.

    The output has the target's row order and thermal weights. Rows or channels
    missing a safe solution at either endpoint get zero weight. Uncertainty in
    the fitted screen is shared across visibilities and is not in those weights.
    """
    if not all(0 < bound < np.inf for bound in (min_snr, max_rate_hz, max_gap_s, max_gradient_rad_per_rad)):
        raise ValueError("need positive finite SNR, gap, rate and gradient limits")
    ref = target.stations.index(reference)
    calibrators = tuple(calibrators)
    for cal in calibrators:
        if cal.stations != target.stations or cal.day != target.day:
            raise ValueError("align station order and UTC origin before transfer")
        if not np.array_equal(cal.freq, target.freq):
            raise ValueError("align the frequency grids before transfer")
    design, projection, bound, limit = _sky(target.direction, calibrators, max_gradient_rad_per_rad)
    epochs, index = np.unique(target.time, return_inverse=True)
    predicted = [_bracket(c, epochs, ref, min_snr, max_gap_s, max_rate_hz) for c in calibrators]
    phase, variance, usable = (np.stack(column) for column in zip(*predicted))
    # All calibrators have to agree on a single turn branch in this field.
    relative = np.angle(np.exp(1j * (phase - phase[0])))
    safe = usable.all(axis=0)
    for i in range(len(calibrators)):
        for j in range(i):
            reach = bound[i, j] + 3. * np.sqrt(variance[i] + variance[j])
            safe &= (reach < np.pi) & (np.abs(relative[i] - relative[j]) <= reach)
    if len(calibrators) > 3:
        # Test the unexplained phase against its own uncertainty after fitting.
        residual = np.eye(len(calibrators)) - design @ projection
        error = np.einsum("ij,j...->i...", residual**2, variance)
        miss = np.einsum("ij,j...->i...", residual, relative)
        safe &= np.all(np.abs(miss) <= 5. * np.sqrt(error) + 1e-12, axis=0)
    # Pairwise bounds test the turn branch but can miss a steep slope across
    # a thin field. Test the gradient in both directions, allowing three times
    # its RMS noise from the independent calibrator measurements.
    fit = np.einsum("ij,j...->i...", projection, relative)
    noise = np.einsum("ij,j...->...", projection[1:]**2, variance)
    safe &= np.hypot(fit[1], fit[2]) <= limit + 3. * np.sqrt(noise)
    intercept = phase[0] + fit[0]
    correction = intercept[index, :, target.b] - intercept[index, :, target.a]
    good = safe[index, :, target.b] & safe[index, :, target.a]
    weight = np.where(good, target.weight, 0.)
    if not np.any(weight):
        raise ValueError("no usable target samples after time, geometry and phase checks")
    return replace(target, vis=target.vis * np.exp(-1j * correction), weight=weight)

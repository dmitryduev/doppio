"""Local point-source astrometry with independent Gaussian atmosphere priors."""

from dataclasses import dataclass

import numpy as np

from .astrometry import MAS, TAU, Vis


@dataclass(frozen=True)
class Position:
    """Joint fit in data.stations order, with the full local posterior covariance.

    Parameter order is east and north in mas, zenith delays in ps, then
    vertical ionosphere in TEC units. Flux is in the units of the visibilities.
    """

    offset_mas: np.ndarray
    zenith_ps: np.ndarray
    tec: np.ndarray
    covariance: np.ndarray
    flux: float
    chi2: float
    dof: int
    iterations: int

    @property
    def sigma_mas(self):
        """Marginal errors, including coupling to both sets of station terms."""
        return np.sqrt(self.covariance.diagonal()[:2])


def _maps(elevation, shape, keep):
    el = np.asarray(elevation, dtype=float)
    if el.shape != shape:
        raise ValueError("need one pair of elevations per row")
    el = el[keep]
    if not np.all((el > 0.) & (el <= np.pi / 2)):
        raise ValueError("unflagged elevations must be above the horizon and at most pi/2")
    # Same flat slab and 450 km thin shell as doppio-image::synth.
    return 1. / np.sin(el), 1. / np.sqrt(1. - (6371. / 6821. * np.cos(el))**2)


def _prior(sigma, count):
    value = np.asarray(sigma, dtype=float)
    if value.shape not in ((), (count,)) or not np.all(np.isfinite(value) & (value > 0)):
        raise ValueError("each prior needs a finite, positive width per station or a shared scalar")
    return np.broadcast_to(value, (count,))


def fit_position(data: Vis, *, zenith_sigma_ps, tec_sigma, reference_elevation,
                 reference_frequency_hz=None, initial_mas=(0., 0.)) -> Position:
    """Fit the local position and station terms to complex, phase-referenced visibilities.

    Supply independent, zero-mean prior widths per station or as scalars, and
    reference elevations in radians at both ends of each row. Use None only
    when the full atmospheric phase remains. For transfer from a narrow line
    scaled by observing frequency, give its frequency in Hz. Otherwise each
    channel is assumed to be calibrated at its own frequency.

    Start in the correct lobe. This is a local fit with a single positive
    point-source flux, constant zenith corrections and a tangent-plane sky.
    The covariance assumes accurate independent quadrature weights and priors.
    """
    s = len(data.stations)
    scales = np.r_[1., 1., _prior(zenith_sigma_ps, s), _prior(tec_sigma, s)]
    start = np.asarray(initial_mas, dtype=float)
    if start.shape != (2,) or not np.isfinite(start).all():
        raise ValueError("initial_mas must be a finite (east, north) offset")
    keep = (data.weight > 0).any(axis=1)
    if not keep.any():
        raise ValueError("no weighted visibilities")
    rows = data.select(keep)
    w = np.asarray(rows.weight, dtype=float)
    vis = np.where(w > 0, rows.vis, 0.)
    wet, ion = _maps(data.elevation, data.elevation.shape, keep)
    ref_ion = np.zeros_like(ion)
    if reference_elevation is not None:
        ref_wet, ref_ion = _maps(reference_elevation, data.elevation.shape, keep)
        wet -= ref_wet

    def differences(values):
        # One positive station phase enters the baseline as b - a.
        design = np.zeros((len(w), s))
        i = np.arange(len(w))
        design[i, rows.b] = values[:, 1]
        design[i, rows.a] = -values[:, 0]
        return design

    # Phase is f D + g I, with frequency in GHz. Keep two row matrices
    # instead of forming a rows x channels x parameters Jacobian.
    f = np.asarray(data.freq, dtype=float) / 1e9
    d = np.zeros((len(w), len(scales)))
    i = np.zeros_like(d)
    d[:, :2] = -TAU * 1e9 * MAS * rows.uvw[:, :2]
    d[:, 2:2+s] = -TAU * 1e-3 * differences(wet)
    ion_phase = TAU * (40.3e16 / 299792458.) / 1e9
    g = 1. / f
    i[:, 2+s:] = ion_phase * differences(ion - ref_ion)
    if reference_frequency_hz is not None:
        if reference_elevation is None:
            raise ValueError("line transfer requires reference elevations")
        line = float(reference_frequency_hz) / 1e9
        if not np.isfinite(line) or line <= 0:
            raise ValueError("need a positive finite reference frequency")
        # ion / f - ref_ion * f / line². Separate the elevation and frequency
        # differences so identical observations cancel exactly, even in the score.
        d[:, 2+s:] = i[:, 2+s:] / line**2
        i[:, 2+s:] = ion_phase * differences(ion)
        g = (line - f) * (line + f) / (line**2 * f)
    d *= scales
    i *= scales
    # Center g/f in the derivative f (d + g/f i). The cross term then vanishes
    # in each row. Adding the two positive contributions avoids subtracting
    # large normal matrices when a reference line cancels the ionosphere.
    mass = w @ f**2
    center = (w @ (f * g)) / mass
    spread = (w * (g - center[:, None] * f)**2).sum(axis=1)
    centered = d + center[:, None] * i
    normal = centered.T @ (mass[:, None] * centered) + i.T @ (spread[:, None] * i)
    if np.linalg.matrix_rank(normal[:2, :2]) < 2:
        raise ValueError("baseline geometry does not constrain both position axes")
    prior = np.eye(len(scales))
    prior[:2, :2] = 0.
    total = w.sum()

    def evaluate(x):
        phase = (d @ x)[:, None] * f + (i @ x)[:, None] * g
        z = vis * np.exp(-1j * phase)
        flux = float(np.sum(w * z.real) / total)
        cost = np.sum(w * np.abs(z - flux)**2) + x[2:] @ x[2:]
        return float(cost), flux, z.imag

    x = np.r_[start, np.zeros(2 * s)]
    cost, flux, residual = evaluate(x)
    for iteration in range(1, 61):
        if flux <= 0.:
            raise ValueError("positive source not detected near initial_mas")
        fisher = flux**2 * normal + prior
        weighted = w * residual
        rhs = flux * (d.T @ (weighted @ f) + i.T @ (weighted @ g)) - prior @ x
        step = np.linalg.solve(fisher, rhs)
        if step @ rhs < 1e-10:
            break
        for _ in range(20):
            trial = evaluate(x + step)
            if trial[1] > 0. and trial[0] < cost:
                x += step
                cost, flux, residual = trial
                break
            step *= 0.5
        else:
            raise ValueError("fit stalled, check initial_mas and station priors")
    else:
        raise ValueError("fit did not converge, check initial_mas and station priors")
    if flux * np.sqrt(total) < 5.:
        raise ValueError("point source not detected at five sigma")
    covariance = scales[:, None] * np.linalg.inv(fisher) * scales[None, :]
    params = x * scales
    return Position(params[:2], params[2:2+s], params[2+s:], covariance,
                    flux, cost, 2 * np.count_nonzero(w) - 3, iteration)

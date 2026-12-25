"""Coherent transfer between a tracked line and nearby continuum sources.

All phases here are radians. Times share one UTC origin. A positive station
phase enters as second minus first. A positive east offset contributes
-2 pi f u east to an IDI visibility. Weights are inverse variances of one
real or imaginary component, not visibility amplitudes.
"""

from dataclasses import dataclass, replace
from types import SimpleNamespace
import numpy as np

TAU = 2 * np.pi
MAS = np.deg2rad(1 / 3_600_000)


@dataclass(frozen=True)
class Vis:
    """One pointing, one circular hand, row-major arrays of complex visibilities.

    time in seconds, a and b zero-based antenna indices, uvw in seconds,
    freq in Hz, elevation at a and b in radians, direction (RA, Dec) in
    radians. Use the same station list and time origin for every pointing.
    """

    stations: tuple[str, ...]
    time: np.ndarray
    a: np.ndarray
    b: np.ndarray
    uvw: np.ndarray
    freq: np.ndarray
    vis: np.ndarray
    weight: np.ndarray
    elevation: np.ndarray
    direction: tuple[float, float]
    day: int = 0

    def __post_init__(self):
        n, k = self.time.size, self.freq.size
        if not n or not k or len(set(self.stations)) != len(self.stations):
            raise ValueError("need data, frequencies and distinct stations")
        for arr, shape in [(self.time, (n,)), (self.a, (n,)), (self.b, (n,)), (self.uvw, (n, 3)),
                           (self.freq, (k,)), (self.weight, (n, k)), (self.elevation, (n, 2))]:
            if arr.shape != shape or not np.isfinite(arr).all():
                raise ValueError(f"expected finite values of shape {shape}")
        if any(s.dtype.kind not in "iu" or s.max() >= len(self.stations) or s.min() < 0 for s in (self.a, self.b)):
            raise ValueError("invalid station index")
        if (self.a == self.b).any() or (self.freq <= 0).any() or (self.weight < 0).any():
            raise ValueError("need cross correlations, positive frequencies and nonnegative weights")
        if self.vis.shape != (n, k) or not np.isfinite(self.vis[self.weight > 0]).all():
            raise ValueError("invalid unflagged visibility")
        if len(self.direction) != 2 or not np.isfinite(self.direction).all():
            raise ValueError("need RA and Dec")

    def select(self, rows):
        """Subset by row mask or array of row numbers."""
        return replace(self, **{key: getattr(self, key)[rows] for key in
                                ("time", "a", "b", "uvw", "vis", "weight", "elevation")})

    def design(self):
        """Derivatives of baseline phase per mas in the tangent plane."""
        return -TAU * MAS * self.uvw[:, None, :2] * self.freq[None, :, None]

    def incidence(self):
        """Map station terms to baseline differences in row order."""
        eye = np.eye(len(self.stations))
        return eye[self.b] - eye[self.a]



def read_idi(path, *, carrier, calibrator, hand, linear=False, context=None,
             near_field=None, mounts=None):
    """Read FITS-IDI into a dict of Vis keyed by source.

    Set linear=True for all-linear feeds hidden behind circular labels.
    near_field maps pointing names (or IDI patterns) to context orbit names.
    With no context the input must already have the intended delay model.
    """
    import warnings
    from .doppio import _astrometry

    if carrier == calibrator:
        raise ValueError("the calibrator and the carrier must be distinct")
    if near_field:
        from fnmatch import fnmatchcase
        if not any(fnmatchcase(carrier.casefold(), name.casefold()) for name in near_field):
            raise ValueError("the near_field mapping must identify the carrier")
    if bool(near_field) != (context is not None):
        raise ValueError("supply both a Context and the near_field pointing to orbit mapping")
    d = _astrometry(path, calibrator, carrier, hand, linear, list((mounts or {}).items()),
                    list((near_field or {}).items()), context)
    for warning in d["warnings"]:
        warnings.warn(warning, stacklevel=2)
    out = {}
    for index, name, ra, dec in d["names"]:
        rows = d["source"] == index
        if not rows.any():
            continue
        if name in out:
            raise ValueError(f"duplicate source name {name}")
        out[name] = Vis(tuple(d["stations"]), d["time"][rows], d["a"][rows], d["b"][rows],
                        d["uvw"].reshape(-1, 3)[rows], d["freq"],
                        d["vis"].reshape(len(rows), -1)[rows], d["weight"].reshape(len(rows), -1)[rows],
                        d["elevation"].reshape(-1, 2)[rows], (ra, dec), d["day"])
    return out


def _phases(baseline, coherent, variance, reference):
    """Initialize along strong edges, then solve all closure residuals jointly."""
    n = baseline.shape[1]
    phase = np.zeros(n)
    known = np.arange(n) == reference
    for _ in range(n - 1):
        crossing = np.flatnonzero(np.abs(baseline @ known) == 1)
        if not crossing.size:
            raise ValueError("carrier graph disconnected from reference")
        j = crossing[np.argmin(variance[crossing])]
        k = np.flatnonzero((baseline[j] != 0) & ~known)[0]
        phase[k] = baseline[j, k] * (np.angle(coherent[j]) - baseline[j] @ phase)
        known[k] = True
    use = np.arange(n) != reference
    design = baseline[:, use]
    normal = design.T / variance
    cov = np.zeros((n, n))
    cov[np.ix_(use, use)] = inv = np.linalg.inv(normal @ design)
    error = np.angle(coherent * np.exp(-1j * (baseline @ phase)))
    phase[use] += inv @ (normal @ error)
    residual = np.angle(coherent * np.exp(-1j * (baseline @ phase)))
    if np.any(abs(residual) > 6 * np.sqrt(variance)):
        raise ValueError("inconsistent carrier closure")
    return phase, cov


@dataclass(frozen=True)
class Track:
    """Station phases relative to one station. No delay is measured on a tone."""

    stations: tuple[str, ...]
    day: int
    reference: int
    frequency: float
    time: np.ndarray
    phase: np.ndarray
    rate: np.ndarray
    covariance: np.ndarray
    elevation: np.ndarray
    delay_s: np.ndarray
    ionosphere_rad: np.ndarray
    valid: np.ndarray
    # Station u, v in seconds toward the line source, relative to the reference station.
    uv: np.ndarray | None = None
    # Noise power in the quietest line-free channels over what the weights predict. NaN if unmeasured.
    scatter: float = np.nan

    def _brackets(self, data):
        if data.stations != self.stations or data.day != self.day:
            raise ValueError("align station order and UTC origin before transfer")
        hi = np.searchsorted(self.time, data.time).clip(1, len(self.time) - 1)
        lo = hi - 1
        t = (data.time - self.time[lo]) / (self.time[hi] - self.time[lo])
        good = ((t > 0) & (t < 1) & self.valid[lo]) | (t == 0) | (t == 1)
        return lo, hi, t.clip(0, 1), good

    def elevations(self, data):
        """Reference elevations matched to each baseline endpoint. Use only rows of positive weight."""
        lo, hi, t, _ = self._brackets(data)
        return np.column_stack([(1 - t) * self.elevation[lo, x] + t * self.elevation[hi, x]
                                for x in (data.a, data.b)])

    def transfer(self, data):
        """Interpolate phase locally and remove the reference, leaving unbracketed rows flagged."""
        lo, hi, t, good = self._brackets(data)
        if not np.any(good):
            raise ValueError("no safely bracketed data")
        if not self.valid.all() and np.any(data.freq != self.frequency):
            import warnings
            warnings.warn("Disconnected line phases. Each segment needs an external delay accurate to half a "
                          "turn at the carrier. Multi-frequency data can retain a separate delay alias per segment.",
                          stacklevel=2)

        def diff(x):
            return ((1 - t) * (x[lo, data.b] - x[lo, data.a])
                    + t * (x[hi, data.b] - x[hi, data.a]))[:, None]
        r = data.freq / self.frequency
        p = diff(self.phase) * r - TAU * diff(self.delay_s) * data.freq + diff(self.ionosphere_rad) / r
        return replace(data, vis=data.vis * np.exp(-1j * p), weight=data.weight * good[:, None])


BAD_SCATTER = 1.5  # noise power over the weights' prediction that is reported as a disagreement


def _noise_scatter(data, channels):
    """Noise power over the prediction of the weights, from the quietest quarter of the other channels.

    Second differences over three channels remove continuum and its phase slope.
    """
    other = np.setdiff1d(np.arange(data.freq.size), channels)
    if len(other) < 3:
        return np.nan
    w = data.weight[:, other].astype(float)
    good = w > 0
    vis = np.where(good, data.vis[:, other], 0.)
    use = good[:, :-2] & good[:, 1:-1] & good[:, 2:]
    v = 1 / np.where(good, w, 1.)
    power = abs(vis[:, :-2] - 2 * vis[:, 1:-1] + vis[:, 2:])**2 / (v[:, :-2] + 4 * v[:, 1:-1] + v[:, 2:])
    count = use.sum(axis=0)
    if not (count >= 20).any():
        return np.nan
    ratio = np.where(use, power, 0.).sum(axis=0)[count >= 20] / (2 * count[count >= 20])
    return float(np.quantile(ratio, .25))


def _weight_advice(where, scatter, enlarged=True):
    big = scatter > 1
    return (f"The noise power in the {where} is {scatter:.3g} times what the weights predict, so the weights are too "
            f"{'large' if big else 'small'}. They must be inverse variances per real or imaginary part. "
            f"{'Multiply' if not big else 'Divide'} them by {scatter if big else 1/scatter:.3g}, or normalize them on "
            "line-free noise, and run again." + (" The errors here were enlarged to match the scatter." if big and enlarged else ""))


def _no_track(data, channels, snr, min_snr, scatter, solved, epochs):
    """Say why the carrier could not be followed, with the likely cause first."""
    w = data.weight[:, channels]
    seen = snr[w.sum(axis=1) > 0]
    middle = np.median(seen) if seen.size else 0.
    text = (f"the carrier connects all stations consistently in only {solved} of {epochs} epochs; two are needed. "
            f"Median signal-to-noise: {middle:.2g}, needed: {min_snr:g}. ")
    if scatter < 1 / BAD_SCATTER or scatter > BAD_SCATTER:
        return text + "Likely cause: " + _weight_advice("line-free channels", scatter, enlarged=False)
    if np.isnan(scatter) and w.size and w.max() <= 1.001:
        return text + ("Likely cause: no weight exceeds 1, as with fractional correlator weights (the share of valid "
                       "samples). The weights must be inverse variances per real or imaginary part: normalize them on "
                       "line-free noise first.")
    if middle >= min_snr:
        return text + ("Likely causes: weights that are too large (they must be inverse variances per real or "
                       "imaginary part), a station without data, or station phases that do not close.")
    return text + "Likely causes: the wrong channel, a weak line, or weights that are not inverse variances."


def solve_carrier(data, channels, *, reference, max_gap_s, max_rate_hz,
                  delay_s=0., ionosphere_rad=0., min_snr=7.):
    """Solve the station phase of a known line and the local rate in radians/s.

    channels are zero-based indices in a flattened, band-major spectrum.
    Provide an independent bound on the residual rate after applying the
    model. delay_s and ionosphere_rad are external scalars or arrays broadcast
    over (unique integration times, stations), relative to the line frequency.
    """
    c = np.atleast_1d(channels)
    if (c.ndim != 1 or not c.size or c.dtype.kind not in "iu" or c.min() < 0
            or c.max() >= data.freq.size or np.unique(c).size != c.size):
        raise ValueError("select distinct carrier channels by index")
    if not all(0 < x < np.inf for x in (max_gap_s, max_rate_hz, min_snr)):
        raise ValueError("positive finite gap, rate and SNR bounds required")
    ref = data.stations.index(reference)
    f = data.freq[c]
    f0 = f.mean()
    times, epoch = np.unique(data.time, return_inverse=True)
    epoch = epoch.ravel()
    if len(times) < 2:
        raise ValueError("need at least two carrier epochs for a rate")
    def relative(x):
        y = np.broadcast_to(np.asarray(x, dtype=float), (len(times), len(data.stations)))
        if not np.isfinite(y).all():
            raise ValueError("nonfinite reference model")
        return y - y[:, ref, None]
    delay = relative(delay_s)
    iono = relative(ionosphere_rad)
    def delta(v):
        return (v[epoch, data.b] - v[epoch, data.a])[:, None]
    model = -TAU * delta(delay) * f + delta(iono) * (f0 / f)
    w = data.weight[:, c].astype(float)
    coherent = (np.where(w > 0, data.vis[:, c], 0.) * np.exp(-1j * model) * w).sum(axis=1)
    snr = np.divide(abs(coherent), np.sqrt(w.sum(axis=1)), out=np.zeros(len(epoch)), where=w.sum(axis=1)>0)
    scatter = _noise_scatter(data, c)
    if scatter > BAD_SCATTER:
        import warnings
        snr /= np.sqrt(scatter)
        warnings.warn(_weight_advice("line-free channels of the carrier", scatter), stacklevel=2)
    base = data.incidence()
    angles = np.zeros_like(delay)
    cov = np.zeros((*angles.shape, angles.shape[-1]))
    el = np.zeros_like(delay)
    groups = np.argsort(epoch, kind="stable")
    solved = np.ones(len(times), dtype=bool)
    for i, rows in enumerate(np.split(groups, np.cumsum(np.bincount(epoch))[:-1])):
        rows = rows[snr[rows] >= min_snr]
        try:
            angles[i], cov[i] = _phases(base[rows], coherent[rows], snr[rows] ** -2, ref)
        except ValueError:
            solved[i] = False
            continue
        el[i, data.a[rows]] = data.elevation[rows, 0]
        el[i, data.b[rows]] = data.elevation[rows, 1]

    if not solved.all():
        import warnings
        if solved.sum() < 2:
            raise ValueError(_no_track(data, c, snr, min_snr, scatter, int(solved.sum()), len(times)))
        warnings.warn(f"Excluded {(~solved).sum()} disconnected or inconsistent carrier epochs", stacklevel=2)
        times, angles, cov, el, delay, iono = (v[solved] for v in (times, angles, cov, el, delay, iono))
    use = np.arange(len(data.stations)) != ref
    uv = np.zeros((len(solved), len(data.stations), 2))
    for i, rows in enumerate(np.split(groups, np.cumsum(np.bincount(epoch))[:-1])):
        rows = rows[snr[rows] >= min_snr]
        if solved[i]:
            uv[i, use] = np.linalg.lstsq(base[rows][:, use], data.uvw[rows, :2], rcond=None)[0]
    uv = uv[solved]

    # Two bracketing measurements do not establish the turn count when the
    # allowed motion can reach a half turn. Never extrapolate over such gaps.
    dt = np.diff(times)
    diff = np.angle(np.exp(1j * np.diff(angles, axis=0)))
    sigma = np.sqrt(np.diagonal(cov[1:] + cov[:-1], axis1=1, axis2=2))
    bound = TAU * dt[:, None] * max_rate_hz
    valid = ((dt <= max_gap_s) & np.all((bound + 4 * sigma < np.pi)
             & (abs(diff) <= bound + 4 * sigma), axis=1))
    # Keep rejected intervals out of the phase history. Their endpoints still
    # give phases modulo one turn, conditional on the supplied delay model.
    phase = np.empty_like(angles)
    phase[0] = np.angle(np.exp(1j * angles[0]))
    for i in range(len(dt)):
        phase[i+1] = phase[i] + diff[i] if valid[i] else np.angle(np.exp(1j * angles[i+1]))
    rate = np.where(valid[:, None], diff / dt[:, None], np.nan)
    return Track(data.stations, data.day, ref, f0, times, phase, rate, cov, el, delay, iono, valid, uv, scatter)


PRIOR_MAS = 10.
FALSE_LOBE = 1e-3  # nominal chance of a wrong lobe that the margin allows, over all lobes compared


@dataclass(frozen=True)
class InversePosition:
    """Tangent-plane result of a search over every fringe lobe inside the prior.

    status is "ok" when one lobe wins. It is "ambiguous" when another lobe fits
    nearly as well, and "edge" when the best fit touches or lies outside the
    prior. In both cases offset_mas, covariance_mas2, delay_ns and check_mas are
    None and candidates lists the lobes, those inside the prior first.
    """

    status: str
    message: str
    offset_mas: np.ndarray | None
    covariance_mas2: np.ndarray | None
    delay_ns: np.ndarray | None
    flux: float
    snr: float
    rows: int
    check_mas: np.ndarray | None
    separation_deg: float
    systematics: str
    # Each: offset_mas, covariance_mas2, snr, delta_chi2 below the best, margin that would exclude it, inside_prior.
    candidates: list
    lobes: int
    initial_mas: np.ndarray
    prior_mas: float
    # Residual noise power over what the weights and the carrier noise predict. The errors include any excess.
    scatter: float
    warnings: list


def _prepare(track, data, delay_sigma_ns):
    """Line-referenced continuum samples and the derivatives of their phase."""
    measured = track.transfer(data)
    keep = measured.weight > 0
    rows, channels = np.nonzero(keep)
    n = len(data.stations)
    if len(rows) <= n + 2:
        raise ValueError("too few unflagged data for a position")
    frequency = data.freq[channels]
    slope = -TAU * (frequency - track.frequency) * 1.e-9
    use = np.arange(n) != track.reference
    incidence = data.incidence()[rows]
    geom = -TAU * MAS * data.uvw[rows, :2] * frequency[:, None]
    design = np.column_stack((geom, incidence[:, use] * slope[:, None]))
    if np.linalg.matrix_rank(geom) != 2:
        raise ValueError("sky coordinates not independently observable")
    if delay_sigma_ns < 0 or not np.isfinite(delay_sigma_ns):
        raise ValueError("give a finite nonnegative delay prior in ns")
    if delay_sigma_ns == 0:
        design = geom
        prior = np.zeros((2, 2))
    else:
        if np.ptp(frequency) == 0:
            raise ValueError("a delay fit needs multiple continuum frequencies")
        prior = np.diag([0., 0.] + [delay_sigma_ns ** -2] * (n - 1))
    w = measured.weight[keep].astype(float)
    lo, hi, t, _ = track._brackets(data)
    # The turn count of the carrier phase is open at the start of each connected
    # segment. A position predicts it: this is the first epoch of each segment.
    first = np.maximum.accumulate(np.where(np.r_[True, ~track.valid], np.arange(len(track.time)), 0))
    return SimpleNamespace(track=track, data=data, rows=rows, frequency=frequency, slope=slope, use=use,
                           incidence=incidence, geom=geom, design=design, prior=prior, w=w, z=measured.vis[keep],
                           normal=design.T @ (w[:, None] * design), lo=lo, hi=hi, t=t, first=first)


def _baseline(p, x):
    """Interpolate a station quantity given at the carrier epochs, second minus first, for each sample."""
    a, b = p.data.a, p.data.b
    t = p.t.reshape(-1, *[1] * (x.ndim - 2))
    return ((1 - t) * (x[p.lo, b] - x[p.lo, a]) + t * (x[p.hi, b] - x[p.hi, a]))[p.rows]


def _turns(p, sky):
    """Whole carrier turns lost at the start of each segment if the calibrator appears at sky.

    None while the position keeps a station within half a turn: the phase is then taken as measured.
    """
    if p.track.uv is None:
        return np.zeros_like(p.track.phase)
    predicted = p.track.frequency * MAS * (p.track.uv @ sky)[p.first]
    return np.where(abs(predicted) < .5, 0., np.round(predicted - p.track.phase[p.first] / TAU))


def _climb(p, start):
    """Fit in complex visibility space from one starting point to the nearest maximum."""
    w, design, prior = p.w, p.design, p.prior
    turns = _turns(p, start[:2])
    q = np.array(start)
    for _ in range(4):
        # Whole turns at the carrier matter only through their fraction at the other frequencies.
        z = p.z * np.exp(-1j * TAU * _baseline(p, turns) * (p.frequency / p.track.frequency - 1))
        # The flux of a compact source is real and positive. Profile it out,
        # leaving a weighted complex fit even if every sample is below the noise.
        def evaluate(q):
            wz = w * z * np.exp(-1j * (design @ q))
            flux = max(wz.real.sum() / w.sum(), 0.)
            return flux**2 * w.sum() - q @ prior @ q, flux, wz

        score, flux, wz = evaluate(q)
        for _ in range(60):
            if flux <= 0:
                raise ValueError("no positive coherent flux near the supplied position")
            gradient = flux * (design.T @ wz.imag) - prior @ q
            fisher = flux**2 * p.normal + prior
            step = np.linalg.solve(fisher, gradient)
            if step @ gradient < max(1.e-11, 1.e-15 * score):
                break
            for _ in range(24):
                proposal = q + step
                new, candidate, residual = evaluate(proposal)
                if new >= score:
                    q, score, flux, wz = proposal, new, candidate, residual
                    break
                step *= .5
            else:
                raise ValueError("position fit stalled")
        else:
            raise ValueError("position fit did not converge")
        again = _turns(p, q[:2])
        if np.array_equal(again, turns):
            break
        turns = again
    return SimpleNamespace(q=q, score=score, flux=flux, fisher=fisher, wz=wz)


def _shared_noise(p, sensitivity):
    """Covariance from the carrier phase noise, given derivatives of the results by sample phase.

    One draw per station per epoch, shared across every row and every
    frequency using that solution.
    """
    data, track = p.data, p.track
    sensitivity = sensitivity * p.frequency / track.frequency
    jac = np.zeros((len(track.time), len(sensitivity), len(data.stations)))
    for idx, coefficient in ((p.lo, 1-p.t), (p.hi, p.t)):
        for antenna, sign in ((data.a, -1.), (data.b, 1.)):
            np.add.at(jac, (idx[p.rows], slice(None), antenna[p.rows]),
                      sign * sensitivity.T * coefficient[p.rows, None])
    return np.einsum("tij,tjk,tlk->il", jac, track.covariance, jac)


def _scatter(p, fit):
    """Residual noise power over its prediction, by sample and after averaging each row over frequency.

    The sample ratio tests the weights. The row ratio also sees errors common
    to all channels. The prediction includes the carrier phase noise.
    """
    data, track = p.data, p.track
    residual = fit.wz - p.w * fit.flux
    def variance(k):
        c = track.covariance[k]
        i = np.arange(len(k))
        return c[i, data.a, data.a] + c[i, data.b, data.b] - 2 * c[i, data.a, data.b]
    noise = ((1-p.t)**2 * variance(p.lo) + p.t**2 * variance(p.hi))[p.rows] * (p.frequency / track.frequency)**2
    n, m = len(p.w), len(data.time)
    weight = np.bincount(p.rows, p.w, m)
    good = weight > 0
    total = np.bincount(p.rows, residual.real, m)[good]**2 + np.bincount(p.rows, residual.imag, m)[good]**2
    excess = fit.flux**2 * (p.w * noise).sum()
    free = len(fit.q) + 1
    sample = (abs(residual)**2 / p.w).sum() / max(2*n - free + excess, 1.)
    row = (total / weight[good]).sum() / max(2*good.sum() - free + excess, 1.)
    return sample, row, good.sum()


def _map(p, delay, center, half, step):
    """Score on a grid of apparent positions, with the station delays held."""
    side = int(np.ceil(half / step))
    if side > 1500:
        raise ValueError(f"the prior spans more than {side} grid steps of {step:.3g} mas: "
                         "give a smaller prior_mas or a better starting position")
    axis = np.arange(-side, side + 1) * step
    # Let the turn count follow the position without rounding, so that the phase stays linear in it.
    fraction = p.frequency / p.track.frequency - 1
    geom, z = p.geom, p.w * p.z
    if p.track.uv is not None:
        geom = geom + TAU * p.track.frequency * MAS * _baseline(p, p.track.uv[p.first]) * fraction[:, None]
        z = z * np.exp(1j * _baseline(p, p.track.phase[p.first]) * fraction)
    z = z * np.exp(-1j * (p.design[:, 2:] @ delay + geom @ center))
    total = np.zeros((len(axis), len(axis)))
    for block in range(0, len(z), 20000):
        part = slice(block, block + 20000)
        east, north = (np.exp(-1j * geom[part, k, None] * axis) for k in (0, 1))
        total += ((z[part, None] * east).T @ north).real
    score = np.maximum(total, 0.)**2 / p.w.sum() - delay @ p.prior[2:, 2:] @ delay
    edge = np.pad(total, 1, constant_values=-np.inf)
    peak = total > 0
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if i or j:
                peak &= total >= edge[1+i:1+i+len(axis), 1+j:1+j+len(axis)]
    i, j = np.nonzero(peak)
    order = np.argsort(-score[i, j], kind="stable")
    return center + np.column_stack((axis[i], axis[j]))[order], score[i, j][order]


def _other_delays(p, fit):
    """Starting points at the other maxima along each station delay, up to four times its prior."""
    span = 4 / np.sqrt(p.prior[2, 2]) if len(p.prior) > 2 else 0.
    if span * abs(p.slope).max() < np.pi / 2:
        return []
    slope, channel = np.unique(p.slope, return_inverse=True)
    grid = np.linspace(-span, span, 2 * int(np.ceil(span * abs(slope).max() / .4)) + 1)
    starts = []
    for k, station in enumerate(np.flatnonzero(p.use), start=2):
        sign = p.incidence[:, station]
        on = sign != 0
        folded = np.where(sign > 0, fit.wz, np.conj(fit.wz))[on]
        spectrum = (np.bincount(channel[on], folded.real, len(slope))
                    + 1j * np.bincount(channel[on], folded.imag, len(slope)))
        total = fit.wz[~on].real.sum() + (np.exp(-1j * np.outer(grid - fit.q[k], slope)) @ spectrum).real
        others = fit.q @ p.prior @ fit.q + (grid**2 - fit.q[k]**2) * p.prior[k, k]
        score = np.maximum(total, 0.)**2 / p.w.sum() - others
        ends = np.pad(score, 1, constant_values=-np.inf)
        for i in np.flatnonzero((score >= ends[:-2]) & (score >= ends[2:]) & (total > 0)
                                & (score > .3 * fit.score) & (abs(grid - fit.q[k]) * abs(slope).max() > 1.)):
            start = fit.q.copy()
            start[k] = grid[i]
            starts.append((score[i], start))
    starts.sort(key=lambda item: -item[0])
    return [start for _, start in starts[:10]]


def _search(track, data, center, radius, delay_sigma_ns):
    """Compare every fringe lobe within radius of center. Returns the best fit and a verdict."""
    p = _prepare(track, data, delay_sigma_ns)
    lobe = TAU / np.linalg.norm(p.geom, axis=1).max()
    pad = max(lobe, .5 * radius)
    delay = np.zeros(p.design.shape[1] - 2)
    fits, best, failure = [], None, None

    def distance(q):
        return np.linalg.norm(q[:2] - center)

    def refine(start):
        nonlocal best, failure
        try:
            fit = _climb(p, start)
        except (ValueError, np.linalg.LinAlgError) as error:
            failure = error
            return
        if distance(fit.q) > radius + pad:
            return
        for k in range(len(fits) - 1, -1, -1):
            apart = fit.q[:2] - fits[k].q[:2]
            if (apart @ np.linalg.inv(np.linalg.inv(fits[k].fisher)[:2, :2]) @ apart < 1.
                    or np.linalg.norm(apart) < .02 * lobe):
                if fits[k].score >= fit.score:
                    return
                del fits[k]
        fits.append(fit)
        if best is None or fit.score > best.score:
            best = fit

    # Wrong station delays blur the map, so map again with the delays of the best fit until
    # they settle. They differ little between lobes: a low peak on that map stays low.
    for turn in range(6):
        points, heights = _map(p, delay, center, radius + pad, lobe / 8)
        away = np.linalg.norm(points - center, axis=1)
        lobes = int((away <= radius).sum())
        near = away <= radius + pad
        for point, height in list(zip(points[near], heights[near]))[:5 if turn == 0 and len(delay) else 300]:
            if best is not None and height < best.score - max(100., .4 * best.score):
                break
            if not any(np.linalg.norm(fit.q[:2] - point) < .25 * lobe and height <= fit.score for fit in fits):
                refine(np.r_[point, delay])
        if best is None:
            raise failure or ValueError("no positive coherent flux inside the prior")
        while len(delay):
            before = best
            for start in _other_delays(p, best):
                refine(start)
            if best.score < before.score + 1.e-6:
                break
        if not len(delay) or (turn and abs(p.slope).max() * abs(best.q[2:] - delay).max() < .1):
            break
        delay = best.q[2:]

    fits.sort(key=lambda fit: -fit.score)
    inside = [fit for fit in fits if distance(fit.q) <= radius]
    first = inside[0] if inside else fits[0]
    sample, row, rows = _scatter(p, first)
    scale = max(1., sample if sample > 1 + 5 / np.sqrt(len(p.w)) else 1., row if row > 1 + 5 / np.sqrt(rows) else 1.)
    notes = []
    noise = _noise_scatter(data, [])
    noise = sample if np.isnan(noise) else noise
    if noise > BAD_SCATTER or noise < 1 / BAD_SCATTER:
        notes.append(_weight_advice("continuum data", noise))
    if scale > BAD_SCATTER * max(noise, 1.):
        notes.append(f"The residuals of the continuum fit have {scale:.3g} times the predicted noise power, more than "
                     "the noise between channels. Suspect phase errors, uneven station gains or source structure. "
                     "The errors here were enlarged to match.")
    snr = first.flux * np.sqrt(p.w.sum() / scale)
    if snr < 6:
        raise ValueError(" ".join([f"coherent continuum below 6 sigma ({snr:.2g} in the best lobe)", *notes]))

    def describe(fit):
        cov = np.linalg.inv(fit.fisher)
        phase = (cov[:2] @ p.design.T) * (fit.flux**2 * p.w)
        return cov[:2, :2] * scale + _shared_noise(p, phase)

    # Noise shifts the chi-square difference of two lobes by twice the root of their chi-square
    # separation, so a wrong lobe leads by M with a chance of at most Q(sqrt(M)) < exp(-M/2)/2.
    # Asking for exp(-M/2) = FALSE_LOBE / lobes covers all the lobes tried. Excess scatter and
    # the carrier phase noise widen the difference, and the margin with it.
    lobes = max(lobes, len(inside))
    base = 2 * np.log(max(lobes, 1) / FALSE_LOBE)
    table = []
    for fit in fits:
        margin = 0.
        if fit is not first:
            phase = 2 * (first.flux * first.wz.imag - fit.flux * fit.wz.imag)
            apart = np.angle(np.exp(1j * (np.angle(fit.wz) - np.angle(first.wz))))
            thermal = 4 * (p.w * abs(first.flux - fit.flux * np.exp(-1j * apart))**2).sum()
            margin = base * (scale + _shared_noise(p, phase[None])[0, 0] / thermal)
        delta, within = first.score - fit.score, distance(fit.q) <= radius
        table.append(SimpleNamespace(fit=fit, delta=delta, margin=margin, inside=within,
                                     rival=fit is not first and within and delta < margin,
                                     beyond=fit is not first and not within and delta < 0))
    table.sort(key=lambda row: (row.fit is not first, not row.inside, row.delta))
    rivals = sum(row.rival for row in table)
    cov = describe(first)
    away = distance(first.q)
    axis = (first.q[:2] - center) / max(away, 1e-300)
    status, message = "ok", "one fringe lobe wins inside the prior"
    if any(row.beyond for row in table) or not inside or away + np.sqrt(axis @ cov @ axis) > radius:
        status = "edge"
        message = (f"no position: the best fit lies outside or at the edge of the prior of {radius:g} mas. "
                   "Widen the prior or correct its center.")
    elif rivals:
        status = "ambiguous"
        message = (f"no single position: {rivals + 1} of {lobes} fringe lobes inside the prior of {radius:g} mas "
                   "fit nearly equally well; see candidates. A tighter independent prior, more data or a wider "
                   "frequency span can decide.")
    delays = np.zeros(len(data.stations))
    if len(delay):
        delays[p.use] = first.q[2:]
        if status == "ok" and abs(p.slope * (p.incidence @ delays)).max() >= np.pi:
            raise ValueError("delay outside the local phase range")
    # Up to 20 lobes that compete, or the next few for comparison.
    listed = table[:1] + ([row for row in table if row.rival or row.beyond][:20] or table[1:5])
    for entry in listed:
        entry.cov = describe(entry.fit)
    return SimpleNamespace(status=status, message=message, q=first.q[:2], cov=cov, delay=delays, flux=first.flux,
                           snr=snr, rows=rows, lobes=lobes, scatter=max(sample, row), notes=notes,
                           weight=p.w.sum() / scale, listed=listed)


def _separation(first, second):
    """Great-circle angle in radians, including across the RA seam and at the poles."""
    a, d = first
    b, e = second
    h = np.sin((d - e) / 2)**2 + np.cos(d) * np.cos(e) * np.sin((a - b) / 2)**2
    return 2 * np.arcsin(np.sqrt(np.clip(h, 0., 1.)))


def inverse(track, calibrator, *, delay_sigma_ns, initial_mas=(0., 0.), prior_mas=PRIOR_MAS, check=None,
            carrier_direction=None):
    """Infer the spacecraft offset from an unresolved calibrator.

    Every fringe lobe within prior_mas of initial_mas is fitted and compared.
    Give a radius that surely holds the true offset, not one standard
    deviation. Look at status first: offset_mas is None unless one lobe wins.

    The sky offset on the calibrator is reversed. check_mas is the independent
    check source's apparent position minus the calibrator's. Use the same
    tangent frame only for small separations. A zero delay prior holds
    residual station delays fixed at zero. Specify thermal weights.
    """
    seed = -np.asarray(initial_mas, dtype=float)
    if seed.shape != (2,) or not np.isfinite(seed).all():
        raise ValueError("initial_mas must be a finite east, north pair")
    if not 0 < prior_mas < np.inf:
        raise ValueError("prior_mas must be a positive finite radius")
    if check is not None and (
        _separation(check.direction, calibrator.direction) < 1.e-14
        or (carrier_direction is not None and _separation(check.direction, carrier_direction) < 1.e-14)
    ):
        raise ValueError("the check source needs a direction distinct from the calibrator and carrier")
    found = _search(track, calibrator, seed, prior_mas, delay_sigma_ns)
    ok = found.status == "ok"
    notes = list(found.notes)
    if track.scatter > BAD_SCATTER or track.scatter < 1 / BAD_SCATTER:
        notes.append(_weight_advice("line-free channels of the carrier", track.scatter))
    check_mas = None
    if check is not None:
        other = _search(track, check, seed, prior_mas, delay_sigma_ns)
        notes += [f"Check source: {note}" for note in other.notes]
        if other.status != "ok":
            notes.append(f"Check source ({other.status}): {other.message}")
        elif ok:
            check_mas = other.q - found.q
    sep = np.nan
    if carrier_direction is not None:
        sep = np.rad2deg(_separation(carrier_direction, calibrator.direction))
    candidates = [{"offset_mas": (-row.fit.q[:2]).tolist(), "covariance_mas2": row.cov.tolist(),
                   "snr": float(row.fit.flux * np.sqrt(found.weight)), "delta_chi2": float(row.delta),
                   "margin": float(row.margin), "inside_prior": bool(row.inside)} for row in found.listed]
    return InversePosition(found.status, found.message, -found.q if ok else None, found.cov if ok else None,
                           found.delay if ok else None, float(found.flux), float(found.snr), int(found.rows),
                           check_mas, sep,
                           "Includes thermal and shared reference noise. Excludes differential troposphere, "
                           "ionosphere, interpolation error, orbit, structure and catalog errors. "
                           "Compare an independent check source at a similar separation.",
                           candidates, found.lobes, -seed, float(prior_mas), float(found.scatter), notes)


def _main():
    import argparse
    import json
    import sys
    import warnings

    parser = argparse.ArgumentParser(description="Measure a line source relative to a continuum calibrator in FITS-IDI",
                                     epilog="Exit codes: 0 one position, 1 failure, 2 usage, 5 no single position "
                                            "(status ambiguous or edge in the JSON).")
    parser.add_argument("file")
    parser.add_argument("--carrier", required=True)
    parser.add_argument("--calibrator", required=True)
    parser.add_argument("--check")
    parser.add_argument("--channels", type=int, nargs="+", required=True, help="zero-based, flattened in file order")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--hand", choices=["R", "L"], required=True)
    parser.add_argument("--linear", action="store_true", help="all feeds linear under circular labels")
    parser.add_argument("--max-gap-s", type=float, required=True)
    parser.add_argument("--max-rate-hz", type=float, required=True)
    parser.add_argument("--delay-sigma-ns", type=float, required=True)
    parser.add_argument("--initial-mas", type=float, nargs=2, default=(0., 0.), metavar=("EAST", "NORTH"),
                        help="center of the search: the expected spacecraft offset")
    parser.add_argument("--prior-mas", type=float, default=PRIOR_MAS,
                        help="radius around --initial-mas that surely holds the true offset. "
                             "Every fringe lobe inside it is compared (default: %(default)g)")
    parser.add_argument("--model-applied", action="store_true", required=True,
                        help="confirm input has the intended model. For orbit replacement use read_idi in Python")
    args = parser.parse_args()
    if args.check is not None and args.check in (args.carrier, args.calibrator):
        parser.error("--check must name a source distinct from --carrier and --calibrator")
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            d = read_idi(args.file, carrier=args.carrier, calibrator=args.calibrator,
                         hand=args.hand, linear=args.linear)
            line = d[args.carrier]
            track = solve_carrier(line, args.channels, reference=args.reference, max_gap_s=args.max_gap_s,
                                  max_rate_hz=args.max_rate_hz)
            result = inverse(track, d[args.calibrator], delay_sigma_ns=args.delay_sigma_ns,
                             initial_mas=args.initial_mas, prior_mas=args.prior_mas,
                             check=d[args.check] if args.check else None, carrier_direction=line.direction)
    except (KeyError, OSError, ValueError, np.linalg.LinAlgError) as error:
        sys.exit(f"inverse referencing failed: {error}")
    report = dict(vars(result), stations=line.stations, reference=args.reference, channels=args.channels,
                  line_hz=track.frequency, connected_intervals=int(track.valid.sum()),
                  rejected_intervals=int((~track.valid).sum()))
    report["warnings"] = list(dict.fromkeys([*result.warnings, *(str(w.message) for w in caught)]))
    if result.status != "ok":
        print(f"{result.status.upper()}: {result.message}", file=sys.stderr)
    for text in report["warnings"]:
        print(f"warning: {text}", file=sys.stderr)
    print(json.dumps(report, default=lambda value: value.tolist(), allow_nan=False), flush=True)
    if result.status != "ok":
        sys.exit(5)


if __name__ == "__main__":
    _main()

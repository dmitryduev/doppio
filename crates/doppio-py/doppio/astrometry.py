"""Coherent transfer between a tracked line and nearby continuum sources.

All phases here are radians. Times share one UTC origin. A positive station
phase enters as second minus first. A positive east offset contributes
-2 pi f u east to an IDI visibility. Weights are inverse variances of one
real or imaginary component, not visibility amplitudes.
"""

from dataclasses import dataclass, replace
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
            raise ValueError("fewer than two connected, closure-consistent carrier graphs")
        warnings.warn(f"Excluded {(~solved).sum()} disconnected or inconsistent carrier epochs", stacklevel=2)
        times, angles, cov, el, delay, iono = (v[solved] for v in (times, angles, cov, el, delay, iono))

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
    return Track(data.stations, data.day, ref, f0, times, phase, rate, cov, el, delay, iono, valid)



@dataclass(frozen=True)
class InversePosition:
    """Local tangent-plane result, conditional on a known lobe and delay prior."""

    offset_mas: np.ndarray
    covariance_mas2: np.ndarray
    delay_ns: np.ndarray
    flux: float
    snr: float
    rows: int
    check_mas: np.ndarray | None
    separation_deg: float
    systematics: str


def _local_fit(track, data, seed, delay_sigma_ns):
    """Fit the line-referenced continuum directly in complex visibility space."""
    measured = track.transfer(data)
    keep = measured.weight > 0
    rows, channels = np.nonzero(keep)
    n = len(data.stations)
    if len(rows) <= n + 2:
        raise ValueError("too few unflagged data for a position")
    frequency = data.freq[channels]
    w = measured.weight[keep].astype(float)
    z = measured.vis[keep]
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
    # The flux of a compact source is real and positive. Profile it out,
    # leaving a weighted complex fit even if every sample is below the noise.
    normal = design.T @ (w[:, None] * design)
    def evaluate(q):
        wz = w * z * np.exp(-1j * (design @ q))
        flux = max(wz.real.sum() / w.sum(), 0.)
        return flux**2 * w.sum() - q @ prior @ q, flux, wz.imag

    q = np.zeros(design.shape[1])
    q[:2] = seed
    score, flux, imag = evaluate(q)
    for _ in range(60):
        if flux <= 0:
            raise ValueError("no positive coherent flux near the supplied position")
        gradient = flux * (design.T @ imag) - prior @ q
        fisher = flux**2 * normal + prior
        step = np.linalg.solve(fisher, gradient)
        if step @ gradient < 1.e-11:
            break
        for _ in range(24):
            proposal = q + step
            new, candidate, residual = evaluate(proposal)
            if new >= score:
                q, score, flux, imag = proposal, new, candidate, residual
                break
            step *= .5
        else:
            raise ValueError("position fit stalled")
    else:
        raise ValueError("position fit did not converge")
    snr = flux * np.sqrt(w.sum())
    if snr < 6:
        raise ValueError("coherent continuum below 6 sigma")
    if abs(geom @ (q[:2] - seed)).max() >= np.pi:
        raise ValueError("position left the supplied fringe lobe")
    delay = np.zeros(n)
    if delay_sigma_ns:
        delay[use] = q[2:]
        if abs(slope * (incidence @ delay)).max() >= np.pi:
            raise ValueError("delay outside the local phase range")
    # Thermal covariance plus the shared phase noise of each carrier
    # solution. One draw per station per epoch, shared across every row
    # and every frequency using that solution.
    cov = np.linalg.inv(fisher)
    sensitivity = (cov[:2] @ design.T) * (flux**2 * w * frequency / track.frequency)
    lo, hi, t, _ = track._brackets(data)
    jac = np.zeros((len(track.time), 2, n))
    for idx, coefficient in ((lo, 1-t), (hi, t)):
        for antenna, sign in ((data.a, -1.), (data.b, 1.)):
            np.add.at(jac, (idx[rows], slice(None), antenna[rows]),
                      sign * sensitivity.T * coefficient[rows, None])
    extra = np.einsum("tij,tjk,tlk->il", jac, track.covariance, jac)
    return q[:2], cov[:2, :2] + extra, delay, flux, snr, np.count_nonzero(keep.any(axis=1))


def _separation(first, second):
    """Great-circle angle in radians, including across the RA seam and at the poles."""
    a, d = first
    b, e = second
    h = np.sin((d - e) / 2)**2 + np.cos(d) * np.cos(e) * np.sin((a - b) / 2)**2
    return 2 * np.arcsin(np.sqrt(np.clip(h, 0., 1.)))


def inverse(track, calibrator, *, delay_sigma_ns, initial_mas=(0., 0.), check=None, carrier_direction=None):
    """Infer the spacecraft offset from an unresolved calibrator and a known fringe lobe.

    The sky offset on the calibrator is reversed. check_mas is the independent
    check source's apparent position minus the calibrator's. Use the same
    tangent frame only for small separations. A zero delay prior holds
    residual station delays fixed at zero. This is a local fit, not a fringe
    search. Specify a trusted external starting position and thermal weights.
    """
    seed = -np.asarray(initial_mas, dtype=float)
    if seed.shape != (2,) or not np.isfinite(seed).all():
        raise ValueError("initial_mas must be a finite east, north pair")
    if check is not None and (
        _separation(check.direction, calibrator.direction) < 1.e-14
        or (carrier_direction is not None and _separation(check.direction, carrier_direction) < 1.e-14)
    ):
        raise ValueError("the check source needs a direction distinct from the calibrator and carrier")
    pos, cov, delay, flux, snr, rows = _local_fit(track, calibrator, seed, delay_sigma_ns)
    check_mas = None
    if check is not None:
        check_mas = _local_fit(track, check, seed, delay_sigma_ns)[0] - pos
    sep = np.nan
    if carrier_direction is not None:
        sep = np.rad2deg(_separation(carrier_direction, calibrator.direction))
    return InversePosition(-pos, cov, delay, float(flux), float(snr), int(rows), check_mas, sep,
                           "Includes thermal and shared reference noise. Excludes differential troposphere, "
                           "ionosphere, interpolation error, orbit, structure and catalog errors. "
                           "Compare an independent check source at a similar separation.")

def _main():
    import argparse
    import json
    import sys

    parser = argparse.ArgumentParser(description="Measure a line source relative to a continuum calibrator in FITS-IDI")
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
    parser.add_argument("--initial-mas", type=float, nargs=2, default=(0., 0.))
    parser.add_argument("--model-applied", action="store_true", required=True,
                        help="confirm input has the intended model. For orbit replacement use read_idi in Python")
    args = parser.parse_args()
    if args.check is not None and args.check in (args.carrier, args.calibrator):
        parser.error("--check must name a source distinct from --carrier and --calibrator")
    try:
        d = read_idi(args.file, carrier=args.carrier, calibrator=args.calibrator,
                     hand=args.hand, linear=args.linear)
        line = d[args.carrier]
        track = solve_carrier(line, args.channels, reference=args.reference, max_gap_s=args.max_gap_s,
                              max_rate_hz=args.max_rate_hz)
        result = inverse(track, d[args.calibrator], delay_sigma_ns=args.delay_sigma_ns,
                         initial_mas=args.initial_mas, check=d[args.check] if args.check else None,
                         carrier_direction=line.direction)
    except (KeyError, OSError, ValueError, np.linalg.LinAlgError) as error:
        sys.exit(f"inverse referencing failed: {error}")
    report = dict(vars(result), stations=line.stations, reference=args.reference, channels=args.channels,
                  line_hz=track.frequency, connected_intervals=int(track.valid.sum()),
                  rejected_intervals=int((~track.valid).sum()))
    print(json.dumps(report, default=lambda value: value.tolist(), allow_nan=False))


if __name__ == "__main__":
    _main()

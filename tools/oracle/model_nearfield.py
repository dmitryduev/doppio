"""Arbitrary-precision (mpmath, 40 digits) oracle for doppio-model: near-field delay, station event
mapping, astrometric direction and 1/2/3-way Doppler in the analytic mock solar system of
`doppio_model::mock` (circular orbits, exact 1PN time ephemeris, rotating spherical Earth).

This is the "truth algorithm": the defining equations are solved directly, with no differential
tricks -- two light-time equations sharing one emission event, each station event mapped
GCRS <-> BCRS with
    t = T + P(t) + (V_E(t).r(T)/c^2)(1 + 2U_E(t)/c^2),   X = X_E(t) + r (1 - U_E/c^2 - L_C) - (V_E.r) V_E/(2c^2),
relativistic light-time terms in Moyer's form (each end relative to the body at its own epoch,
eps = (1+gamma)GM/c^2 for the Sun, an end at a body's centre regularised with R_EARTH).
Doppler is the numerical derivative of the transmit-clock reading with respect to the
receive-clock reading (4th-order central difference, h = 1 s, at 40 digits).

Run:  .venv/bin/python -I tools/oracle/model_nearfield.py crates/doppio-model/tests/fixtures/nearfield.json
"""
import json
import math
import sys

from mpmath import mp, mpf, quad, sqrt, sin, cos, log

mp.dps = 40

C = mpf(299792458)
AU = mpf(149597870700)
L_C = mpf("1.48082686741e-8")
L_B = mpf("1.550519768e-8")
R_EARTH = mpf("6378136.6")
GAMMA = mpf(1)
OMEGA = 7.292115e-5
DEG = math.pi / 180.0
EARTH, SUN = 399, 10


def vadd(a, b): return tuple(x + y for x, y in zip(a, b))
def vsub(a, b): return tuple(x - y for x, y in zip(a, b))
def vmul(a, s): return tuple(x * s for x in a)
def dot(a, b): return sum(x * y for x, y in zip(a, b))
def norm(a): return sqrt(dot(a, a))


class World:
    """The mock ephemeris in exact arithmetic. Times are seconds past the reference epoch."""

    def __init__(self, bodies, p0):
        self.bodies = {b["id"]: b for b in bodies}
        self.grav = [b["id"] for b in bodies if b["gm"] > 0]
        self.p0 = mpf(p0)
        self._p = {}

    def state(self, body, t):
        b = self.bodies[body]
        th = mpf(b["phase"]) + mpf(b["rate"]) * t
        sn, cn, si, ci = sin(mpf(b["node"])), cos(mpf(b["node"])), sin(mpf(b["incl"])), cos(mpf(b["incl"]))
        e1, e2 = (cn, sn, mpf(0)), (-ci * sn, ci * cn, si)
        r, n = mpf(b["radius"]), mpf(b["rate"])
        pos = vmul(vadd(vmul(e1, cos(th)), vmul(e2, sin(th))), r)
        vel = vmul(vsub(vmul(e2, cos(th)), vmul(e1, sin(th))), r * n)
        if b["parent"] is not None:
            pp, pv = self.state(b["parent"], t)
            pos, vel = vadd(pos, pp), vadd(vel, pv)
        return pos, vel

    def geocenter(self, t):
        xe, ve = self.state(EARTH, t)
        pot = mpf(0)
        for b in self.grav:
            if b != EARTH:
                pot += mpf(self.bodies[b]["gm"]) / norm(vsub(self.state(b, t)[0], xe))
        return xe, ve, pot

    def p_rate(self, t):
        _, ve, pot = self.geocenter(t)
        return ((dot(ve, ve) / 2 + pot) / C**2 - L_C) / (1 - L_C)

    def p(self, t):
        """Geocentric TDB - TT at TDB t: p0 + integral of the 1PN rate."""
        if t not in self._p:
            # integrate from the nearest cached epoch (short spans converge at the lowest degree)
            near = min(self._p, key=lambda a: abs(a - t), default=None)
            base, a = (self._p[near], near) if near is not None else (self.p0, mpf(0))
            self._p[t] = base + quad(self.p_rate, [a, t], method="gauss-legendre")
        return self._p[t]


def site_state(s, T):
    """GCRS state of a mock site at TT reading T (None = geocentre)."""
    if s is None:
        z = (mpf(0),) * 3
        return z, z
    th = mpf(s["lon"]) + mpf(s["omega"]) * T
    cl, sl, r, om = cos(mpf(s["lat"])), sin(mpf(s["lat"])), mpf(s["radius"]), mpf(s["omega"])
    return vmul((cl * cos(th), cl * sin(th), sl), r), vmul((-cl * sin(th), cl * cos(th), mpf(0)), r * om)


def lift(w, t, r):
    """BCRS position of the GCRS point r at TDB t, and the simultaneity term."""
    xe, ve, pot = w.geocenter(t)
    x = vadd(vadd(xe, vmul(r, 1 - pot / C**2 - L_C)), vmul(ve, -dot(ve, r) / (2 * C**2)))
    return x, dot(ve, r) / C**2 * (1 + 2 * pot / C**2)


def event_from_tt(w, s, T):
    """Station clock reading T -> (t, X)."""
    r, _ = site_state(s, T)
    t = T + w.p(T)
    for _ in range(8):  # contraction 1e-8 per pass
        _, d = lift(w, t, r)
        t = T + w.p(t) + d
    return t, lift(w, t, r)[0]


def event_from_tdb(w, s, t):
    """TDB t -> (T, X) of the station."""
    T = t - w.p(t)
    for _ in range(8):
        r, _ = site_state(s, T)
        T = t - w.p(t) - lift(w, t, r)[1]
    r, _ = site_state(s, T)
    return T, lift(w, t, r)[0]


def rlt(w, x_e, t_e, x_r, t_r):
    out = mpf(0)
    for b in w.grav:
        k = (1 + GAMMA) * mpf(w.bodies[b]["gm"]) / C**3
        eps = k * C if b == SUN else mpf(0)
        re, rr = vsub(x_e, w.state(b, t_e)[0]), vsub(x_r, w.state(b, t_r)[0])
        a, bb, rho = norm(re), norm(rr), norm(vsub(rr, re))
        if a < 1 or bb < 1:
            out += k * log((a + bb + rho + eps) / R_EARTH)
        else:
            out += k * log((a + bb + rho + eps) / (a + bb - rho + eps))
    return out


def secant(f, x0, x1):
    f0, f1 = f(x0), f(x1)
    for _ in range(60):
        if f1 == f0:
            break
        x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0)
        f1 = f(x1)
        if abs(x1 - x0) < mpf(10) ** (-35) * max(1, abs(x1)):
            break
    return x1


def target_pos(w, tgt, t):
    return tuple(mpf(x) for x in tgt["fixed"]) if "fixed" in tgt else w.state(tgt["body"], t)[0]


def emission(w, tgt, t_r, x_r):
    """Light time L of the down-leg target -> (t_r, x_r)."""
    def f(L):
        x0 = target_pos(w, tgt, t_r - L)
        return L - norm(vsub(x_r, x0)) / C - rlt(w, x0, t_r - L, x_r, t_r)
    L0 = norm(vsub(x_r, target_pos(w, tgt, t_r))) / C
    return secant(f, L0, L0 * (1 + mpf(10) ** -6))


def near_field(w, sta1, sta2, tgt, T1):
    t1, x1 = event_from_tt(w, sta1, T1)
    L1 = emission(w, tgt, t1, x1)
    t0 = t1 - L1
    x0 = target_pos(w, tgt, t0)

    def g(tau):
        t2, x2 = event_from_tt(w, sta2, T1 + tau)
        return (t2 - t0) - norm(vsub(x2, x0)) / C - rlt(w, x0, t0, x2, t2)

    x2a = lift(w, t1, site_state(sta2, T1)[0])[0]
    guess = (norm(vsub(x2a, x0)) - norm(vsub(x1, x0))) / C
    tau = secant(g, guess, guess + mpf(10) ** -9)
    t2, _ = event_from_tt(w, sta2, T1 + tau)
    xe1 = w.geocenter(t1)[0]
    return {
        "tau": tau,
        "lt1": L1,
        "tdb_delay": t2 - t1,
        "tdb_minus_tt1": t1 - T1,
        "offset1": vsub(x1, xe1),
        "astrometric": vmul(vsub(x0, x1), 1 / norm(vsub(x0, x1))),
        "k_geocentre": vmul(vsub(x0, xe1), 1 / norm(vsub(x0, xe1))),
    }


def links(w, tx, rx, sc, T_rx):
    """Transmit-clock reading, spacecraft emission TDB and reception TDB for reception at T_rx."""
    tgt = {"body": sc}
    t_rx, x_rx = event_from_tt(w, rx, T_rx)
    L_dn = emission(w, tgt, t_rx, x_rx)
    t_sc = t_rx - L_dn
    x_sc = w.state(sc, t_sc)[0]

    def f(L):
        _, x_tx = event_from_tdb(w, tx, t_sc - L)
        return L - norm(vsub(x_sc, x_tx)) / C - rlt(w, x_tx, t_sc - L, x_sc, t_sc)

    L0 = norm(vsub(x_sc, event_from_tdb(w, tx, t_sc)[1])) / C
    L_up = secant(f, L0, L0 * (1 + mpf(10) ** -6))
    T_tx, _ = event_from_tdb(w, tx, t_sc - L_up)
    return T_tx, t_sc, t_rx


def derivative(f, x, h=mpf(1)):
    return (8 * (f(x + h) - f(x - h)) - (f(x + 2 * h) - f(x - 2 * h))) / (12 * h)


def doppler(w, tx, rx, sc, T_rx):
    T_tx, t_sc, _ = links(w, tx, rx, sc, T_rx)
    # derivatives of (reading - T_rx): keeps all digits
    r3 = derivative(lambda T: links(w, tx, rx, sc, T)[0] - T, T_rx)
    r2 = derivative(lambda T: links(w, rx, rx, sc, T)[0] - T, T_rx)
    dsc = derivative(lambda T: links(w, rx, rx, sc, T)[1] - T, T_rx)
    # proper-time rate of the spacecraft clock against TDB (point masses), for the 1-way ratio
    xs, vs = w.state(sc, t_sc)
    pot = sum(mpf(w.bodies[b]["gm"]) / norm(vsub(xs, w.state(b, t_sc)[0])) for b in w.grav)
    proper = (1 - (pot + dot(vs, vs) / 2) / C**2) / (1 - L_B)
    return {
        "ratio3_m1": r3,
        "ratio2_m1": r2,
        "ratio1_m1": proper * (1 + dsc) - 1,
        "round_trip": T_rx - T_tx,
        "tt_tx": T_tx,
    }


# ------------------------------------------------------------------------------------------------
# scenarios (plain f64 parameters; the Rust tests rebuild the mock from this file)

GM_SUN = 1.32712440041e20


def solar_system(r_earth, psi_mars, psi_venus):
    incl, ephase = 0.4090926, 1.7
    def planet(i, gm, a, phase, rate=None):
        return {"id": i, "gm": gm, "parent": None, "radius": a, "rate": rate or math.sqrt(GM_SUN / a**3),
                "phase": phase, "incl": incl, "node": 0.0}
    def moon(i, gm, parent, radius, gm_parent, phase, inc):
        return {"id": i, "gm": gm, "parent": parent, "radius": radius, "rate": math.sqrt(gm_parent / radius**3),
                "phase": phase, "incl": inc, "node": 0.3}
    au = 149597870700.0
    return [
        planet(10, GM_SUN, 7.0e8, 4.0, rate=1.678e-8),
        planet(2, 3.2485859e14, 0.7233 * au, ephase + psi_venus),
        planet(399, 3.986004356e14, r_earth * au, ephase),
        planet(4, 4.2828375e13, 1.66 * au, ephase + psi_mars),
        planet(5, 1.26712764e17, 5.2 * au, 0.6),
        moon(301, 4.902800e12, 399, 3.844e8, 4.035e14, 2.2, 0.45),
        moon(-41, 0.0, 4, 8.84e6, 4.2828375e13, 0.9, 1.3),       # MEX-like
        moon(-248, 0.0, 2, 3.95e7, 3.2485859e14, 5.1, 1.5),      # VEX-like
        moon(-900, 0.0, 399, 2.66e7, 3.986004356e14, 0.4, 0.96),  # GNSS-like
        moon(-901, 0.0, 399, 3.844e8, 3.986004356e14, 2.9, 0.5),  # lunar distance
    ]


def site(lat, lon, radius=6.371e6):
    return {"radius": radius, "lat": lat * DEG, "lon": lon * DEG, "omega": OMEGA}


SYSTEMS = {
    "mex": solar_system(0.983, 56.7 * DEG, 200.0 * DEG),
    "vex": solar_system(0.998, 130.0 * DEG, 90.4 * DEG),
}
P0 = -1.3e-4
S1, S2, S3 = site(57.0, 20.0), site(40.0, 100.0), site(-31.0, 116.0)


def fnum(x):
    return float(x)


def main(out):
    cases = []
    def add(name, system, sta1, sta2, tgt, tt1):
        w = World(SYSTEMS[system], P0)
        if "fixed_dir" in tgt:  # a static source at `dist_au` from the geocentre at the epoch
            ra, dec, dist = tgt["fixed_dir"]
            k = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
            xe = w.geocenter(mpf(tt1))[0]
            pos = [float(xe[i]) + k[i] * dist * 149597870700.0 for i in range(3)]
            tgt = {"fixed": pos}
        r = near_field(w, sta1, sta2, tgt, mpf(tt1))
        exp = {k: ([fnum(c) for c in v] if isinstance(v, tuple) else fnum(v)) for k, v in r.items()}
        cases.append({"name": name, "system": system, "sta1": sta1, "sta2": sta2, "target": tgt, "tt1": tt1, "expect": exp})
        print(f"{name:34s} tau = {float(r['tau']):+.15e} s   lt1 = {float(r['lt1']):.6f} s", file=sys.stderr)

    for system, sc in (("mex", -41), ("vex", -248)):
        for hour in (1.0, 7.25, 13.5, 19.75):
            add(f"{system} gc-2 {hour}h", system, None, S2, {"body": sc}, hour * 3600.0)
            add(f"{system} 1-2 {hour}h", system, S1, S2, {"body": sc}, hour * 3600.0)
        add(f"{system} 2-gc 5h", system, S2, None, {"body": sc}, 5 * 3600.0)
        add(f"{system} 1-3 9h", system, S1, S3, {"body": sc}, 9 * 3600.0)
    for hour in (2.0, 14.0):
        add(f"lunar gc-2 {hour}h", "mex", None, S2, {"body": -901}, hour * 3600.0)
        add(f"lunar 1-2 {hour}h", "mex", S1, S2, {"body": -901}, hour * 3600.0)
        add(f"gnss gc-2 {hour}h", "mex", None, S2, {"body": -900}, hour * 3600.0)
        add(f"gnss 1-3 {hour}h", "mex", S1, S3, {"body": -900}, hour * 3600.0)
    for dist in (1e9, 1e12):
        for ra, dec in ((0.3, 0.5), (4.0, 1.2)):
            add(f"far {dist:g} AU ({ra},{dec}) gc-2", "mex", None, S2, {"fixed_dir": [ra, dec, dist]}, 3.3 * 3600.0)
            add(f"far {dist:g} AU ({ra},{dec}) 1-3", "vex", S1, S3, {"fixed_dir": [ra, dec, dist]}, 15.0 * 3600.0)

    dop = []
    for system, sc in (("mex", -41), ("vex", -248)):
        w = World(SYSTEMS[system], P0)
        for hour in (2.0, 10.5, 19.0):
            for tx, rx, lab in ((S3, S1, "3->1"), (S2, None, "2->gc")):
                r = doppler(w, tx, rx, sc, mpf(hour * 3600.0))
                dop.append({"name": f"{system} {lab} {hour}h", "system": system, "tx": tx, "rx": rx, "sc": sc,
                            "tt_rx": hour * 3600.0, "expect": {k: fnum(v) for k, v in r.items()}})
                print(f"{system} {lab} {hour}h  ratio3-1 = {float(r['ratio3_m1']):+.17e}", file=sys.stderr)

    doc = {
        "_generator": "tools/oracle/model_nearfield.py (mpmath %d digits)" % mp.dps,
        "epoch_mjd": 56655,
        "p0": P0,
        "systems": SYSTEMS,
        "cases": cases,
        "doppler": dop,
    }
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)


if __name__ == "__main__":
    main(sys.argv[1])

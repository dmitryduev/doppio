"""Sensitivity, truth models, simulated visibilities, regularized maximum-likelihood imaging and the
double-versus-single test for an Earth array with one lunar element. Plain functions.

The imager follows labs/jets/jets.py (image = theta^2, separable direct Fourier transform, l1 + total
squared variation, L-BFGS); jets.forward, jets.regularizers, jets.ncc and jets.device are imported from there.
What is different here: the grid (microarcseconds, scaled with wavelength) and the likelihood of the lunar
baselines, in which the phase of the lunar antenna is unknown in every integration (see rml()).

Self-check: python -I sim.py
"""
import os, sys, time
import numpy as np
import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "jets"))
import geom
sys.dont_write_bytecode = True      # labs/jets is read-only for us: no __pycache__ writes there
import jets

UAS = np.pi / 180 / 3600e6      # rad
KB = 1.380649e-23
ETA_S = 0.7                     # VLBI system efficiency used by the EVN calculator (NRAO OSS, baseline sensitivity page)
SNR_DET = 7.0                   # fringe detection threshold for the lunar antenna (all Earth stations stacked)
TB_CONST = 1.2238e12            # K: T_b = TB_CONST * S[Jy] / (nu[GHz]^2 * FWHM[mas]^2), circular Gaussian
N = 256                         # image side, pixels
PIX0 = 5.0                      # pixel in microarcseconds at 8.4 GHz; scales as 8.4/nu
FREQS = {8.4: 8.419, 15: 15.363, 22: 22.236, 43: 43.124}     # GHz, VLBA band centers
# zenith SEFD, Jy. VLBA: NRAO OSS 2027A table 5.1. EVN: EVN status table II (3.6, 1.3, 0.7 cm), 29 April 2024.
SEFD = {**{k: {8.4: 327, 15: 543, 22: 640, 43: 1181} for k in geom.VLBA},
        "EF": {8.4: 20, 22: 70, 43: 200}, "MC": {8.4: 320, 22: 700}, "NT": {8.4: 840, 22: 800, 43: 900},
        "O6": {8.4: 785, 22: 1200, 43: 1310}, "YS": {8.4: 220, 22: 220, 43: 340}, "UR": {8.4: 350, 22: 850},
        "T6": {8.4: 48, 22: 70, 43: 120}, "KM": {8.4: 480}, "HH": {8.4: 630, 22: 950}, "MH": {8.4: 3200, 22: 2608, 43: 4500}}
# Truth: a blazar core region at 8.4 GHz. (flux Jy, observed brightness temperature K, east uas, north uas);
# the FWHM follows from flux and T_b. The first two (the core and a knot 45 uas away) carry T_b = tb_max and
# tb_max / 2; the outer two are fixed. Everything angular scales as 8.4/nu (self-absorbed conical jet: flat
# spectrum, constant T_b), so in units of the fringe spacing the source is the same at every frequency.
TRUTH = [(0.26, 1.0, 0.0, 0.0), (0.13, 0.5, -39.0, -22.5), (0.40, 2e12, -139.0, -80.0), (0.60, 3e11, -330.0, -130.0)]
CENTER = (-150.0, -60.0)        # uas at 8.4 GHz: center of the image grid


def lunar_sefd(dish_m, tsys, eff):
    return 2 * KB * tsys / (eff * np.pi * dish_m ** 2 / 4) * 1e26


def sigma_jy(sefd1, sefd2, bw_hz, tau, npol=2, eta=ETA_S):
    """Thermal noise (Jy) of each of the real and imaginary parts of one visibility."""
    return np.sqrt(sefd1 * sefd2 / (npol * 2 * bw_hz * tau)) / eta


def tb_min(b_km, v_jy):
    """Smallest brightness temperature (K) of a Gaussian component that can give a visibility amplitude v_jy
    on a baseline of b_km: T = (pi e / 2k) B^2 V, independent of wavelength (same result as Lobanov 2015)."""
    return np.pi * np.e / (2 * KB) * (b_km * 1e3) ** 2 * v_jy * 1e-26


def coherence_time(freq_ghz, sy1=8e-13, cap=300.0):
    """Integration (s) after which the clock alone gives 1 rad of phase noise, 2 pi nu tau sigma_y(tau) = 1,
    for white frequency noise sigma_y = sy1 / sqrt(tau). sy1 = 8e-13 reproduces both Allan deviations
    quoted for the LOVEX passive maser (8e-14 at 100 s, 3.6e-14 at 500 s). Capped at `cap`."""
    return min(cap, (1 / (2 * np.pi * freq_ghz * 1e9 * sy1)) ** 2)


def data_volume_tb_per_hour(bw_hz, nbit=2, npol=2):
    return 2 * bw_hz * nbit * npol * 3600 / 8 / 1e12


def components(freq, tb_max):
    """Truth at band `freq` (key of FREQS): array (n, 4) of flux Jy, east uas, north uas, FWHM uas."""
    sc = FREQS[8.4] / FREQS[freq]
    out = []
    for s, tb, x, y in TRUTH:
        tb = tb * tb_max if tb <= 1 else tb
        out.append((s, x * sc, y * sc, 1e3 * np.sqrt(TB_CONST * s / (FREQS[8.4] ** 2 * tb)) * sc))
    return np.array(out)


def comp_vis(u, v, comps):
    """Visibilities of circular Gaussians, V = sum S exp(-(pi fwhm)^2 q^2 / 4 ln 2) exp(+2 pi i (u x + v y)),
    u, v in wavelengths, comps as from components(). The jets.py convention. comps may be (n, 4) or,
    for a source that changes, (K, n, 4) (one set per visibility)."""
    c = np.broadcast_to(comps, (len(u),) + comps.shape[-2:])
    q2 = (u * u + v * v)[:, None]
    ph = 2 * np.pi * (u[:, None] * c[..., 1] + v[:, None] * c[..., 2]) * UAS
    return (c[..., 0] * np.exp(-(np.pi * c[..., 3] * UAS) ** 2 * q2 / (4 * np.log(2))) * np.exp(1j * ph)).sum(1)


# ---------------------------------------------------------------- geometry of a campaign

_GEO = {}


def month_geometry(source, element, array, freq=None, utc0="2028-03-01T00:00:00", days=27.32, cadence=900.0, horizon=0.0, min_el=10.0):
    """One scan every `cadence` seconds for a sidereal month. Returns baselines in km:
    Earth-Earth (uE, vE, iE, jE, slotE) and lunar (uM, vM, iM, slotM), plus per-slot quantities.
    freq: keep only the stations of the array with a receiver (an SEFD) in that band."""
    key = (source, element, array, freq, utc0, days, cadence, horizon, min_el)
    if key in _GEO:
        return _GEO[key]
    geom.load_kernels()
    et, t = geom.times(utc0, np.arange(0, days * 86400, cadence))
    r_moon, rot = geom.moon(et)
    ra, dec = geom.source_radec(geom.SOURCES[source])
    s = geom.unit(ra, dec)
    names = [n for n in geom.ARRAYS[array] if freq is None or freq in SEFD.get(n, {})]
    ps = np.array([geom.earth_station(geom.station_xyz(geom.ARRAYS[array][k]), t) for k in names])
    upE = np.array([geom.earth_sees(p, r_moon, s, min_el) for p in ps])
    pM, upM = geom.lunar_element(element, et, r_moon, rot, s, horizon)
    g = dict(names=names, t=et - et[0], upM=upM, upE=upE, ra=ra, dec=dec, cadence=cadence, days=days)
    if element in geom.SITES:
        g["elev"] = geom.elevation(geom.surface_site(*geom.SITES[element], r_moon, rot)[1], s)
    uE, vE, iE, jE, sE = [], [], [], [], []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            m = np.flatnonzero(upE[i] & upE[j])
            u, v = geom.uv(ps[j, m] - ps[i, m], ra, dec)
            uE.append(u), vE.append(v), iE.append(np.full(len(m), i)), jE.append(np.full(len(m), j)), sE.append(m)
    uM, vM, iM, sM = [], [], [], []
    for i in range(len(names)):
        m = np.flatnonzero(upE[i] & upM)
        u, v = geom.uv(pM[m] - ps[i, m], ra, dec)
        uM.append(u), vM.append(v), iM.append(np.full(len(m), i)), sM.append(m)
    cat = lambda a: np.concatenate(a) if a else np.zeros(0)
    g.update(uE=cat(uE), vE=cat(vE), iE=cat(iE).astype(int), jE=cat(jE).astype(int), slotE=cat(sE).astype(int),
             uM=cat(uM), vM=cat(vM), iM=cat(iM).astype(int), slotM=cat(sM).astype(int))
    uc, vc = geom.uv(r_moon, ra, dec)
    g["bcenter"] = np.hypot(uc, vc)             # geocenter to Moon center, projected, km
    g["uc"], g["vc"] = uc, vc
    _GEO[key] = g
    return g


def simulate(g, freq, array_sefd, moon_sefd, bw_hz, comps, sys_frac=0.01, seed=0, tau=None, motion=None):
    """Visibilities with noise for the whole month. Returns a dict with Earth ("E") and lunar ("M") parts:
    u, v (wavelengths), vis (complex, noisy), true (noise-free), sig (per component), slot; and `det`,
    a flag per lunar visibility: lunar antenna detected in that scan (stacked SNR over the Earth stations
    >= SNR_DET, computed from the noise-free visibilities).
    sys_frac: non-closing error on Earth-Earth baselines as a fraction of the amplitude, added in quadrature
    (to the noise drawn and to sigma). motion: (component index, uas/day east, uas/day north)."""
    rng = np.random.default_rng(seed)
    tau = tau or coherence_time(FREQS[freq])
    k = FREQS[freq] * 1e9 / (geom.C_KM * 1e3) * 1e3            # km -> wavelengths
    sef = np.array([array_sefd[n][freq] for n in g["names"]])
    out = dict(tau=tau, freq=freq, nslot=len(g["t"]))
    for part in "EM":
        u, v, slot = g["u" + part] * k, g["v" + part] * k, g["slot" + part]
        c = comps
        if motion is not None:
            c = np.repeat(comps[None], len(u), 0)
            c[:, motion[0], 1] += motion[1] * g["t"][slot] / 86400
            c[:, motion[0], 2] += motion[2] * g["t"][slot] / 86400
        true = comp_vis(u, v, c)
        if part == "E":
            sig = np.hypot(sigma_jy(sef[g["iE"]], sef[g["jE"]], bw_hz, tau), sys_frac * np.abs(true))
        else:
            sig = sigma_jy(sef[g["iM"]], moon_sefd, bw_hz, tau)
        vis = true + sig * (rng.standard_normal(len(u)) + 1j * rng.standard_normal(len(u)))
        out[part] = dict(u=u, v=v, slot=slot, true=true, vis=vis, sig=sig)
    m = out["M"]
    snr2 = np.bincount(m["slot"], np.abs(m["true"]) ** 2 / m["sig"] ** 2, minlength=out["nslot"])
    out["slot_snr"] = np.sqrt(snr2)
    m["det"] = out["slot_snr"][m["slot"]] >= SNR_DET
    return out


def window(d, g, days):
    """Slot range [a, b) of a `days`-long campaign, placed on the passage: centered on the detected lunar scan
    with the shortest projected baseline and shifted to stay inside the month. That is where the Moon goes
    through the point opposite the source (or through the source) and, for a source near the lunar orbit
    plane, the projected baseline swings through all position angles within a day or two. (The first version
    took the window with the most detected lunar scans, starting on a day boundary; for 3C 279 from the near
    side that week ended a day before the passage and gave NCC 0.63 where the last week of the month gives
    0.92-0.95.) No detected lunar scan: the first `days` days."""
    n = days * int(round(86400 / g["cadence"]))
    if days >= g["days"] - 0.5 or n >= d["nslot"]:
        return 0, d["nslot"]
    m = d["M"]
    k = np.flatnonzero(m["det"])
    if not len(k):
        return 0, n
    c = m["slot"][k[np.argmin(np.hypot(m["u"][k], m["v"][k]))]]
    a = int(np.clip(c - n // 2, 0, d["nslot"] - n))
    return a, a + n


# ---------------------------------------------------------------- imaging

def grid(freq):
    """Pixel-center offsets (uas): l_j east (decreasing with j), m_i north; and the pixel (uas)."""
    sc = FREQS[8.4] / FREQS[freq]
    pix = PIX0 * sc
    return CENTER[0] * sc + pix * (N // 2 - np.arange(N)), CENTER[1] * sc + pix * (np.arange(N) - N // 2), pix


def dft_matrices(u, v, freq, dev):
    """As jets.dft_matrices, on this grid: phases in float64, cos/sin stored float32."""
    l, m, _ = grid(freq)
    pl, pm = 2 * np.pi * np.outer(u, l * UAS), 2 * np.pi * np.outer(v, m * UAS)
    f = lambda a: torch.tensor(a, dtype=torch.float32, device=dev)
    return f(np.cos(pl)), f(np.sin(pl)), f(np.cos(pm)), f(np.sin(pm))


def truth_image(comps, freq, blur_uas=0.0):
    """Truth on the image grid (Jy/pixel), convolved analytically with a Gaussian of FWHM blur_uas."""
    l, m, pix = grid(freq)
    x, y = np.meshgrid(l, m)
    out = np.zeros((N, N))
    for s, x0, y0, fw in comps:
        f2 = fw ** 2 + blur_uas ** 2
        out += s * pix ** 2 * 4 * np.log(2) / (np.pi * f2) * np.exp(-4 * np.log(2) * ((x - x0) ** 2 + (y - y0) ** 2) / f2)
    return out


def blur(img, fwhm_pix):
    """Gaussian blur of a (N, N) numpy image by FFT (periodic; the source is far from the edges)."""
    f = np.fft.fftfreq(img.shape[0])
    g = np.exp(-(np.pi * fwhm_pix) ** 2 * (f[:, None] ** 2 + f[None] ** 2) / (4 * np.log(2)))
    return np.fft.ifft2(np.fft.fft2(img) * g).real


def rml(mE, vE, wE, mM, vM, wM, slot, nslot, lam, f0, img0, iters=300):
    """Regularized maximum likelihood, as jets.fit, for Earth baselines (complex visibilities) plus lunar
    baselines whose common phase is unknown in every scan: the lunar antenna's phase (clock, position) is
    solved against the model, so for scan t only
        sum_k w_k (|V_k|^2 + |M_k|^2) - 2 |sum_k w_k V_k conj(M_k)|
    is left (the minimum over the phase of sum_k w_k |V_k - e^{i phi} M_k|^2): amplitudes, and phase
    differences between Earth stations at the same time. mM None: Earth only.
    Returns the image (N, N), reduced chi-squared of the Earth and lunar parts, and evaluations."""
    dev = img0.device
    theta = torch.sqrt(img0).clone().requires_grad_(True)
    opt = torch.optim.LBFGS([theta], lr=1.0, max_iter=iters, max_eval=iters * 2, history_size=20,
                            tolerance_grad=1e-12, tolerance_change=1e-14, line_search_fn="strong_wolfe")
    nE, nM = len(wE), (len(wM) if mM is not None else 0)
    aM = torch.sqrt(vM[0] ** 2 + vM[1] ** 2) if nM else None
    nev = [0]

    def terms():
        img = theta * theta
        re, im = jets.forward(img, mE)
        cE = (wE * ((re - vE[0]) ** 2 + (im - vE[1]) ** 2)).sum()
        cM = torch.zeros((), device=dev)
        if nM:
            re, im = jets.forward(img, mM)
            cr = torch.zeros(nslot, device=dev).index_add(0, slot, wM * (vM[0] * re + vM[1] * im))
            ci = torch.zeros(nslot, device=dev).index_add(0, slot, wM * (vM[1] * re - vM[0] * im))
            # written as sum w (|V| - |M|)^2 + 2 sum_t (sum_k w |V||M| - |sum_k w V conj(M)|): the same number, but
            # without the cancellation of two sums of ~1e8 in float32 (MPS has no float64)
            mo = torch.sqrt(re ** 2 + im ** 2 + 1e-20)
            pt = torch.zeros(nslot, device=dev).index_add(0, slot, wM * aM * mo)
            cM = (wM * (aM - mo) ** 2).sum() + 2 * (pt - torch.sqrt(cr ** 2 + ci ** 2 + 1e-12)).sum()
        l1, tsv = jets.regularizers(img, f0)
        return img, cE / (2 * nE), cM / max(2 * nM, 1), (cE + cM) / (2 * (nE + nM)) + lam[0] * l1 + lam[1] * tsv

    def closure():
        opt.zero_grad()
        loss = terms()[3]
        loss.backward()
        nev[0] += 1
        return loss

    opt.step(closure)
    with torch.no_grad():
        img, cE, cM, _ = terms()
    return img.detach(), cE.item(), cM.item(), nev[0]


def sync(dev):
    if dev.type == "mps":
        torch.mps.synchronize()


LAM = (1e-3, 0.3)       # l1, total squared variation (in units of the total flux); chosen in selfcheck()


def image(d, sel, freq, dev, with_moon, img0=None, lam=LAM, iters=300):
    """Image the scans in slot range sel = (a, b). Returns numpy image (Jy/pixel), chi2 (Earth, lunar),
    number of lunar visibilities used, GPU seconds."""
    f = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=dev)
    e = d["E"]
    kE = (e["slot"] >= sel[0]) & (e["slot"] < sel[1])
    mE = dft_matrices(e["u"][kE], e["v"][kE], freq, dev)
    vE, wE = (f(e["vis"][kE].real), f(e["vis"][kE].imag)), f(1 / e["sig"][kE] ** 2)
    f0 = float(np.median(np.abs(e["vis"][kE])[np.argsort(np.hypot(e["u"][kE], e["v"][kE]))[:max(3, kE.sum() // 30)]]))
    mM = vM = wM = slot = None
    nM = 0
    if with_moon:
        m = d["M"]
        kM = (m["slot"] >= sel[0]) & (m["slot"] < sel[1]) & m["det"]
        nM = int(kM.sum())
        if nM:
            mM = dft_matrices(m["u"][kM], m["v"][kM], freq, dev)
            vM, wM = (f(m["vis"][kM].real), f(m["vis"][kM].imag)), f(1 / m["sig"][kM] ** 2)
            slot = torch.tensor(m["slot"][kM], dtype=torch.long, device=dev)
    if img0 is None:    # a round blob of 60 pixels FWHM at the grid center
        c = np.arange(N) - N // 2
        b = np.exp(-4 * np.log(2) * (c[:, None] ** 2 + c[None] ** 2) / 60.0 ** 2)
        img0 = b * f0 / b.sum()
    sync(dev)
    t0 = time.perf_counter()
    img, cE, cM, nev = rml(mE, vE, wE, mM, vM, wM, slot, d["nslot"], lam, f0, f(np.maximum(img0, 1e-9 * f0)), iters)
    sync(dev)
    return img.cpu().numpy().astype(np.float64), cE, cM, nM, time.perf_counter() - t0


def fidelity(img, comps, freq, blur_uas):
    """Normalized cross-correlation of reconstruction and truth, both convolved to FWHM blur_uas, maximized
    over a shift of the image (the Earth array fixes the absolute position only to a fraction of ITS beam)."""
    _, _, pix = grid(freq)
    a, t = blur(img, blur_uas / pix), truth_image(comps, freq, blur_uas)
    a, t = a - a.mean(), t - t.mean()
    cc = np.fft.ifft2(np.fft.fft2(a) * np.conj(np.fft.fft2(t))).real
    return float(cc.max() / np.sqrt((a * a).sum() * (t * t).sum()))


RESTARTS = (3.0, 6.0, 12.0, 6.0, 3.0)   # pixels of blur before each restart of the Earth + Moon fit
CHI2_OK = 1.1                           # lunar reduced chi-squared at which the fit counts as converged


def image_pair(d, sel, freq, dev, imE=None):
    """Earth-only image, then Earth plus Moon started from it, then restarted from the best image so far
    blurred by RESTARTS pixels: once always, and again while the lunar chi-squared is above CHI2_OK (the
    lunar term is not convex). The image with the lowest lunar chi-squared is kept; the truth is not used.
    (A fixed single restart left a tenth of the sweep designs at chi-squared 1.2-15, among them every
    source 17-20 deg off the lunar orbit plane and one noise seed in four of the default design.)
    Returns imE, (chi2E,), imM, (chi2E, chi2M), lunar visibilities used, GPU seconds."""
    sec = 0.0
    if imE is None:
        imE, cE, _, _, sec = image(d, sel, freq, dev, False)
        imE = (imE, cE)
    imM, c1, c2, nM, s1 = image(d, sel, freq, dev, True, img0=imE[0])
    for i, b in enumerate(RESTARTS if nM else ()):
        if i and c2 <= CHI2_OK:
            break
        im, a1, a2, _, s2 = image(d, sel, freq, dev, True, img0=blur(imM, b))
        s1 += s2
        if a2 < c2 or not i and a2 <= CHI2_OK:      # the first restart is kept as before if it converged
            imM, c1, c2 = im, a1, a2
    return imE, imM, (c1, c2), nM, sec + s1


# ---------------------------------------------------------------- double versus single

def double_test(d, sel, freq, dev, flux, tb, seps, pas, with_moon, steps=300):
    """Expected (noise-free) chi-squared by which the best single elliptical Gaussian fails to fit an equal
    double (two circular Gaussians of flux/2 each and brightness temperature tb, separation seps[i] uas at
    position angle pas[j] deg), on the (u, v) points and noise of the scans in sel. Lunar baselines enter
    as in rml() (phase of the lunar antenna free in every scan), and only in scans where the double itself
    is detected (stacked SNR >= SNR_DET). Returns delta chi-squared (nsep, npa) and GPU seconds.
    The single Gaussian (flux, center, major, minor, angle) starts from the moments of the double and is
    refined with Adam: a local optimum, so delta chi-squared can be overestimated."""
    f = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=dev)
    fw = 1e3 * np.sqrt(TB_CONST * (flux / 2) / (FREQS[freq] ** 2 * tb))            # uas
    S, P = np.meshgrid(seps, np.deg2rad(pas), indexing="ij")
    S, P = S.ravel(), P.ravel()
    dx, dy = S * np.sin(P) / 2, S * np.cos(P) / 2                                   # east, north, uas
    parts = []
    for part in ("E", "M") if with_moon else ("E",):
        p = d[part]
        k = (p["slot"] >= sel[0]) & (p["slot"] < sel[1])
        if not k.any():
            continue
        u, v = p["u"][k] * UAS, p["v"][k] * UAS                                     # cycles per uas
        env = flux * np.exp(-(np.pi * fw) ** 2 * (u * u + v * v) / (4 * np.log(2)))
        amp = env[None] * np.cos(2 * np.pi * (np.outer(dx, u) + np.outer(dy, v)))   # the double is real
        if part == "E":     # same error model as simulate()
            sig = np.hypot(np.sqrt(np.maximum(p["sig"][k] ** 2 - (D_SYS * np.abs(p["true"][k])) ** 2, 0))[None], D_SYS * np.abs(amp))
            w = 1 / sig ** 2
            slot = None
        else:
            w0 = 1 / p["sig"][k] ** 2
            sl = p["slot"][k] - sel[0]
            ns = sel[1] - sel[0]
            snr2 = np.stack([np.bincount(sl, a * a * w0, minlength=ns) for a in amp])
            w = w0[None] * (snr2[:, sl] >= SNR_DET ** 2)
            slot = torch.tensor(sl, dtype=torch.long, device=dev)
        parts.append((f(u), f(v), f(amp), f(w), slot, sel[1] - sel[0]))
    B = len(S)
    par = torch.zeros(B, 6, device=dev, requires_grad=True)
    Sd, P0 = f(S), f(P)
    maj0, min0 = f(np.sqrt(fw ** 2 + 2 * np.log(2) * S ** 2)), fw
    opt = torch.optim.Adam([par], lr=0.02)

    def chi2():
        fl = flux * torch.exp(par[:, 0:1])
        x0, y0 = par[:, 1:2] * Sd[:, None], par[:, 2:3] * Sd[:, None]
        a, b, pa = maj0[:, None] * torch.exp(par[:, 3:4]), min0 * torch.exp(par[:, 4:5]), P0[:, None] + par[:, 5:6]
        tot = torch.zeros(B, device=dev)
        for u, v, amp, w, slot, ns in parts:
            up, vp = u[None] * torch.sin(pa) + v[None] * torch.cos(pa), u[None] * torch.cos(pa) - v[None] * torch.sin(pa)
            mod = fl * torch.exp(-(np.pi ** 2 / (4 * np.log(2))) * ((a * up) ** 2 + (b * vp) ** 2))
            ph = 2 * np.pi * (u[None] * x0 + v[None] * y0)
            re, im = mod * torch.cos(ph), mod * torch.sin(ph)
            if slot is None:
                tot = tot + (w * ((re - amp) ** 2 + im ** 2)).sum(1)
            else:
                cr = torch.zeros(B, ns, device=dev).index_add(1, slot, w * amp * re)
                ci = torch.zeros(B, ns, device=dev).index_add(1, slot, w * amp * im)
                pt = torch.zeros(B, ns, device=dev).index_add(1, slot, w * amp.abs() * mod)       # see rml()
                tot = tot + (w * (amp.abs() - mod) ** 2).sum(1) + 2 * (pt - torch.sqrt(cr ** 2 + ci ** 2 + 1e-12)).sum(1)
        return tot

    sync(dev)
    t0 = time.perf_counter()
    best = None
    for _ in range(steps):
        opt.zero_grad()
        c = chi2()
        c.sum().backward()
        opt.step()
        best = c.detach() if best is None else torch.minimum(best, c.detach())
    sync(dev)
    return best.cpu().numpy().reshape(len(seps), len(pas)), time.perf_counter() - t0


D_SYS = 0.01            # the sys_frac assumed by double_test (must match what simulate() was given)
DCHI2 = 25.0


def dmin(dchi, seps):
    """Per position angle: the smallest separation from which on (in the grid) the double is told from a
    single component (delta chi-squared >= DCHI2). inf if not even the largest is."""
    ok = dchi >= DCHI2
    out = np.full(dchi.shape[1], np.inf)
    for j in range(dchi.shape[1]):
        bad = np.flatnonzero(~ok[:, j])
        i = 0 if len(bad) == 0 else bad[-1] + 1
        if i < len(seps):
            out[j] = seps[i]
    return out


# ---------------------------------------------------------------- self-check

def selfcheck():
    # 1. sensitivity formula against two published tables
    lov = [sigma_jy(50000, 50, bw * 1e6, 300, npol=1, eta=1 / 1.7566) * 1e3 for bw in (512, 256, 128, 64)]
    assert np.allclose(lov, [5.0, 7.1, 10.1, 14.1], atol=0.1), lov            # Hong et al. table 3 (prints 10.1 for 10.02)
    assert abs(sigma_jy(327, 327, 128e6, 60, npol=1, eta=0.8) * 1e3 - 3.3) < 0.05   # NRAO OSS table 5.1, 4 cm
    assert abs(lunar_sefd(4.2, 89.3, 0.35) - 50000) < 1500                     # Hong et al. eq. 2 with table 2
    assert abs(tb_min(1.0, 1e-3) - 3.09) < 0.01                                # Lobanov (2015): 3.09 (B/km)^2 (V/mJy) K
    print(f"sensitivity ok: LOVEX table 3 -> {np.round(lov, 2)} mJy; LOVEX SEFD {lunar_sefd(4.2, 89.3, 0.35):.0f} Jy; "
          f"coherence (LOVEX maser) {[round(coherence_time(FREQS[k], cap=1e9)) for k in FREQS]} s at {list(FREQS)} GHz")
    # 2. the forward model on the grid against the analytic visibilities of a component
    dev = jets.device()
    comps = components(8.4, 2e13)
    rng = np.random.default_rng(1)
    u, v = rng.uniform(-1.1e10, 1.1e10, 500), rng.uniform(-1.1e10, 1.1e10, 500)
    re, im = jets.forward(torch.tensor(truth_image(comps, 8.4), dtype=torch.float32, device=dev), dft_matrices(u, v, 8.4, dev))
    err = np.abs(re.cpu().numpy() + 1j * im.cpu().numpy() - comp_vis(u, v, comps)).max()
    assert err < 2e-3, err
    print(f"forward model ok on {dev}: grid vs analytic visibilities, max |dV| = {err:.1e} Jy of {comps[:, 0].sum():.2f} Jy; "
          f"component FWHM {np.round(comps[:, 3], 1)} uas")
    # 3. the imager, Earth only, on a source the Earth array does resolve: the same truth 20 times larger
    g = month_geometry("3C 279", "nearside", "VLBA")
    big = comps * np.array([1, 20, 20, 20])
    global PIX0, CENTER
    keep = PIX0, CENTER
    PIX0, CENTER = PIX0 * 20, (CENTER[0] * 20, CENTER[1] * 20)
    d = simulate(g, 8.4, SEFD, lunar_sefd(12, 40, 0.6), 512e6, big)
    a = window(d, g, 1)
    img, cE, _, _, sec = image(d, a, 8.4, dev, False)
    nE = int(((d["E"]["slot"] >= a[0]) & (d["E"]["slot"] < a[1])).sum())
    k = FREQS[8.4] * 1e9 / (geom.C_KM * 1e3) * 1e3
    beam = 1 / (np.hypot(g["uE"], g["vE"]).max() * k) / UAS
    print(f"imager check, Earth only (VLBA, one pass, {nE} visibilities, truth x20 = 0.3-7 mas): chi2 {cE:.2f}, flux {img.sum():.3f} of "
          f"{big[:, 0].sum():.2f} Jy, NCC at the nominal beam ({beam:.0f} uas) {fidelity(img, big, 8.4, beam):.4f}, at half of it "
          f"{fidelity(img, big, 8.4, beam / 2):.4f}; {sec:.1f} GPU s")
    assert 0.7 < cE < 1.3 and fidelity(img, big, 8.4, beam) > 0.98
    PIX0, CENTER = keep


if __name__ == "__main__":
    selfcheck()

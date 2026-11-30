"""Differentiable direct-Fourier imaging of MOJAVE 15 GHz visibilities. Plain functions.

Conventions (checked against the CLEAN-component table of one epoch, see conventions.py):
  * sky offsets l (east) and m (north) in radians from the phase centre; images are stored
    FITS-like, img[i, j] with m increasing with i and l DEcreasing with j, so that
    imshow(origin="lower") shows north up and east LEFT;
  * u, v as stored in the UVFITS (seconds) times the frequency of each IF, no conjugation;
  * V(u, v) = sum_ij I_ij exp(+2 pi i (u l_j + v m_i)), I_ij in Jy per pixel (see PULSE below
    for the pixel response).
"""
import glob, os, re
import numpy as np
import torch
from astropy.io import fits

MAS = np.pi / 180 / 3600e3  # rad
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "2200+420")
OUT = os.path.join(HERE, "out")
CREDIT = ("This research has made use of data from the MOJAVE database that is maintained by "
          "the MOJAVE team (Lister et al. 2018, ApJS, 234, 12).")

# Image grid, fixed for all epochs; one pixel centre sits exactly on the phase centre (0, 0),
# where MOJAVE's self-calibration puts the core. 0.1 mas is also the cell of the MOJAVE maps.
# (0.2 mas was tried first and is too coarse: bright compact components between pixel centres
# cannot be represented, chi-squared rose to 2-30 in a fifth of the epochs.)
PIX = 0.1            # mas
NX, NY = 100, 192    # east-west, north-south: 10.0 x 19.2 mas
L0, M0 = 5.9, -16.0  # mas: centre of the easternmost column, centre of the southernmost row
PULSE = False        # top-hat pixel response sinc(u d) sinc(v d); False = delta-function pixels
FINE = 0.1           # mas, pixel of the MOJAVE maps and of our restored maps


def grid():
    """Pixel-centre offsets in mas: l_j (east positive, decreasing with j), m_i (increasing)."""
    return L0 - PIX * np.arange(NX), M0 + PIX * np.arange(NY)


def device():
    # CUDA first, for a cluster. Only MPS and CPU have been run (see labs/README.md).
    if torch.cuda.is_available():
        return torch.device("cuda")
    return torch.device("mps" if torch.backends.mps.is_available() else "cpu")


def epochs():
    return sorted(re.search(r"\.u\.(\d{4}_\d\d_\d\d)\.uvf$", f).group(1) for f in glob.glob(os.path.join(DATA, "*.uvf")))


def read_uvfits(path):
    """Stokes I visibilities of a single-source UVFITS file.

    Returns dict of 1-D arrays over (group, IF, channel): u, v [wavelengths], vis (complex),
    w (weight, >0 only), t (days), bl (baseline code), ifn; and freq (Hz, mean).
    I = (RR + LL)/2 with w = 4/(1/w_RR + 1/w_LL); if only one hand is valid it is used alone
    (pseudo-I; circular polarisation of the source is neglected).
    """
    with fits.open(path, memmap=False) as h:
        hd, g = h[0].header, h[0].data
        par = {}
        for i, p in enumerate(g.parnames):
            key = p.upper()[:2] if p.upper()[:2] in ("UU", "VV") else p.upper().strip()
            par[key] = par.get(key, 0) + g.par(i).astype(np.float64)  # the two DATE params add
        ax = {hd[f"CTYPE{k}"].strip(): k for k in range(2, hd["NAXIS"] + 1)}
        d = np.asarray(g.data, dtype=np.float64)  # (group, DEC, RA, [IF], FREQ, STOKES, COMPLEX)
        nd = d.ndim
        pos = lambda name: nd - (ax[name] - 1)  # FITS axis k -> numpy axis (after the group axis)
        if "IF" not in ax:
            d = d[:, None]
            order = [0, 1] + [pos(n) + 1 for n in ("FREQ", "STOKES", "COMPLEX")]
            nd += 1
        else:
            order = [0] + [pos(n) for n in ("IF", "FREQ", "STOKES", "COMPLEX")]
        rest = [a for a in range(nd) if a not in order]
        d = d.transpose(order + rest).reshape([d.shape[a] for a in order])  # RA, DEC have length 1
        nif, nch, nst = d.shape[1:4]
        k = ax["STOKES"]
        stokes = hd[f"CRVAL{k}"] + (np.arange(nst) + 1 - hd[f"CRPIX{k}"]) * hd[f"CDELT{k}"]
        k = ax["FREQ"]
        chan = hd[f"CRVAL{k}"] + (np.arange(nch) + 1 - hd[f"CRPIX{k}"]) * hd[f"CDELT{k}"]
        iff = np.zeros(nif)
        if "AIPS FQ" in h:
            iff = np.atleast_1d(np.asarray(h["AIPS FQ"].data["IF FREQ"], dtype=np.float64)[0])[:nif]
        freq = iff[:, None] + chan[None, :]  # (IF, chan)
    vis = d[..., 0] + 1j * d[..., 1]
    wt = d[..., 2]
    wt = np.where(np.isfinite(wt) & np.isfinite(vis) & (wt > 0), wt, 0.0)
    st = [int(round(s)) for s in stokes]
    if 1 in st:  # already Stokes I
        vI, wI = vis[..., st.index(1)], wt[..., st.index(1)]
    else:
        hands = [st.index(s) for s in (-1, -2) if s in st]
        if len(hands) == 2:
            a, b = hands
            wa, wb = wt[..., a], wt[..., b]
            both = (wa > 0) & (wb > 0)
            with np.errstate(divide="ignore", invalid="ignore"):
                wI = np.where(both, 4.0 / (1.0 / wa + 1.0 / wb), wa + wb)  # one hand: its own weight
                vI = np.where(both, 0.5 * (vis[..., a] + vis[..., b]), np.where(wa > 0, vis[..., a], vis[..., b]))
        else:  # a single parallel hand (the 1995 files): pseudo-I
            vI, wI = vis[..., hands[0]], wt[..., hands[0]]
    ng = vI.shape[0]
    u = par["UU"][:, None, None] * freq[None]
    v = par["VV"][:, None, None] * freq[None]
    t = np.broadcast_to(par["DATE"][:, None, None], u.shape)
    bl = np.broadcast_to(par["BASELINE"][:, None, None], u.shape)
    ifn = np.broadcast_to((np.arange(nif)[:, None] * nch + np.arange(nch)[None])[None], u.shape)
    ok = wI > 0
    return dict(u=u[ok], v=v[ok], vis=vI[ok], w=wI[ok], t=t[ok], bl=bl[ok], ifn=ifn[ok],
                freq=float(freq.mean()), ngroups=ng)


def weight_scale(d, max_gap_s=65.0):
    """Factor s2 by which sigma^2 = 1/w must be multiplied, from differences of visibilities
    adjacent in time on the same baseline and IF (the source does not change in 10-30 s, so
    |dV|^2 has mean 2 (sigma1^2 + sigma2^2); the median of an exponential is ln 2 times its mean).
    Model independent. Returns (s2, number of pairs)."""
    key = d["bl"] * 1000 + d["ifn"]
    o = np.lexsort((d["t"], key))
    k, t, vis, w = key[o], d["t"][o], d["vis"][o], d["w"][o]
    pair = (k[1:] == k[:-1]) & ((t[1:] - t[:-1]) * 86400 < max_gap_s)
    r = np.abs(vis[1:] - vis[:-1]) ** 2 / (2 * (1 / w[1:] + 1 / w[:-1]))
    r = r[pair]
    return (float(np.median(r) / np.log(2)) if len(r) > 50 else 1.0), int(len(r))


def scans(d, gap_s=120.0):
    """Scan index per visibility (a new scan after a gap in time)."""
    ts = np.unique(d["t"])
    sid = np.concatenate([[0], np.cumsum(np.diff(ts) * 86400 > gap_s)])
    return sid[np.searchsorted(ts, d["t"])]


def read_clean(path):
    """MOJAVE CLEAN map: image (Jy/beam, FITS row order), offsets of pixel centres in mas
    (east, north), beam (bmaj, bmin in mas, bpa in deg, north through east), header noise,
    and the CLEAN components (flux Jy, east mas, north mas)."""
    with fits.open(path, memmap=False) as h:
        hd = h[0].header
        img = np.asarray(h[0].data, dtype=np.float64).reshape(hd["NAXIS2"], hd["NAXIS1"])
        x = (np.arange(hd["NAXIS1"]) + 1 - hd["CRPIX1"]) * hd["CDELT1"] * 3600e3  # east +, decreasing
        y = (np.arange(hd["NAXIS2"]) + 1 - hd["CRPIX2"]) * hd["CDELT2"] * 3600e3
        cc = None
        if "AIPS CC" in h:
            c = h["AIPS CC"].data
            # DELTAX, DELTAY: offsets in degrees along RA (east positive) and Dec
            cc = np.stack([c["FLUX"], np.asarray(c["DELTAX"]) * 3600e3, np.asarray(c["DELTAY"]) * 3600e3]).astype(np.float64)
        beam = (hd["BMAJ"] * 3600e3, hd["BMIN"] * 3600e3, hd["BPA"])
    return dict(img=img, x=x, y=y, beam=beam, noise=hd.get("NOISE", np.nan), cc=cc)


# ---------------------------------------------------------------- forward model

def dft_matrices(u, v, dev):
    """cos/sin matrices of the separable DFT: A (K, NX) for l, B (K, NY) for m, float32.
    Phases are formed in float64 (u*l reaches tens of turns)."""
    l, m = grid()
    pl = 2 * np.pi * np.outer(u, l * MAS)
    pm = 2 * np.pi * np.outer(v, m * MAS)
    su = np.sinc(u * PIX * MAS)[:, None] if PULSE else 1.0  # np.sinc(x) = sin(pi x)/(pi x)
    sv = np.sinc(v * PIX * MAS)[:, None] if PULSE else 1.0
    f = lambda a: torch.tensor(a, dtype=torch.float32, device=dev)
    return f(np.cos(pl) * su), f(np.sin(pl) * su), f(np.cos(pm) * sv), f(np.sin(pm) * sv)


def forward(img, mats):
    """img (..., NY, NX) -> real and imaginary parts of the model visibilities (..., K).
    Two matrix products per trig function: T = A @ img^T is (K, NY); then a row-wise dot with B."""
    Ac, As, Bc, Bs = mats
    it = img.transpose(-1, -2)          # (..., NX, NY)
    tc, ts = Ac @ it, As @ it           # (..., K, NY)
    re = (Bc * tc - Bs * ts).sum(-1)
    im = (Bs * tc + Bc * ts).sum(-1)
    return re, im


# ---------------------------------------------------------------- imaging

def flux_scale(d):
    """Zero-spacing flux scale F0 (Jy): median amplitude on the shortest 3 per cent of the baselines.
    Only used to make the regularisers dimensionless and to scale the starting image."""
    r = np.hypot(d["u"], d["v"])
    return float(np.median(np.abs(d["vis"][r <= np.percentile(r, 3)])))


def dirty_start(mats, vre, vim, w, f0):
    """Starting image: the naturally weighted dirty image, clipped positive plus a small floor,
    scaled to total flux f0. (The adjoint of the forward model, taken with autograd.)"""
    z = torch.zeros(NY, NX, device=vre.device, requires_grad=True)
    re, im = forward(z, mats)
    (w * (re * vre + im * vim)).sum().backward()
    dirty = z.grad.clamp_min(0) + 1e-4 * z.grad.max()
    return dirty * f0 / dirty.sum()


def regularisers(img, f0):
    """l1 norm (= total flux, the image is positive) and total squared variation, in units of F0."""
    p = img / f0
    l1 = p.sum((-1, -2))
    tsv = ((p[..., 1:, :] - p[..., :-1, :]) ** 2).sum((-1, -2)) + ((p[..., :, 1:] - p[..., :, :-1]) ** 2).sum((-1, -2))
    return l1, tsv


def fit(mats, vre, vim, w, lam, f0, img0, iters=200, mult=None):
    """Regularised maximum likelihood with L-BFGS. Image = theta^2: positive by construction
    (exp(theta) was tried first and is hopelessly ill-conditioned at this dynamic range).
    Minimises, summed over ensemble members,
        sum_k c_k w_k |V_k - model_k|^2 / (2 sum_k c_k)  +  lam_l1 * sum(I)/F0  +  lam_tsv * TSV(I/F0),
    w_k = 1/sigma_k^2, c_k = bootstrap multiplicity (mult, (members, K); all 1 if None).
    img0: starting images (members, NY, NX); lam: (2,) or (members, 2).
    Returns images (members, NY, NX), the first term (reduced chi-squared) per member, and the
    number of forward+backward evaluations."""
    dev = vre.device
    members = img0.shape[0]
    wn = w[None] * (mult if mult is not None else torch.ones(members, 1, device=dev))
    ndat = 2 * (mult.sum(-1) if mult is not None else torch.full((members,), float(len(w)), device=dev))
    lam = torch.as_tensor(lam, dtype=torch.float32, device=dev).expand(members, 2)
    theta = torch.sqrt(img0).clone().requires_grad_(True)
    opt = torch.optim.LBFGS([theta], lr=1.0, max_iter=iters, max_eval=iters * 2, history_size=20,
                            tolerance_grad=1e-12, tolerance_change=1e-14, line_search_fn="strong_wolfe")
    nev = [0]

    def terms():
        img = theta * theta
        re, im = forward(img, mats)
        chi2 = (wn * ((re - vre) ** 2 + (im - vim) ** 2)).sum(-1) / ndat
        l1, tsv = regularisers(img, f0)
        return img, chi2, (chi2 + lam[:, 0] * l1 + lam[:, 1] * tsv).sum()

    def closure():
        opt.zero_grad()
        loss = terms()[2]
        loss.backward()
        nev[0] += 1
        return loss

    opt.step(closure)
    with torch.no_grad():
        img, chi2, _ = terms()
    return img.detach(), chi2.detach(), nev[0]


def chi2_red(img, mats, vre, vim, w):
    re, im = forward(img, mats)
    return ((w * ((re - vre) ** 2 + (im - vim) ** 2)).sum(-1) / (2 * len(w))).item()


def cc_chi2(d, cc, w, dev):
    """Reduced chi-squared of a set of MOJAVE CLEAN components (flux Jy, east mas, north mas)
    against the same visibilities and weights: the reference for our own chi-squared.
    Direct sum on the device, float32 (phases up to ~100 turns: good to 1e-5 turn)."""
    f = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=dev)
    u, v, flux, x, y = f(d["u"] * MAS), f(d["v"] * MAS), f(cc[0]), f(cc[1]), f(cc[2])
    vre, vim, w = f(d["vis"].real), f(d["vis"].imag), f(w)
    chi = 0.0
    for s in range(0, len(u), 16384):
        ph = 2 * np.pi * (u[s:s + 16384, None] * x[None] + v[s:s + 16384, None] * y[None])
        re, im = (flux * torch.cos(ph)).sum(1), (flux * torch.sin(ph)).sum(1)
        chi += (w[s:s + 16384] * ((re - vre[s:s + 16384]) ** 2 + (im - vim[s:s + 16384]) ** 2)).sum().item()
    return chi / (2 * len(u))


# ---------------------------------------------------------------- restoring and comparison

def gauss(x, y, bmaj, bmin, bpa):
    """Elliptical Gaussian, peak 1, at offsets x (east), y (north) in mas; bpa in degrees from
    north through east."""
    th = np.deg2rad(bpa)
    a = x * np.sin(th) + y * np.cos(th)      # along the major axis
    b = x * np.cos(th) - y * np.sin(th)
    return np.exp(-4 * np.log(2) * ((a / bmaj) ** 2 + (b / bmin) ** 2))


def beam_kernel(bmaj, bmin, bpa, half=40, step=0.1):
    """Restoring beam on a grid of `step` mas, FITS-like orientation (columns run east to west)."""
    c = np.arange(-half, half + 1) * step
    x, y = np.meshgrid(-c, c)
    return gauss(x, y, bmaj, bmin, bpa)


def restore(img, beam):
    """Model (..., NY, NX) in Jy/pixel -> restored map in Jy/beam on the FINE grid (same extent;
    each model pixel's flux goes to the fine pixel at its centre), convolved with
    beam = (bmaj mas, bmin mas, bpa deg)."""
    r = int(round(PIX / FINE))
    k = torch.tensor(beam_kernel(*beam, step=FINE), dtype=torch.float32, device=img.device)[None, None]
    up = torch.zeros(*img.shape[:-2], NY * r, NX * r, device=img.device)
    up[..., ::r, ::r] = img
    out = torch.nn.functional.conv2d(up.reshape(-1, 1, NY * r, NX * r), k.flip(-1, -2), padding=k.shape[-1] // 2)
    return out.reshape(up.shape)


def fine_grid():
    """Pixel centres (east, north; mas) of the grid that restore() returns."""
    r = int(round(PIX / FINE))
    return L0 - FINE * np.arange(NX * r), M0 + FINE * np.arange(NY * r)


def clean_on_fine_grid(c):
    """CLEAN map resampled (bilinear) at the fine-grid pixel centres."""
    x, y = fine_grid()
    fx = np.interp(x, c["x"][::-1], np.arange(len(c["x"]))[::-1])  # fractional column
    fy = np.interp(y, c["y"], np.arange(len(c["y"])))
    j0 = np.clip(np.floor(fx).astype(int), 0, len(c["x"]) - 2)
    i0 = np.clip(np.floor(fy).astype(int), 0, len(c["y"]) - 2)
    ax, ay = (fx - j0)[None, :], (fy - i0)[:, None]
    im = c["img"]
    return ((1 - ay) * (1 - ax) * im[np.ix_(i0, j0)] + (1 - ay) * ax * im[np.ix_(i0, j0 + 1)]
            + ay * (1 - ax) * im[np.ix_(i0 + 1, j0)] + ay * ax * im[np.ix_(i0 + 1, j0 + 1)])


def ncc(a, b, mask=None):
    """Normalised cross-correlation (Pearson, means removed) of two maps on the same grid."""
    a, b = (a[mask], b[mask]) if mask is not None else (a.ravel(), b.ravel())
    a, b = a - a.mean(), b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def demo():
    """Self-check: the separable forward model against a brute-force complex DFT, and the
    orientation of the stored array (a source to the south-east must land at low i, low j)."""
    rng = np.random.default_rng(0)
    u, v = rng.uniform(-4.4e8, 4.4e8, (2, 40))
    img = rng.random((NY, NX))
    l, m = grid()
    ref = np.array([(img * np.exp(2j * np.pi * MAS * (a * l[None, :] + b * m[:, None]))).sum() for a, b in zip(u, v)])
    re, im = forward(torch.tensor(img, dtype=torch.float32), dft_matrices(u, v, torch.device("cpu")))
    err = np.abs(re.numpy() + 1j * im.numpy() - ref).max() / np.abs(ref).max()
    assert err < 1e-4, err
    i, j = np.argmin(np.abs(m + 5.0)), np.argmin(np.abs(l - 2.0))   # 5 mas south, 2 mas east
    assert i < np.argmin(np.abs(m)) and j < np.argmin(np.abs(l))
    print(f"forward model agrees with the brute-force DFT to {err:.1e}; orientation ok")


if __name__ == "__main__":
    demo()

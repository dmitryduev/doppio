"""Figures and films from the results of run_all.py.

  python -I movies.py validation   # out/validation.png, out/worst5.png, summary numbers
  python -I movies.py sheet        # out/contact_sheet.png
  python -I movies.py jet          # out/bllac_1995_2026.mp4
  python -I movies.py forming [epoch]   # out/image_forming.mp4 (does its own imaging, needs the GPU)
"""
import csv, json, os, subprocess, sys
from datetime import date
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
import jets

FFMPEG = "/opt/homebrew/bin/ffmpeg"
Z = 0.0686                     # Vermeulen et al. 1995, ApJ, 452, L5 (as quoted on the MOJAVE source page)
BEAM = 0.75                    # mas, common circular restoring beam of the films (run_all.COMMON_BEAM)
WIN = (5.5, -4.0, -16.0, 3.0)  # displayed window: east, west, south, north (mas)
GAP_DAYS = 60                  # frames farther than this from any epoch are marked as interpolated
DAYS_PER_FRAME, FPS = 7, 30
# Uncertainty shown in the films: sigma^2 = (SIG_A * ensemble std)^2 + (SIG_B * thermal noise)^2. The raw
# ensemble (factors 1, 1) is over-confident on faint structure: in the second synthetic test
# (synth_knots.py: core + two faint knots, gain errors that reproduce the chi-squared of the real data)
# the truth lay within 1 / 2 sigma in 0.42-0.45 / 0.70-0.74 of the on-source pixels; with 1.5 and 5 it
# is 0.70-0.80 / 0.96 (README). Intensity is shown only where it is significant: SNR_FULL and above
# fully, fading to nothing at SNR_NONE.
SIG_A, SIG_B = 1.5, 5.0
SNR_NONE, SNR_FULL = 2.0, 3.0
W, H = 1920, 1080


def pc_per_mas(z=Z, h0=71.0, om=0.27):
    """Projected parsec per mas, flat LambdaCDM with the MOJAVE parameters (H0=71, Om=0.27)."""
    zz = np.linspace(0, z, 2001)
    dc = 299792.458 / h0 * np.trapezoid(1 / np.sqrt(om * (1 + zz) ** 3 + 1 - om), zz)   # Mpc
    return dc / (1 + z) * 1e6 * jets.MAS


def results():
    rows = [r for r in csv.DictReader(open(os.path.join(jets.OUT, "results.csv"))) if not r.get("error")]
    num = lambda v: float(v) if v not in ("", None) else np.nan
    return [{k: (v if k in ("epoch", "error") else num(v)) for k, v in r.items()} for r in rows]


def register(mean, std, x, y):
    """Put the core at the origin. The core is taken to be the northernmost local maximum above
    10 % of the peak; MOJAVE centres its maps on the brightest feature, which is the core in all
    epochs but one (1996-02-28, a jet knot). Shifts by whole pixels, only if displaced by > 0.25 mas."""
    c = mean[1:-1, 1:-1]
    loc = (c >= mean[:-2, 1:-1]) & (c >= mean[2:, 1:-1]) & (c >= mean[1:-1, :-2]) & (c >= mean[1:-1, 2:]) & (c > 0.1 * mean.max())
    ii, jj = np.nonzero(loc)
    k = ii.argmax()
    di, dj = ii[k] + 1 - np.argmin(np.abs(y)), jj[k] + 1 - np.argmin(np.abs(x))
    if max(abs(di), abs(dj)) * jets.FINE <= 0.25:
        return mean, std, (0.0, 0.0)
    out = []
    for a, fill in ((mean, 0.0), (std, float(np.median(std)))):
        s = np.full_like(a, fill)
        src = a[max(di, 0):a.shape[0] + min(di, 0), max(dj, 0):a.shape[1] + min(dj, 0)]
        s[max(-di, 0):max(-di, 0) + src.shape[0], max(-dj, 0):max(-dj, 0) + src.shape[1]] = src
        out.append(s)
    return out[0], out[1], (float(x[np.argmin(np.abs(x)) + dj]), float(y[np.argmin(np.abs(y)) + di]))


def load_epochs(rows):
    """Movie-beam mean and total sigma (SIG_A x ensemble std (+) SIG_B x thermal noise) per epoch,
    registered on the core and cropped to WIN."""
    x, y = jets.fine_grid()
    jx = np.flatnonzero((x <= WIN[0] + 1e-6) & (x >= WIN[1] - 1e-6))
    iy = np.flatnonzero((y >= WIN[2] - 1e-6) & (y <= WIN[3] + 1e-6))
    mean, sig, off = [], [], []
    far = y > 2.0   # rows more than 2 mas north of the core: no jet there, used to measure the noise floor
    for r in rows:
        z = np.load(os.path.join(jets.OUT, "epochs", r["epoch"] + ".npz"))
        mm, ss, moved = register(z["movie_mean"], z["movie_std"], x, y)
        if moved != (0.0, 0.0):
            print(f"{r['epoch']}: core found at east {moved[0]:+.1f}, north {moved[1]:+.1f} mas; frame shifted")
        mean.append(mm[np.ix_(iy, jx)])
        sig.append(np.hypot(SIG_A * ss[np.ix_(iy, jx)], SIG_B * r["thermal_mjy"] * 1e-3))
        off.append(np.percentile(mm[far], 99))
    ext = [x[jx[0]] + 0.05, x[jx[-1]] - 0.05, y[iy[0]] - 0.05, y[iy[-1]] + 0.05]
    return np.array(mean), np.array(sig), ext, np.array(off)


def stretch(mean, off):
    """One colour scale for everything: logarithmic, from the median over epochs of the 99th
    percentile of the off-source pixels (north of +2 mas) to the highest peak of any epoch."""
    return LogNorm(vmin=float(np.median(off)), vmax=float(mean.max()), clip=True)


def shown(m, s):
    """Opacity of the intensity panel: 0 below SNR_NONE sigma, 1 above SNR_FULL sigma."""
    return np.clip((m / s - SNR_NONE) / (SNR_FULL - SNR_NONE), 0, 1)


def decorate(ax, scale=True):
    """Scale bar (mas and projected pc) and the beam, in data coordinates of the WIN window."""
    k = pc_per_mas()
    if scale:
        ax.plot([WIN[0] - 0.5, WIN[0] - 2.5], [WIN[2] + 0.8, WIN[2] + 0.8], color="w", lw=2.5, solid_capstyle="butt")
        ax.text(WIN[0] - 0.5, WIN[2] + 1.15, f"2 mas = {2 * k:.1f} pc", color="w", ha="left", va="bottom", fontsize=9)
    ax.add_patch(Circle((WIN[1] + 0.9, WIN[2] + 0.9), BEAM / 2, fc="none", ec="w", lw=1.2))
    ax.text(WIN[1] + 0.9, WIN[2] + 1.5, "beam", color="w", ha="center", va="bottom", fontsize=8)


def ordinal(ep):
    return date(*map(int, ep.split("_"))).toordinal()


def ffmpeg_pipe(path):
    return subprocess.Popen([FFMPEG, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", f"{W}x{H}", "-r", str(FPS),
                             "-i", "-", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "-movflags", "+faststart", path], stdin=subprocess.PIPE)


def emit(fig, pipe, n=1):
    fig.canvas.draw()
    buf = bytes(fig.canvas.buffer_rgba())
    for _ in range(n):
        pipe.stdin.write(buf)


# ------------------------------------------------------------------ film A

def jet_movie():
    rows = results()
    mean, sig, ext, off = load_epochs(rows)
    norm = stretch(mean, off)
    days = np.array([ordinal(r["epoch"]) for r in rows])
    flux = np.array([r["flux"] for r in rows])
    yr = lambda o: 1995 + (o - date(1995, 1, 1).toordinal()) / 365.25
    fig = plt.figure(figsize=(W / 150, H / 150), dpi=150, facecolor="black")
    plt.rcParams.update({"text.color": "w", "axes.labelcolor": "w", "xtick.color": "w", "ytick.color": "w", "axes.edgecolor": "0.6"})
    axi = fig.add_axes([0.055, 0.13, 0.235, 0.77])
    axs = fig.add_axes([0.40, 0.13, 0.235, 0.77])
    im = axi.imshow(mean[0], origin="lower", extent=ext, norm=norm, cmap="inferno", interpolation="bilinear", alpha=shown(mean[0], sig[0]))
    sn = axs.imshow(mean[0] / sig[0], origin="lower", extent=ext, norm=LogNorm(1, 3000, clip=True), cmap="viridis", interpolation="bilinear")
    for ax, t in [(axi, f"Intensity, where S/N > {SNR_FULL:g}"), (axs, "Signal-to-noise (recalibrated)")]:
        ax.set_facecolor("black")
        ax.set_xlabel("relative RA (mas), east to the left", fontsize=9)
        ax.set_title(t, color="w", fontsize=12)
        ax.tick_params(labelsize=8)
    axi.set_ylabel("relative Dec (mas), north up", fontsize=9)
    decorate(axi)
    decorate(axs, scale=False)
    cb = fig.colorbar(im, cax=fig.add_axes([0.295, 0.13, 0.011, 0.77]))
    cb.set_label("Jy / beam  (logarithmic stretch, fixed for the whole film)", fontsize=8)
    cb.ax.tick_params(labelsize=8)
    cb2 = fig.colorbar(sn, cax=fig.add_axes([0.64, 0.13, 0.011, 0.77]))
    cb2.set_label(f"mean / sqrt(({SIG_A:g} x ensemble std)$^2$ + ({SIG_B:g} x thermal noise)$^2$)", fontsize=8)
    cb2.ax.tick_params(labelsize=8)
    gap = axi.text(0, 1.6, "", color="orange", ha="center", va="center", fontsize=10, weight="bold")
    fig.text(0.735, 0.90, "BL Lac (2200+420)", fontsize=21, weight="bold")
    fig.text(0.735, 0.855, "VLBA 15 GHz, MOJAVE visibilities,\nregularised maximum-likelihood images", fontsize=10, va="top", linespacing=1.4)
    tdate = fig.text(0.735, 0.70, "", fontsize=32, weight="bold", family="monospace")
    tnear = fig.text(0.735, 0.655, "", fontsize=10)
    fig.text(0.735, 0.60, f"{len(rows)} epochs; frames between epochs are\nlinear interpolations in time.\n"
             f"1 s of film = {DAYS_PER_FRAME * FPS / 365.25:.2f} yr.\nRestoring beam {BEAM} mas FWHM (circle).\n"
             f"z = {Z}: 1 mas = {pc_per_mas():.2f} pc (projected).\n"
             f"Frames more than {GAP_DAYS} d from any epoch\nare dimmed and marked.\n"
             f"Intensity (ensemble mean) fades out below\nS/N {SNR_FULL:g} and is gone at {SNR_NONE:g}. S/N is recalibrated\n"
             f"on synthetic tests, where faint knots\n(8-30 mJy) came out at 0.4-1.1 of their flux.", fontsize=9, va="top", linespacing=1.5, color="0.85")
    axl = fig.add_axes([0.765, 0.13, 0.215, 0.135])
    axl.set_facecolor("black")
    axl.vlines(yr(days), 0, flux, color="0.45", lw=0.5)
    axl.plot(yr(days), flux, ".", color="#ffb000", ms=3)
    axl.set_xlim(1995, 2027)
    axl.set_ylim(0, flux.max() * 1.08)
    axl.set_xlabel("year (one dot per epoch)", fontsize=9)
    axl.set_ylabel("model flux density (Jy)", fontsize=8)
    axl.tick_params(labelsize=8)
    cur = axl.axvline(1995, color="w", lw=1.2)
    fig.text(0.5, 0.012, jets.CREDIT, fontsize=7.5, ha="center", color="0.8")
    pipe = ffmpeg_pipe(os.path.join(jets.OUT, "bllac_1995_2026.mp4"))
    frames = np.arange(days[0], days[-1] + 1, DAYS_PER_FRAME)
    shots = {int(len(frames) * f): f for f in (0.02, 0.105, 0.33, 0.6, 0.9)}
    for n, d in enumerate(frames):
        k = min(np.searchsorted(days, d, side="right") - 1, len(days) - 2)
        a = (d - days[k]) / (days[k + 1] - days[k])
        m = (1 - a) * mean[k] + a * mean[k + 1]
        s = (1 - a) * sig[k] + a * sig[k + 1]
        near = k if a < 0.5 else k + 1
        dist = abs(d - days[near])
        far = dist > GAP_DAYS
        im.set_data(m)
        sn.set_data(m / s)
        im.set_alpha(shown(m, s) * (0.4 if far else 1.0))
        sn.set_alpha(0.4 if far else 1.0)
        gap.set_text(f"NO EPOCH WITHIN {GAP_DAYS} d\n(interpolated)" if far else "")
        tdate.set_text(date.fromordinal(int(d)).isoformat())
        tdate.set_color("0.55" if far else "w")
        tnear.set_text(f"nearest epoch {date.fromordinal(int(days[near])).isoformat()}  ({dist:d} d away)")
        cur.set_xdata([yr(d), yr(d)])
        emit(fig, pipe, FPS * 2 if n == len(frames) - 1 else 1)
        if n in shots:
            fig.savefig(os.path.join(jets.OUT, f"frame_jet_{n:04d}.png"))
    pipe.stdin.close()
    pipe.wait()
    print("frames", len(frames), "stretch: log from", norm.vmin, "to", norm.vmax, "Jy/beam; pc/mas", pc_per_mas())
    json.dump(dict(vmin_jy_beam=norm.vmin, vmax_jy_beam=norm.vmax, frames=int(len(frames)), fps=FPS, days_per_frame=DAYS_PER_FRAME,
                   pc_per_mas=pc_per_mas(), gap_days=GAP_DAYS, sigma_factor_ensemble=SIG_A, sigma_factor_thermal=SIG_B,
                   snr_none=SNR_NONE, snr_full=SNR_FULL), open(os.path.join(jets.OUT, "movie_jet.json"), "w"), indent=1)


def sheet():
    rows = results()
    mean, sig, ext, off = load_epochs(rows)
    norm = stretch(mean, off)
    days = np.array([ordinal(r["epoch"]) for r in rows])
    pick = sorted(set(int(np.abs(days - t).argmin()) for t in np.linspace(days[0], days[-1], 12)))
    fig, axes = plt.subplots(2, 6, figsize=(15, 10.6), facecolor="black", sharex=True, sharey=True)
    fig.subplots_adjust(left=0.045, right=0.92, bottom=0.07, top=0.9, wspace=0.04, hspace=0.1)
    for ax, k in zip(axes.ravel(), pick):
        ax.set_facecolor("black")
        im = ax.imshow(mean[k], origin="lower", extent=ext, norm=norm, cmap="inferno", interpolation="bilinear", alpha=shown(mean[k], sig[k]))
        ax.set_title(rows[k]["epoch"].replace("_", "-"), color="w", fontsize=14)
        ax.tick_params(colors="w", labelsize=9)
        decorate(ax, scale=(k == pick[0]))
    cb = fig.colorbar(im, cax=fig.add_axes([0.932, 0.07, 0.012, 0.83]))
    cb.set_label(f"Jy / beam (logarithmic stretch, the same for all panels and for the film; {BEAM} mas circular beam)", color="w", fontsize=10)
    cb.ax.tick_params(colors="w")
    fig.suptitle(f"BL Lac (2200+420), VLBA 15 GHz: regularised maximum-likelihood images from MOJAVE visibilities, shown where S/N > {SNR_FULL:g}. North up, east left, axes in mas.",
                 color="w", fontsize=13, y=0.965)
    fig.text(0.5, 0.012, jets.CREDIT, fontsize=9, ha="center", color="0.8")
    fig.savefig(os.path.join(jets.OUT, "contact_sheet.png"), dpi=110, facecolor="black")


# ------------------------------------------------------------------ validation

def validation():
    rows = results()
    g = lambda k: np.array([r[k] for r in rows])
    yr = g("year")
    q = lambda a: "median %.4f, 5-95%% %.4f..%.4f, min %.4f, max %.4f" % (np.median(a), *np.percentile(a, [5, 95]), a.min(), a.max())
    summ = {}
    for k in ("ncc", "ncc_jet", "flux_ratio", "peak_ratio", "chi2", "clean_chi2", "clean_chi2_window", "clean_chi2_positive", "weight_scale", "nvis", "seconds"):
        print(f"{k:13s}", q(g(k)))
        summ[k] = dict(median=float(np.median(g(k))), p05=float(np.percentile(g(k), 5)), p95=float(np.percentile(g(k), 95)), min=float(g(k).min()), max=float(g(k).max()))
    summ["counts"] = dict(epochs=len(rows), ncc_below_0999=int((g("ncc") < 0.999).sum()), ncc_jet_below_099=int((g("ncc_jet") < 0.99).sum()),
                          chi2_above_2=int((g("chi2") > 2).sum()), clean_chi2_above_2=int((g("clean_chi2") > 2).sum()),
                          clean_chi2_window_above_2=int((g("clean_chi2_window") > 2).sum()),
                          ours_better_than_clean_in_window=int((g("chi2") < g("clean_chi2_window")).sum()),
                          weight_scale_outside_0p8_1p25=int(((g("weight_scale") < 0.8) | (g("weight_scale") > 1.25)).sum()),
                          median_chi2_over_clean=float(np.median(g("chi2") / g("clean_chi2"))),
                          median_chi2_over_clean_window=float(np.median(g("chi2") / g("clean_chi2_window"))),
                          median_flux_over_clean_window=float(np.median(g("flux") / g("clean_flux_window"))),
                          median_clean_negative_flux_jy=float(np.median(g("clean_flux_negative"))))
    print(summ["counts"])
    keys = ("epoch", "ncc", "ncc_jet", "flux_ratio", "peak_ratio", "chi2", "clean_chi2", "clean_chi2_window", "clean_chi2_positive", "weight_scale", "nvis",
            "clean_noise_mjy", "thermal_mjy", "bmaj", "bmin", "clean_flux", "clean_flux_window", "clean_flux_negative", "f0")
    worst = np.argsort(g("ncc"))[:5]
    summ["worst5"] = [{k: rows[i][k] for k in keys} for i in worst]
    summ["worst5_jet"] = [{k: rows[i][k] for k in keys} for i in np.argsort(g("ncc_jet"))[:5]]
    summ["worst5_chi2_ratio"] = [{k: rows[i][k] for k in keys} for i in np.argsort(-g("chi2") / g("clean_chi2_window"))[:5]]
    for name in ("worst5", "worst5_jet", "worst5_chi2_ratio"):
        print(name)
        for w in summ[name]:
            print("  ", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in w.items()})
    json.dump(summ, open(os.path.join(jets.OUT, "validation.json"), "w"), indent=1)
    fig, ax = plt.subplots(2, 4, figsize=(17, 8))
    for a, (k, lab) in zip(ax[0], [("ncc", "1 - NCC (whole window)"), ("ncc_jet", "1 - NCC (r > 1.5 mas from the core)"), ("flux_ratio", "total flux: ours / CLEAN components"), ("peak_ratio", "peak: ours / CLEAN (same beam)")]):
        v = 1 - g(k) if k.startswith("ncc") else g(k)
        a.hist(v, bins=np.geomspace(v.min(), v.max(), 30) if k.startswith("ncc") else 30, color="#3b6ea5")
        if k.startswith("ncc"):
            a.set_xscale("log")
        a.set_xlabel(lab)
        a.set_ylabel("epochs")
    b = np.linspace(0.9, 3, 43)
    ax[1, 0].hist(np.clip(g("chi2"), 0, 3), bins=b, alpha=0.8, label="ours", color="#3b6ea5")
    ax[1, 0].hist(np.clip(g("clean_chi2_window"), 0, 3), bins=b, histtype="step", lw=1.5, label="CLEAN components in our window", color="k")
    ax[1, 0].hist(np.clip(g("clean_chi2"), 0, 3), bins=b, alpha=0.6, label="all CLEAN components", color="#d98b2b")
    ax[1, 0].set_xlabel("reduced chi-squared (values > 3 in the last bin)")
    ax[1, 0].legend()
    ax[1, 1].semilogy(yr, g("weight_scale"), ".", color="#3b6ea5")
    ax[1, 1].axhline(1, color="k", lw=0.5)
    ax[1, 1].set_xlabel("year")
    ax[1, 1].set_ylabel("sigma^2 rescale factor (adjacent differences)")
    ax[1, 2].semilogy(yr, 1 - g("ncc"), ".", label="whole window", color="#3b6ea5")
    ax[1, 2].semilogy(yr, 1 - g("ncc_jet"), ".", label="r > 1.5 mas", color="#d98b2b")
    ax[1, 2].set_xlabel("year")
    ax[1, 2].set_ylabel("1 - NCC")
    ax[1, 2].legend()
    ax[1, 3].plot(yr, g("flux_ratio"), ".", label="total flux ratio", color="#3b6ea5")
    ax[1, 3].plot(yr, g("peak_ratio"), ".", label="peak ratio", color="#d98b2b")
    ax[1, 3].axhline(1, color="k", lw=0.5)
    ax[1, 3].set_xlabel("year")
    ax[1, 3].legend()
    fig.suptitle(f"BL Lac, {len(rows)} epochs: our images against the MOJAVE CLEAN maps (same restoring beam, same grid)")
    fig.tight_layout()
    fig.savefig(os.path.join(jets.OUT, "validation.png"), dpi=90)
    # the five worst
    x, y = jets.fine_grid()
    ext = [x[0] + 0.05, x[-1] - 0.05, y[0] - 0.05, y[-1] + 0.05]
    fig, ax = plt.subplots(3, 5, figsize=(15, 17))
    for j, i in enumerate(worst):
        z = np.load(os.path.join(jets.OUT, "epochs", rows[i]["epoch"] + ".npz"))
        nm = LogNorm(max(3 * rows[i]["clean_noise_mjy"] * 1e-3, 1e-4), z["clean"].max(), clip=True)
        ax[0, j].imshow(z["clean"], origin="lower", extent=ext, norm=nm, cmap="inferno")
        ax[0, j].set_title(f"{rows[i]['epoch']}  MOJAVE CLEAN", fontsize=10)
        ax[1, j].imshow(z["restored"], origin="lower", extent=ext, norm=nm, cmap="inferno")
        ax[1, j].set_title(f"ours  NCC {rows[i]['ncc']:.4f}  jet {rows[i]['ncc_jet']:.3f}", fontsize=10)
        lim = 0.02 * z["clean"].max()
        ax[2, j].imshow(z["restored"] - z["clean"], origin="lower", extent=ext, cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax[2, j].set_title("ours - CLEAN, +-2% of peak", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(jets.OUT, "worst5.png"), dpi=70)


# ------------------------------------------------------------------ film B

def forming(ep=None, steps=100):
    import torch
    import run_all
    rows = results()
    ep = ep or max(rows, key=lambda r: r["nvis"] if r["year"] > 2000 else 0)["epoch"]
    dev = jets.device()
    lam = json.load(open(run_all.LAMFILE))
    lam = (lam["lam_l1"], lam["lam_tsv"])
    d = jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
    o = np.argsort(d["t"], kind="stable")
    for k in ("u", "v", "vis", "w", "t", "bl", "ifn"):
        d[k] = d[k][o]
    raw = {k: d[k] for k in ("u", "v", "vis", "w", "t", "bl", "ifn")}   # weights as stored (prep rescales d["w"])
    t, s2, f0 = run_all.prep(d, dev)
    K = len(d["w"])

    def sub(n):
        """Everything the fit of a frame is given, computed from the first n visibilities only: the
        weight rescale, the flux scale and the starting floor too (they used to come from all the data)."""
        dn = {k: a[:n] for k, a in raw.items()}
        s2n, f0n = jets.weight_scale(dn)[0], jets.flux_scale(dn)
        return ([m[:n] for m in t["mats"]], t["vre"][:n], t["vim"][:n], t["w"][:n] * (s2 / s2n)), s2n, f0n

    full, _, _ = jets.fit(*sub(K)[0], lam, f0, jets.dirty_start(*sub(K)[0], f0)[None], iters=run_all.ITERS)
    rfull = jets.restore(full, run_all.COMMON_BEAM)[0].cpu().numpy()
    ns = np.unique(np.linspace(K / steps, K, steps).astype(int))
    x, y = jets.fine_grid()
    jet = np.hypot(*np.meshgrid(x, y)) > 1.5        # everything but the core
    imgs, fid, fidj, prev, s2s, f0s = [], [], [], None, [], []
    for n in ns:
        dat, s2n, f0n = sub(n)
        start = jets.dirty_start(*dat, f0n)[None]
        if prev is not None:
            start = prev + start.min()      # warm start from the previous frame (earlier data only)
        prev, _, _ = jets.fit(*dat, lam, f0n, start, iters=150 if len(imgs) == 0 else 60)
        s2s.append(s2n)
        f0s.append(f0n)
        r = jets.restore(prev, run_all.COMMON_BEAM)[0].cpu().numpy()
        imgs.append(r)
        fid.append(jets.ncc(r, rfull))
        fidj.append(jets.ncc(r, rfull, jet))
    at = lambda f: int(np.searchsorted(ns, f * K))
    print(ep, "K", K, "fidelity (whole, jet only) at 1/5/10/25/50/100 %:", [(round(fid[min(at(f), len(ns) - 1)], 4), round(fidj[min(at(f), len(ns) - 1)], 4)) for f in (0.01, 0.05, 0.1, 0.25, 0.5, 1.0)])
    x, y = jets.fine_grid()
    jx = np.flatnonzero((x <= WIN[0] + 1e-6) & (x >= WIN[1] - 1e-6))
    iy = np.flatnonzero((y >= WIN[2] - 1e-6) & (y <= WIN[3] + 1e-6))
    ext = [x[jx[0]] + 0.05, x[jx[-1]] - 0.05, y[iy[0]] - 0.05, y[iy[-1]] + 0.05]
    crop = lambda a: a[np.ix_(iy, jx)]
    mj = json.load(open(os.path.join(jets.OUT, "movie_jet.json")))
    norm = LogNorm(mj["vmin_jy_beam"], mj["vmax_jy_beam"], clip=True)
    hours = (d["t"] - d["t"][0]) * 24
    plt.rcParams.update({"text.color": "w", "axes.labelcolor": "w", "xtick.color": "w", "ytick.color": "w", "axes.edgecolor": "0.6"})
    fig = plt.figure(figsize=(W / 150, H / 150), dpi=150, facecolor="black")
    auv = fig.add_axes([0.06, 0.38, 0.30, 0.52])
    aim = fig.add_axes([0.50, 0.38, 0.147, 0.52])
    afu = fig.add_axes([0.74, 0.38, 0.147, 0.52])
    afi = fig.add_axes([0.07, 0.09, 0.90, 0.19])
    um, vm = d["u"] / 1e6, d["v"] / 1e6
    lim = 1.05 * np.hypot(um, vm).max()
    auv.set_facecolor("black")
    auv.plot(np.r_[um, -um], np.r_[vm, -vm], ",", color="0.22")
    old, = auv.plot([], [], ".", color="#58a6ff", ms=1.5)
    new, = auv.plot([], [], ".", color="#ffb000", ms=2.5)
    auv.set_xlim(lim, -lim)
    auv.set_ylim(-lim, lim)
    auv.set_aspect("equal")
    auv.set_xlabel("u (million wavelengths)", fontsize=9)
    auv.set_ylabel("v (million wavelengths)", fontsize=9)
    auv.set_title("(u, v) coverage so far (orange: just added; grey: still to come)", fontsize=11, color="w")
    im = aim.imshow(crop(imgs[0]), origin="lower", extent=ext, norm=norm, cmap="inferno", interpolation="bilinear")
    afu.imshow(crop(rfull), origin="lower", extent=ext, norm=norm, cmap="inferno", interpolation="bilinear")
    aim.set_title("image from the data so far", fontsize=11, color="w")
    afu.set_title("image from all the data", fontsize=11, color="w")
    for a in (aim, afu):
        a.set_xlabel("relative RA (mas)", fontsize=9)
        a.tick_params(labelsize=8)
        decorate(a, scale=(a is aim))
    aim.set_ylabel("relative Dec (mas)", fontsize=9)
    cb = fig.colorbar(im, cax=fig.add_axes([0.90, 0.38, 0.01, 0.52]))
    cb.set_label("Jy / beam (logarithmic, as in the jet film)", fontsize=8)
    cb.ax.tick_params(labelsize=8)
    afi.set_facecolor("black")
    frac = ns / K
    line, = afi.plot([], [], color="#ffb000", lw=2, label="jet only (more than 1.5 mas from the core)")
    line2, = afi.plot([], [], color="#58a6ff", lw=2, label="whole image")
    dot, = afi.plot([], [], "o", color="w", ms=5)
    afi.set_xlim(0, 100)
    afi.set_ylim(np.floor(10 * min(fidj)) / 10, 1.02)
    afi.set_xlabel("visibilities used, in time order (% of the observation)", fontsize=9)
    afi.set_ylabel("fidelity: correlation\nwith the full-data image", fontsize=9)
    leg = afi.legend(loc="lower right", fontsize=9, facecolor="black", edgecolor="0.4")
    for tx in leg.get_texts():
        tx.set_color("w")
    afi.tick_params(labelsize=8)
    afi.grid(color="0.25", lw=0.5)
    info = fig.text(0.97, 0.958, "", fontsize=10, ha="right", family="monospace")
    fig.text(0.06, 0.955, f"An image forming: BL Lac, {ep.replace('_', '-')}", fontsize=15, weight="bold")
    fig.text(0.5, 0.012, jets.CREDIT, fontsize=7.5, ha="center", color="0.8")
    pipe = ffmpeg_pipe(os.path.join(jets.OUT, "image_forming.mp4"))
    shots = {int(len(ns) * f) for f in (0.05, 0.3, 0.999)}
    n0 = 0
    for i, n in enumerate(ns):
        old.set_data(np.r_[um[:n0], -um[:n0]], np.r_[vm[:n0], -vm[:n0]])
        new.set_data(np.r_[um[n0:n], -um[n0:n]], np.r_[vm[n0:n], -vm[n0:n]])
        im.set_data(crop(imgs[i]))
        line.set_data(100 * frac[:i + 1], fidj[:i + 1])
        line2.set_data(100 * frac[:i + 1], fid[:i + 1])
        dot.set_data([100 * frac[i]], [fidj[i]])
        info.set_text(f"{100 * frac[i]:5.1f} % of the data | {hours[n - 1]:5.2f} h after the start | fidelity {fid[i]:.4f}, jet {fidj[i]:.4f}")
        emit(fig, pipe, FPS * 3 if i == len(ns) - 1 else 5)
        if i in shots or i == len(ns) - 1:
            fig.savefig(os.path.join(jets.OUT, f"frame_forming_{i:03d}.png"))
        n0 = n
    pipe.stdin.close()
    pipe.wait()
    json.dump(dict(epoch=ep, nvis=K, fraction=frac.tolist(), fidelity=fid, fidelity_jet=fidj, hours=float(hours[-1]),
                   weight_scale_so_far=s2s, flux_scale_so_far=f0s, weight_scale_all=s2, flux_scale_all=f0), open(os.path.join(jets.OUT, "image_forming.json"), "w"))


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"validation": validation, "sheet": sheet, "jet": jet_movie, "forming": lambda: forming(*sys.argv[2:3])}[cmd]()

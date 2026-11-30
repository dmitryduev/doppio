"""Image every epoch, with an ensemble, and compare with MOJAVE's CLEAN maps.

  python -I run_all.py tune          # choose the regulariser weights (cross-validation on 3 epochs)
  python -I run_all.py run [epoch ...]   # all epochs (or the ones named): out/epochs/*.npz, out/results.csv

The CLEAN maps are read only after the imaging of an epoch is finished, for the comparison.
"""
import csv, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["WANDB_MODE"] = "offline"
os.environ["WANDB_SILENT"] = "true"
import numpy as np
import torch
import jets

MEMBERS = 10            # ensemble size
ITERS, ENS_ITERS = 200, 50
LAM_SPREAD = 1.0        # each member: lam * 10**U(-LAM_SPREAD, +LAM_SPREAD), independently for l1 and TSV
COMMON_BEAM = (0.75, 0.75, 0.0)   # mas, circular: median over epochs of sqrt(bmaj*bmin) of the MOJAVE beams
TUNE_EPOCHS = ["1999_07_24", "2009_12_17", "2019_06_13"]
GRID_L1 = [0.1, 0.3, 1.0, 3.0]
GRID_TSV = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
LAMFILE = os.path.join(jets.OUT, "lambda.json")


def prep(d, dev):
    """Rescale the weights (in place) and move the data to the device."""
    s2, npairs = jets.weight_scale(d)
    d["w"] = d["w"] / s2          # from here on w = 1/sigma^2 with the rescaled sigma
    f = lambda a: torch.tensor(a, dtype=torch.float32, device=dev)
    t = dict(mats=jets.dft_matrices(d["u"], d["v"], dev), vre=f(d["vis"].real), vim=f(d["vis"].imag), w=f(d["w"]))
    return t, s2, jets.flux_scale(d)


def load(ep, dev):
    d = jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
    t, s2, f0 = prep(d, dev)
    return d, t, s2, None, f0


def tune():
    """4-fold cross-validation over scans (whole scans are held out, so the test is of the
    interpolation in the (u, v) plane, not of neighbouring samples), on a grid of weights, for
    three epochs. The table goes to out/lambda.json; pick() applies the rule."""
    dev = jets.device()
    table = {}
    for ep in TUNE_EPOCHS:
        d, t, s2, _, f0 = load(ep, dev)
        fold = jets.scans(d) % 4
        train = torch.tensor(np.stack([fold != k for k in range(4)]), dtype=torch.float32, device=dev)
        img0 = jets.dirty_start(t["mats"], t["vre"], t["vim"], t["w"], f0)[None].expand(4, -1, -1)
        res = []
        for l1 in GRID_L1:
            for tsv in GRID_TSV:
                img, _, _ = jets.fit(t["mats"], t["vre"], t["vim"], t["w"], (l1, tsv), f0, img0, iters=120, mult=train)
                re, im = jets.forward(img, t["mats"])
                r2 = t["w"] * ((re - t["vre"]) ** 2 + (im - t["vim"]) ** 2)
                held = ((r2 * (1 - train)).sum(-1) / (2 * (1 - train).sum(-1))).cpu().numpy()
                res.append((l1, tsv, held.mean(), held.std(ddof=1) / 2))
                print(f"{ep} l1={l1:<5} tsv={tsv:<5} held-out chi2 = {held.mean():.4f} +- {held.std(ddof=1) / 2:.4f}", flush=True)
        table[ep] = res
    pick(table)


def pick(table):
    """The rule: pooled score = mean over the tuning epochs of (held-out chi2 / best held-out chi2 of
    that epoch); take the most regularised pair (largest lam_l1*lam_tsv) whose pooled score is within
    1 per cent of the minimum. The same pair is then used for every epoch."""
    t = np.array([table[e] for e in TUNE_EPOCHS])            # (epoch, pair, [l1, tsv, mean, se])
    score = (t[:, :, 2] / t[:, :, 2].min(1, keepdims=True)).mean(0)
    ok = np.flatnonzero(score <= score.min() * 1.01)
    k = ok[np.argmax(np.log(t[0, ok, 0]) + np.log(t[0, ok, 1]))]
    out = dict(lam_l1=float(t[0, k, 0]), lam_tsv=float(t[0, k, 1]), pooled_score=float(score[k]), pooled_best=float(score.min()),
               best_pair=[float(x) for x in t[0, score.argmin(), :2]], table={e: np.asarray(table[e]).tolist() for e in TUNE_EPOCHS})
    json.dump(out, open(LAMFILE, "w"), indent=1)
    print({k: v for k, v in out.items() if k != "table"})


def image_epoch(ep, lam, dev, rng, members=MEMBERS, d=None):
    """Main fit + ensemble for one epoch (or for the visibilities d). No CLEAN input.
    Returns the data, the main image (tensor), a dict of arrays, a dict of numbers and the ensemble."""
    t0 = time.time()
    d = d or jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
    t, s2, f0 = prep(d, dev)
    K = len(d["w"])
    img0 = jets.dirty_start(t["mats"], t["vre"], t["vim"], t["w"], f0)
    main, chi, nev = jets.fit(t["mats"], t["vre"], t["vim"], t["w"], lam, f0, img0[None], iters=ITERS)
    # ensemble: block bootstrap (blocks = baseline x scan, Poisson(1) multiplicities) and a spread of
    # regulariser weights, warm-started from the main image plus the floor of the starting image
    blk = np.unique(d["bl"] * 1000 + jets.scans(d), return_inverse=True)[1]
    mult = torch.tensor(rng.poisson(1.0, (members, blk.max() + 1))[:, blk], dtype=torch.float32, device=dev)
    lams = torch.tensor(np.array(lam)[None] * 10 ** rng.uniform(-LAM_SPREAD, LAM_SPREAD, (members, 2)), dtype=torch.float32, device=dev)
    start = (main + img0.min()).expand(members, -1, -1)
    ens, _, nev2 = jets.fit(t["mats"], t["vre"], t["vim"], t["w"], lams, f0, start, iters=ENS_ITERS, mult=mult)
    rc = jets.restore(ens, COMMON_BEAM)
    out = dict(model=main[0], ens_mean=ens.mean(0), ens_std=ens.std(0), movie_mean=rc.mean(0), movie_std=rc.std(0),
               movie_main=jets.restore(main, COMMON_BEAM)[0])
    out = {k: v.cpu().numpy().astype(np.float32) for k, v in out.items()}
    if dev.type == "mps":
        torch.mps.synchronize()
    sec = time.time() - t0
    num = dict(epoch=ep, year=decimal_year(ep), nvis=K, ngroups=d["ngroups"], freq_ghz=d["freq"] / 1e9, weight_scale=s2, f0=f0,
               chi2=float(chi[0]), flux=float(main.sum()), ens_flux_std=float(ens.sum((-1, -2)).std()),
               thermal_mjy=1e3 / np.sqrt(d["w"].sum()), seconds=sec, evals=nev + nev2 * members,
               vispix_per_s=(nev + nev2 * members) * K * jets.NX * jets.NY / sec)
    return d, main, out, num, ens


def decimal_year(ep):
    from datetime import date
    y, m, dd = map(int, ep.split("_"))
    return y + (date(y, m, dd) - date(y, 1, 1)).days / (366 if y % 4 == 0 else 365)


def compare(ep, d, main, num):
    """Comparison with the MOJAVE CLEAN map of the same epoch (the only place it is read)."""
    c = jets.read_clean(f"{jets.DATA}/2200+420.u.{ep}.icn.fits.gz")
    ours = jets.restore(main, c["beam"])[0].cpu().numpy()
    cl = jets.clean_on_fine_grid(c)
    x, y = jets.fine_grid()
    jet = np.hypot(*np.meshgrid(x, y)) > 1.5
    cc, l, m = c["cc"], *jets.grid()
    inside = (cc[1] <= l[0] + 0.05) & (cc[1] >= l[-1] - 0.05) & (cc[2] >= m[0] - 0.05) & (cc[2] <= m[-1] + 0.05)
    dev = main.device
    num.update(ncc=jets.ncc(ours, cl), ncc_jet=jets.ncc(ours, cl, jet), peak=float(ours.max()), clean_peak=float(cl.max()),
               clean_flux=float(cc[0].sum()), clean_flux_window=float(cc[0][inside].sum()), clean_flux_negative=float(cc[0][cc[0] < 0].sum()),
               clean_chi2=jets.cc_chi2(d, cc, d["w"], dev), clean_chi2_window=jets.cc_chi2(d, cc[:, inside], d["w"], dev),
               clean_chi2_positive=jets.cc_chi2(d, cc[:, inside & (cc[0] > 0)], d["w"], dev),
               clean_noise_mjy=1e3 * c["noise"], bmaj=c["beam"][0], bmin=c["beam"][1], bpa=c["beam"][2])
    num["flux_ratio"] = num["flux"] / num["clean_flux"]
    num["peak_ratio"] = num["peak"] / num["clean_peak"]
    return ours.astype(np.float32), cl.astype(np.float32)


def run(eps):
    import wandb
    dev = jets.device()
    lam = json.load(open(LAMFILE))
    lam = (lam["lam_l1"], lam["lam_tsv"])
    os.makedirs(os.path.join(jets.OUT, "epochs"), exist_ok=True)
    full = not eps
    eps = eps or jets.epochs()
    wb = wandb.init(project="jets", name="bllac-all-epochs" if full else "bllac-subset", mode="offline", dir=jets.HERE,
                    config=dict(lam_l1=lam[0], lam_tsv=lam[1], members=MEMBERS, iters=ITERS, ens_iters=ENS_ITERS, pix_mas=jets.PIX,
                                nx=jets.NX, ny=jets.NY, device=str(dev), common_beam_mas=COMMON_BEAM[0]))
    rng = np.random.default_rng(1)
    rows, t0 = [], time.time()
    for i, ep in enumerate(eps):
        try:
            d, main, arrs, num, _ = image_epoch(ep, lam, dev, rng)
            ours, cl = compare(ep, d, main, num)
        except Exception as e:  # noqa: BLE001  (a bad file must not stop the run; it is reported)
            print(f"{ep} FAILED: {type(e).__name__}: {e}", flush=True)
            rows.append(dict(epoch=ep, error=f"{type(e).__name__}: {e}"))
            continue
        np.savez_compressed(os.path.join(jets.OUT, "epochs", ep + ".npz"), restored=ours, clean=cl, **arrs)
        rows.append(num)
        wb.log({k: v for k, v in num.items()}, step=i)
        print(f"{i:3d} {ep} K={num['nvis']:6d} s2={num['weight_scale']:.2f} chi2={num['chi2']:.3f} (clean {num['clean_chi2']:.3f}, in window {num['clean_chi2_window']:.3f}, positive {num['clean_chi2_positive']:.3f}) "
              f"ncc={num['ncc']:.4f} jet={num['ncc_jet']:.4f} flux={num['flux_ratio']:.3f} peak={num['peak_ratio']:.3f} {num['seconds']:.1f}s", flush=True)
    wall = time.time() - t0
    good = [r for r in rows if "error" not in r]
    summ = dict(epochs=len(good), failed=len(rows) - len(good), wall_s=wall, epochs_per_min=60 * len(good) / wall,
                vispix_per_s=float(np.sum([r["evals"] * r["nvis"] for r in good]) * jets.NX * jets.NY / wall))
    wb.summary.update(summ)
    wb.finish()
    print(summ)
    if full:
        keys = list(good[0].keys()) + ["error"]
        with open(os.path.join(jets.OUT, "results.csv"), "w", newline="") as f:
            wr = csv.DictWriter(f, keys)
            wr.writeheader()
            wr.writerows(rows)
        json.dump(summ, open(os.path.join(jets.OUT, "throughput.json"), "w"), indent=1)


if __name__ == "__main__":
    tune() if sys.argv[1] == "tune" else run(sys.argv[2:])

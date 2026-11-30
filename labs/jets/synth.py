"""Synthetic test of the ensemble uncertainty.

A known model (Gaussian components, visibilities computed analytically, so not on our pixel grid)
is put through the real (u, v) coverage and the real (rescaled) noise of one epoch, imaged with
exactly the pipeline used for the data, and the truth is compared with the ensemble mean and
standard deviation. Thermal noise only: no residual gain errors are simulated.
Usage: python -I synth.py [epoch]
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["WANDB_MODE"] = "offline"
os.environ["WANDB_SILENT"] = "true"
import numpy as np
import torch
import jets, run_all

# flux Jy, east mas, north mas, FWHM mas: a core and a jet running south, then south-east
TRUTH = [(2.5, 0.0, 0.0, 0.12), (0.6, -0.13, -0.87, 0.3), (0.3, -0.24, -1.96, 0.5), (0.15, -0.1, -3.3, 0.9),
         (0.1, 0.55, -5.1, 1.5), (0.05, 1.7, -7.9, 2.5), (0.03, 2.9, -11.3, 3.5)]


def truth_vis(u, v):
    q2 = u * u + v * v
    vis = np.zeros(len(u), complex)
    for s, x, y, fw in TRUTH:
        vis += s * np.exp(-(np.pi * fw * jets.MAS) ** 2 * q2 / (4 * np.log(2))) * np.exp(2j * np.pi * (u * x + v * y) * jets.MAS)
    return vis


def truth_restored(beam):
    """Truth convolved with the beam, Jy/beam, on the fine grid (analytic)."""
    x, y = np.meshgrid(*jets.fine_grid())
    bmaj, bmin, bpa = beam
    out = np.zeros_like(x)
    for s, x0, y0, fw in TRUTH:
        a, b = np.hypot(bmaj, fw), np.hypot(bmin, fw)
        out += s * bmaj * bmin / (a * b) * jets.gauss(x - x0, y - y0, a, b, bpa)
    return out


def truth_pixels(sub=8):
    """Truth integrated over the model pixels, Jy/pixel (sub x sub samples per pixel)."""
    l, m = jets.grid()
    o = (np.arange(sub) + 0.5) / sub - 0.5
    x = (l[:, None] + o[None] * jets.PIX).ravel()
    y = (m[:, None] + o[None] * jets.PIX).ravel()
    X, Y = np.meshgrid(x, y)
    out = np.zeros_like(X)
    for s, x0, y0, fw in TRUTH:
        out += s * jets.gauss(X - x0, Y - y0, fw, fw, 0) * (jets.PIX / sub) ** 2 / (np.pi * fw * fw / (4 * np.log(2)))
    return out.reshape(jets.NY, sub, jets.NX, sub).sum((1, 3))


def coverage(truth, mean, std, mask):
    z = np.abs(truth - mean)[mask] / np.maximum(std[mask], 1e-30)
    return dict(n=int(mask.sum()), within1=float((z < 1).mean()), within2=float((z < 2).mean()),
                factor68=float(np.percentile(z, 68.27)), factor95=float(np.percentile(z, 95.45) / 2))


def main(nreal=5):
    import wandb
    ep = sys.argv[1] if len(sys.argv) > 1 else "2006_04_05"
    dev = jets.device()
    lam = json.load(open(run_all.LAMFILE))
    lam = (lam["lam_l1"], lam["lam_tsv"])
    tr = truth_restored(run_all.COMMON_BEAM)
    tp = truth_pixels()
    wb = wandb.init(project="jets", name="synthetic-uncertainty-test", mode="offline", dir=jets.HERE,
                    config=dict(epoch=ep, lam=lam, members=run_all.MEMBERS, lam_spread_dex=run_all.LAM_SPREAD, realisations=nreal))
    reals = []
    for seed in range(nreal):                           # independent noise and ensemble draws
        rng = np.random.default_rng(100 + seed)
        d = jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
        s2, _ = jets.weight_scale(d)
        sig = np.sqrt(s2 / d["w"])                      # the noise we believe the real data have
        d["vis"] = truth_vis(d["u"], d["v"]) + sig * (rng.standard_normal(len(sig)) + 1j * rng.standard_normal(len(sig)))
        d["w"] = d["w"] / s2 * 1.7                      # hand the pipeline wrong weights on purpose: it must find the factor 1.7
        d, main_img, arrs, num, ens = run_all.image_epoch(ep, lam, dev, rng, d=d)
        thr = num["thermal_mjy"] * 1e-3
        res = dict(seed=seed, nvis=num["nvis"], chi2=num["chi2"], weight_scale_recovered=num["weight_scale"], weight_scale_true=1.7,
                   truth_flux=float(sum(t[0] for t in TRUTH)), flux=num["flux"], ncc_restored=jets.ncc(arrs["movie_mean"], tr), thermal_mjy=num["thermal_mjy"])
        every, on = np.ones(tr.shape, bool), tr > 5 * thr
        floor = np.hypot(arrs["movie_std"], thr)        # ensemble spread (+) thermal noise of the map, as shown in the film
        cases = {"restored, on source (truth > 5x thermal), ensemble std": (tr, arrs["movie_mean"], arrs["movie_std"], on),
                 "restored, on source, ensemble std (+) thermal": (tr, arrs["movie_mean"], floor, on),
                 "restored, all pixels, ensemble std": (tr, arrs["movie_mean"], arrs["movie_std"], every),
                 "restored, all pixels, ensemble std (+) thermal": (tr, arrs["movie_mean"], floor, every),
                 "model pixels, on source (truth > 1e-4 of total), ensemble std": (tp, arrs["ens_mean"], arrs["ens_std"], tp > 1e-4 * tp.sum()),
                 "model pixels, all, ensemble std": (tp, arrs["ens_mean"], arrs["ens_std"], np.ones(tp.shape, bool))}
        res["coverage"] = {k: coverage(*v) for k, v in cases.items()}
        reals.append(res)
        flat = {k: v for k, v in res.items() if k != "coverage"}
        for k, v in res["coverage"].items():
            flat.update({f"{k}/{kk}": vv for kk, vv in v.items()})
        wb.log(flat, step=seed)
        print(f"realisation {seed}: chi2 {res['chi2']:.3f}, weight scale found {res['weight_scale_recovered']:.3f} (true 1.7), "
              f"flux {res['flux']:.3f} (true {res['truth_flux']:.2f}), NCC with truth {res['ncc_restored']:.6f}")
        if seed == 0:
            np.savez_compressed(os.path.join(jets.OUT, "synthetic.npz"), truth_restored=tr.astype(np.float32), truth_pixels=tp.astype(np.float32), **arrs)
    mean = {}
    for k in reals[0]["coverage"]:
        c = [r["coverage"][k] for r in reals]
        mean[k] = {kk: float(np.mean([x[kk] for x in c])) for kk in c[0]}
        mean[k]["within1_range"] = [float(min(x["within1"] for x in c)), float(max(x["within1"] for x in c))]
        mean[k]["within2_range"] = [float(min(x["within2"] for x in c)), float(max(x["within2"] for x in c))]
        v = mean[k]
        print(f"{k:62s} n={int(v['n']):6d}  within 1 sigma {v['within1']:.3f} ({v['within1_range'][0]:.2f}-{v['within1_range'][1]:.2f})  "
              f"within 2 sigma {v['within2']:.3f} ({v['within2_range'][0]:.2f}-{v['within2_range'][1]:.2f})  "
              f"sigma too small by x{v['factor68']:.2f} (68%), x{v['factor95']:.2f} (95%)")
    wb.summary.update({f"mean/{k}/{kk}": vv for k, v in mean.items() for kk, vv in v.items()})
    wb.finish()
    json.dump(dict(epoch=ep, members=run_all.MEMBERS, lam_spread_dex=run_all.LAM_SPREAD, expected=dict(within1=0.6827, within2=0.9545),
                   mean=mean, realisations=reals), open(os.path.join(jets.OUT, "synthetic.json"), "w"), indent=1)


if __name__ == "__main__":
    main()

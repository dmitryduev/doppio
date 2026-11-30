"""Second synthetic test of the uncertainty (written for the independent check, sharing only the
imaging call with the pipeline): a compact core, slightly off the pixel grid, plus two faint knots,
through the (u, v) coverage and noise of another epoch. Truth, coverage and regions are computed
here from scratch. Optionally station gain errors per scan are added (the first test had none).

  python -I synth_knots.py EPOCH [gain_amp_rms gain_phase_deg_rms]    -> out/synthetic_knots_EPOCH[_gains_A_Pdeg].json
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["WANDB_MODE"] = "offline"
os.environ["WANDB_SILENT"] = "true"
import numpy as np
import jets, run_all

# flux Jy, east mas, north mas, FWHM mas (circular Gaussians)
TRUTH = [(3.0, 0.02, -0.03, 0.2), (0.030, -0.4, -3.0, 0.6), (0.008, 1.0, -7.0, 1.0)]
B = run_all.COMMON_BEAM[0]      # film beam, circular
NREAL = 8


def truth_vis(u, v):
    q2 = (u * u + v * v) * jets.MAS ** 2
    return sum(s * np.exp(-np.pi ** 2 * fw ** 2 * q2 / (4 * np.log(2))) * np.exp(2j * np.pi * (u * x + v * y) * jets.MAS) for s, x, y, fw in TRUTH)


def truth_film(X, Y):
    """Truth convolved with the circular film beam, Jy/beam."""
    return sum(s * B * B / (B * B + fw * fw) * np.exp(-4 * np.log(2) * ((X - x) ** 2 + (Y - y) ** 2) / (B * B + fw * fw)) for s, x, y, fw in TRUTH)


def gains(d, amp, ph_deg, rng):
    """Complex station gains, constant over a scan: V_ij -> g_i conj(g_j) V_ij."""
    a1, a2 = (d["bl"] // 256).astype(int), (d["bl"] % 256).astype(int)
    sc = jets.scans(d)
    g = (1 + amp * rng.standard_normal((sc.max() + 1, 256))) * np.exp(1j * np.deg2rad(ph_deg) * rng.standard_normal((sc.max() + 1, 256)))
    return g[sc, a1] * np.conj(g[sc, a2])


def cover(truth, mean, sig, mask):
    z = np.abs(truth - mean)[mask] / np.maximum(sig[mask], 1e-30)
    return dict(n=int(mask.sum()), within1=float((z < 1).mean()), within2=float((z < 2).mean()),
                q68=float(np.percentile(z, 68.27)), q95_half=float(np.percentile(z, 95.45) / 2))


def main():
    import wandb
    ep = sys.argv[1]
    gamp, gph = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (0.0, 0.0)
    tag = f"knots_{ep}" + (f"_gains_{gamp:g}_{gph:g}deg" if gamp or gph else "")
    dev = jets.device()
    lam = json.load(open(run_all.LAMFILE))
    lam = (lam["lam_l1"], lam["lam_tsv"])
    X, Y = np.meshgrid(*jets.fine_grid())
    tr = truth_film(X, Y)
    reg = {"core (r < 1.5 mas)": np.hypot(X - TRUTH[0][1], Y - TRUTH[0][2]) < 1.5,
           "knot A, 30 mJy (r < 1 mas)": np.hypot(X - TRUTH[1][1], Y - TRUTH[1][2]) < 1.0,
           "knot B, 8 mJy (r < 1.5 mas)": np.hypot(X - TRUTH[2][1], Y - TRUTH[2][2]) < 1.5}
    wb = wandb.init(project="jets", name=f"synthetic-{tag}", mode="offline", dir=jets.HERE,
                    config=dict(epoch=ep, truth=TRUTH, gain_amp_rms=gamp, gain_phase_deg_rms=gph, realisations=NREAL, members=run_all.MEMBERS))
    reals, zs = [], {}
    for seed in range(NREAL):
        rng = np.random.default_rng(500 + seed)
        d = jets.read_uvfits(f"{jets.DATA}/2200+420.u.{ep}.uvf")
        s2, _ = jets.weight_scale(d)
        sig = np.sqrt(s2 / d["w"])                       # the noise the pipeline believes the real data have
        vis = truth_vis(d["u"], d["v"])
        if gamp or gph:
            vis = vis * gains(d, gamp, gph, rng)
        d["vis"] = vis + sig * (rng.standard_normal(len(sig)) + 1j * rng.standard_normal(len(sig)))
        d, _, arrs, num, _ = run_all.image_epoch(ep, lam, dev, rng, d=d)
        thr = num["thermal_mjy"] * 1e-3
        mean, std = arrs["movie_mean"].astype(float), arrs["movie_std"].astype(float)
        film = np.hypot(std, thr)
        masks = dict(reg)
        masks["on source (truth > 5 x thermal)"] = tr > 5 * thr
        masks["empty (truth < 0.1 x thermal)"] = tr < 0.1 * thr
        res = dict(seed=seed, chi2=num["chi2"], weight_scale=num["weight_scale"], flux=num["flux"], thermal_mjy=num["thermal_mjy"], nvis=num["nvis"],
                   empty_rms_mjy=1e3 * float(np.sqrt((mean[masks["empty (truth < 0.1 x thermal)"]] ** 2).mean())),
                   knot_flux_ratio={k: float(mean[m].sum() / tr[m].sum()) for k, m in reg.items()},
                   ens_only={k: cover(tr, mean, std, m) for k, m in masks.items()},
                   film_sigma={k: cover(tr, mean, film, m) for k, m in masks.items()})
        for k, m in masks.items():
            zs.setdefault(k, []).append(((mean - tr)[m], std[m], thr))
        reals.append(res)
        wb.log({"chi2": res["chi2"], "flux": res["flux"], **{f"film/{k}/within1": v["within1"] for k, v in res["film_sigma"].items()},
                **{f"film/{k}/within2": v["within2"] for k, v in res["film_sigma"].items()}}, step=seed)
        print(f"{tag} seed {seed}: chi2 {res['chi2']:.3f}, flux {res['flux']:.4f} (truth {sum(t[0] for t in TRUTH):.3f}), empty rms {res['empty_rms_mjy']:.3f} mJy/beam (thermal {res['thermal_mjy']:.3f})", flush=True)
    summ = {}
    for kind in ("ens_only", "film_sigma"):
        for k in reals[0][kind]:
            c = [r[kind][k] for r in reals]
            summ[f"{kind} | {k}"] = {kk: float(np.mean([x[kk] for x in c])) for kk in c[0]} | {
                "within1_range": [min(x["within1"] for x in c), max(x["within1"] for x in c)], "within2_range": [min(x["within2"] for x in c), max(x["within2"] for x in c)]}
    # pooled over realisations: coverage for sigma^2 = (a * ensemble std)^2 + (b * thermal)^2 on a small grid of (a, b)
    cand = {}
    for k, lst in zs.items():
        err = np.concatenate([e for e, _, _ in lst])
        sd = np.concatenate([s for _, s, _ in lst])
        th = np.concatenate([np.full(len(e), t) for e, _, t in lst])
        z = np.abs(err) / np.hypot(sd, th)
        summ[f"pooled | {k}"] = dict(within1=float((z < 1).mean()), within2=float((z < 2).mean()), bias_over_film_sigma=float(np.mean(err / np.hypot(sd, th))))
        cand[k] = {f"{a:g},{b:g}": [float((np.abs(err) < np.hypot(a * sd, b * th)).mean()), float((np.abs(err) < 2 * np.hypot(a * sd, b * th)).mean())]
                   for a in (1, 1.5, 2, 3) for b in (1, 2, 3, 5, 8)}
    for k, v in summ.items():
        print(f"{k:60s} " + ", ".join(f"{kk} {vv:.3f}" if isinstance(vv, float) else f"{kk} {vv}" for kk, vv in v.items() if kk != "n"))
    fr = {k: float(np.mean([r["knot_flux_ratio"][k] for r in reals])) for k in reg}
    print("recovered / true flux in each region (film maps):", {k: round(v, 3) for k, v in fr.items()})
    wb.summary.update({k: v for k, v in summ.items()})
    wb.finish()
    print("on source, (a, b) -> within 1 sigma, within 2 sigma:", {k: [round(x, 3) for x in v] for k, v in cand["on source (truth > 5 x thermal)"].items()})
    json.dump(dict(epoch=ep, truth=TRUTH, gain_amp_rms=gamp, gain_phase_deg_rms=gph, expected=dict(within1=0.6827, within2=0.9545), summary=summ, candidates=cand,
                   flux_ratio=fr, realisations=reals), open(os.path.join(jets.OUT, f"synthetic_{tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()

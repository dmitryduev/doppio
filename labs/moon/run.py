"""A radio telescope on the Moon as one more VLBI station: the design study.

  python -I run.py geometry    (u, v) tracks, visibility, gaps, fringe spacings  -> out/uv_coverage.png, out/geometry.json
  python -I run.py physics     sensitivity, brightness temperature, data volume, clock -> out/physics.json
  python -I run.py triptych    truth / Earth only / Earth + Moon for two sources -> out/triptych_*.png
  python -I run.py sweep       the local design grid, one offline wandb run each -> out/sweep.jsonl
  python -I run.py summary     figures from out/sweep.jsonl                      -> out/sweep_*.png, out/sweep_summary.json
  python -I run.py film        one case, a month building up                     -> out/moon_month.mp4
  python -I run.py one --site pole --source 0454-234 ...   a single design (the entry point of sweep.yaml)
"""
import argparse, itertools, json, os, subprocess, sys, time

os.environ["WANDB_MODE"] = "offline"        # never log in, never sync
os.environ["WANDB_SILENT"] = "true"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import LinearSegmentedColormap
import geom, sim, jets

OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)
# categorical slots (fixed order), surface and ink
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
SEQ = LinearSegmentedColormap.from_list("seq", [SURF, "#9cc3ee", BLUE, "#0b2545"])
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "font.size": 9, "axes.titlesize": 10, "legend.frameon": False, "lines.linewidth": 1.6})
ELEMENTS = ["pole", "artemis84", "nearside", "farside", "orbiter"]
ELABEL = {"pole": "south pole (89.5 S)", "artemis84": "84 S, 0 E", "nearside": "near side (0, 0)", "farside": "far side (0, 180 E)", "orbiter": "Queqiao-2-like orbit"}
ECOL = {"pole": BLUE, "artemis84": VIOLET, "nearside": ORANGE, "farside": AQUA, "orbiter": YELLOW}
DEFAULT = dict(site="nearside", source="3C 279", dish_m=12.0, tsys_k=40.0, freq=8.4, bw_mhz=512.0, days=27, array="VLBA",
               tb_max=2e13, clock="lovex", horizon=0.0)
KM_PER_GL = lambda f: geom.C_KM / (sim.FREQS[f] * 1e9) * 1e9      # km in one giga-wavelength


def dump(name, obj):
    json.dump(obj, open(os.path.join(OUT, name), "w"), indent=1, default=float)


# ---------------------------------------------------------------- one design

def evaluate(cfg, dev, cache):
    """Metrics of one design (see DEFAULT for the variables). cache: dict shared between designs for the
    Earth-only image and Earth-only double test (they do not depend on the lunar element)."""
    t0 = time.perf_counter()
    c = {**DEFAULT, **cfg}
    freq, sc = c["freq"], sim.FREQS[8.4] / sim.FREQS[c["freq"]]
    g = sim.month_geometry(c["source"], c["site"], c["array"], freq, horizon=c["horizon"])
    msefd = sim.lunar_sefd(c["dish_m"], c["tsys_k"], 0.35 if c["dish_m"] < 5 else 0.6)
    tau = sim.coherence_time(sim.FREQS[freq], 8e-13 / (10 if c["clock"] == "x10" else 1))
    comps = sim.components(freq, c["tb_max"])
    d = sim.simulate(g, freq, sim.SEFD, msefd, c["bw_mhz"] * 1e6, comps, tau=tau)
    sel = sim.window(d, g, int(c["days"]))
    m = d["M"]
    inw = (m["slot"] >= sel[0]) & (m["slot"] < sel[1])
    has = np.bincount(m["slot"], minlength=d["nslot"]) > 0
    bM = np.hypot(g["uM"], g["vM"])
    sig = sim.sigma_jy(np.array([sim.SEFD[n][freq] for n in g["names"]]), msefd, c["bw_mhz"] * 1e6, tau)
    out = dict(moon_sefd_jy=msefd, tau_s=tau, n_stations=len(g["names"]),
               moon_up_frac=float(g["upM"].mean()), joint_frac=float(has.mean()),
               max_elev_deg=float(g["elev"].max()) if "elev" in g else 90.0,
               earth_bmax_km=float(np.hypot(g["uE"], g["vE"]).max()),
               sigma_best_mjy=float(sig.min() * 1e3), sigma_stack_mjy=float((1 / sig ** 2).sum() ** -0.5 * 1e3),
               data_tb_per_hour=sim.data_volume_tb_per_hour(c["bw_mhz"] * 1e6),
               det_frac=float((d["slot_snr"][has] >= sim.SNR_DET).mean()) if has.any() else 0.0,
               n_det_scans=int(((d["slot_snr"] >= sim.SNR_DET) & has)[sel[0]:sel[1]].sum()),
               n_earth_vis=int(((d["E"]["slot"] >= sel[0]) & (d["E"]["slot"] < sel[1])).sum()))
    if len(bM):
        out.update(bproj_min_D=float(bM.min() / geom.D_EARTH), bproj_max_D=float(bM.max() / geom.D_EARTH),
                   bproj_med_D=float(np.median(bM) / geom.D_EARTH), gap=float(bM.min() / out["earth_bmax_km"]),
                   fringe_min_uas=float(KM_PER_GL(freq) / bM.max() * 1e-9 / sim.UAS),
                   tb_min_K=float(sim.tb_min(np.median(bM), sim.SNR_DET * out["sigma_stack_mjy"] * 1e-3)))
        if inw.any():
            out["bproj_window_D"] = [float(bM[inw].min() / geom.D_EARTH), float(bM[inw].max() / geom.D_EARTH)]
    key = (c["source"], c["array"], freq, c["bw_mhz"], c["tb_max"], tau, sel)
    seps, pas = np.geomspace(1, 3000, 29) * sc, np.arange(0, 180, 30.0)
    cap = 4000 * sc                                     # "not told apart at any separation tried"
    gpu = 0.0
    if key not in cache:
        imE, cE, _, _, s1 = sim.image(d, sel, freq, dev, False)
        dE, s2 = sim.double_test(d, sel, freq, dev, 0.3, c["tb_max"], seps, pas, False)
        cache[key] = ((imE, cE), np.minimum(sim.dmin(dE, seps), cap))
        gpu += s1 + s2
    imE, dminE = cache[key]
    nM = int((inw & m["det"]).sum())
    if nM:
        _, imM, chi, nM, s1 = sim.image_pair(d, sel, freq, dev, imE)
        dM, s2 = sim.double_test(d, sel, freq, dev, 0.3, c["tb_max"], seps, pas, True)
        dminM = np.minimum(sim.dmin(dM, seps), cap)
        gpu += s1 + s2
    else:
        imM, chi, dminM = imE[0], (imE[1], 0.0), dminE
    out.update(n_moon_vis=nM, chi2_E=imE[1], chi2_EM_earth=chi[0], chi2_EM_moon=chi[1],
               ncc_fine_E=sim.fidelity(imE[0], comps, freq, 20 * sc), ncc_fine_EM=sim.fidelity(imM, comps, freq, 20 * sc),
               ncc_mid_E=sim.fidelity(imE[0], comps, freq, 50 * sc), ncc_mid_EM=sim.fidelity(imM, comps, freq, 50 * sc),
               dmin_E_uas=float(np.median(dminE)), dmin_EM_uas=float(np.median(dminM)), dmin_EM_worst_uas=float(dminM.max()),
               dmin_gain=float(np.median(dminE) / np.median(dminM)), scale=sc, gpu_s=gpu, wall_s=time.perf_counter() - t0)
    out["ncc_fine_gain"] = out["ncc_fine_EM"] - out["ncc_fine_E"]
    return c, out, (d, g, sel, comps, imE[0], imM)


def log_wandb(c, out, group):
    import wandb
    run = wandb.init(project="moon-vlbi", group=group, dir=HERE, mode="offline", config=c, reinit=True,
                     name="{site}|{source}|{dish_m:g}m|{freq:g}GHz|{bw_mhz:g}MHz|{days}d|{array}|{tb_max:.0e}K".format(**c),
                     settings=wandb.Settings(console="off", x_disable_stats=True))
    run.log({k: v for k, v in out.items() if not isinstance(v, list)})
    run.finish()


# ---------------------------------------------------------------- geometry (hard parts 1 and 2)

def geometry():
    geom.load_kernels()
    et, t = geom.times("2028-03-01T00:00:00", np.arange(0, 27.32 * 86400, 900.0))
    r_moon, rot = geom.moon(et)
    n_orb, pole = geom.orbit_normal(et), rot[:, :, 2]
    sta = {a: {k: geom.earth_station(geom.station_xyz(cdp), t) for k, cdp in geom.ARRAYS[a].items()} for a in ("VLBA", "EVN", "SOUTH")}
    rows = []
    fig, axes = plt.subplots(3, 5, figsize=(16, 10.4))
    for ax, (name, iers) in zip(axes.ravel(), geom.SOURCES.items()):
        ra, dec = geom.source_radec(iers)
        s = geom.unit(ra, dec)
        uc, vc = geom.uv(r_moon, ra, dec)
        bc = np.hypot(uc, vc)
        up = {a: np.array([geom.earth_sees(p, r_moon, s) for p in sta[a].values()]) for a in sta}
        anyup = np.concatenate(list(up.values())).any(0)
        emax = {a: 0.0 for a in sta}
        for a in sta:
            ps = list(sta[a].values())
            for i, j in itertools.combinations(range(len(ps)), 2):
                k = up[a][i] & up[a][j]
                if k.any():
                    emax[a] = max(emax[a], float(np.hypot(*geom.uv(ps[j][k] - ps[i][k], ra, dec)).max()))
        best = max(emax, key=emax.get) if dec > -30 else "SOUTH"
        row = dict(source=name, iers=iers, ra=ra, dec=dec, ecl_lat=float(geom.ecl_lat(ra, dec)), orbit_lat=float(np.rad2deg(np.arcsin(n_orb @ s))),
                   selen_dec=float(np.rad2deg(np.arcsin(pole @ s)).mean()), bmin_D=float(bc.min() / geom.D_EARTH), bmax_D=float(bc.max() / geom.D_EARTH),
                   earth_bmax_km=emax, gap=float(bc.min() / max(emax.values())),
                   fringe_uas={f: [float(KM_PER_GL(f) / bc.max() * 1e-9 / sim.UAS), float(KM_PER_GL(f) / bc.min() * 1e-9 / sim.UAS)] for f in sim.FREQS},
                   sites={})
        ax.plot(uc / 1e3, vc / 1e3, color="#b9b8b2", lw=0.8, zorder=1)
        ax.plot(-uc / 1e3, -vc / 1e3, color="#b9b8b2", lw=0.8, zorder=1)
        for q, el in enumerate(ELEMENTS):
            p, see = geom.lunar_element(el, et, r_moon, rot, s)
            r = dict(up=float(see.mean()), **{"with_" + a: float((see & up[a].any(0)).mean()) for a in sta})
            if el in geom.SITES:
                e = geom.elevation(geom.surface_site(*geom.SITES[el], r_moon, rot)[1], s)
                r["max_elev"] = float(e.max())
                r["up_5deg"] = float((e > 5).mean())
            k = see & anyup
            if k.any():
                r["b_D"] = [float(np.hypot(*geom.uv(p[k], ra, dec)).min() / geom.D_EARTH), float(np.hypot(*geom.uv(p[k], ra, dec)).max() / geom.D_EARTH)]
            row["sites"][el] = r
            if el == "artemis84":
                continue                      # table only: four arcs are all a panel can carry
            lw = {"pole": 6.5, "nearside": 3.6, "farside": 3.6, "orbiter": 1.1}[el]      # nested by width, all at their true place
            u, v = geom.uv(p, ra, dec)
            for sgn in (1, -1):
                ax.plot(np.where(k, sgn * u, np.nan) / 1e3, np.where(k, sgn * v, np.nan) / 1e3, color=ECOL[el], lw=lw, zorder=3 + q,
                        label=ELABEL[el] if sgn == 1 else None, solid_capstyle="butt")
        ax.add_patch(plt.Circle((0, 0), max(emax.values()) / 1e3, color=INK, zorder=9, lw=0))
        ax.set_title(f"{name}   ecl. lat. {row['ecl_lat']:+.1f} deg\n", loc="left")
        ax.text(0, 1.02, f"|B| {row['bmin_D']:.1f}-{row['bmax_D']:.1f} D, gap x{row['gap']:.0f}", transform=ax.transAxes, color=INK2, fontsize=8.5)
        ax.set_xlim(430, -430), ax.set_ylim(-430, 430), ax.set_aspect("equal")
        ax.set_xticks([-400, -200, 0, 200, 400]), ax.set_yticks([-400, -200, 0, 200, 400])
        rows.append(row)
    for ax in axes[-1, :3]:
        ax.set_xlabel("u (1000 km)")
    for ax in axes[:, 0]:
        ax.set_ylabel("v (1000 km)")
    axes.ravel()[13].axis("off"), axes.ravel()[14].axis("off")
    h, l = axes[0, 2].get_legend_handles_labels()
    fig.legend(h + [plt.Line2D([], [], color="#b9b8b2", lw=0.8), plt.Line2D([], [], color=INK, marker="o", lw=0, ms=4)],
               l + ["geocentre - Moon centre, whole month", "all Earth-Earth baselines (to scale)"], loc="upper left", bbox_to_anchor=(0.615, 0.30), fontsize=9,
               title="Lunar element sees the source and an\nEarth station is above 10 deg (true positions;\nline width only tells the elements apart)", title_fontsize=9)
    fig.text(0.815, 0.295, "One sidereal month from 2028-03-01,\na point every 15 min. The track is an\nellipse: semi-major axis = Earth-Moon distance,\nsemi-minor = distance x sin(angle between\n"
             "the source and the lunar orbit plane). It\ndoes not close: the distance changes.\n\n"
             f"1 D = 12742 km. At 8.4 GHz 100 000 km\n= {100000 / KM_PER_GL(8.4):.2f} G-lambda, fringe spacing {KM_PER_GL(8.4) / 100000 * 1e-9 / sim.UAS:.0f} uas.\n"
             "Gap = shortest lunar projection / longest\nEarth baseline.\n\nSmooth spherical Moon, horizon at 0 deg:\nwhat the pole 'sees' near the ecliptic is\n1-5 deg above an ideal horizon.",
             va="top", fontsize=8.5, color=INK2)
    fig.suptitle("Earth-Moon (u, v) tracks over a month, and which lunar element can use them", x=0.01, ha="left", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(OUT, "uv_coverage.png"), dpi=130)
    dump("geometry.json", rows)
    print("| source | ecl. lat | lat. to lunar orbit | selenogr. dec | proj. baseline (D) | gap | fringe 8.4 / 15 / 22 / 43 GHz at max B (uas) | "
          + " | ".join(f"{e}: up, with VLBA / EVN / SOUTH, max elev" for e in ELEMENTS) + " |")
    for r in rows:
        cell = lambda e: (f"{r['sites'][e]['up']:.2f}, {r['sites'][e]['with_VLBA']:.2f} / {r['sites'][e]['with_EVN']:.2f} / {r['sites'][e]['with_SOUTH']:.2f}"
                          + (f", {r['sites'][e]['max_elev']:+.1f}" if "max_elev" in r["sites"][e] else ""))
        print(f"| {r['source']} | {r['ecl_lat']:+.1f} | {r['orbit_lat']:+.1f} | {r['selen_dec']:+.1f} | {r['bmin_D']:.1f}-{r['bmax_D']:.1f} | x{r['gap']:.0f} | "
              + " / ".join(f"{r['fringe_uas'][f][0]:.1f}" for f in sim.FREQS) + " | " + " | ".join(cell(e) for e in ELEMENTS) + " |")
    return rows


# ---------------------------------------------------------------- sensitivity and physics limits (hard part 3)

def physics():
    geom.load_kernels()
    out = {}
    B = 384400.0
    out["corr_flux_mjy_per_1e12K"] = {f"{b:.0f} km": 1e12 / sim.tb_min(b, 1e-3) for b in (B, 171000.0, 5.5 * geom.D_EARTH, geom.D_EARTH)}
    # what a given lunar dish detects at 8.4 GHz, 512 MHz, dual polarisation, 300 s, 7 sigma
    rows = []
    for label, dm, ts, eff in (("LOVEX 4.2 m, 89 K, 35%", 4.2, 89.3, 0.35), ("12 m, 40 K, 60%", 12, 40, 0.6), ("25 m, 40 K, 60%", 25, 40, 0.6)):
        ms = sim.lunar_sefd(dm, ts, eff)
        for partner, sig in (("one VLBA dish", sim.sigma_jy(327, ms, 512e6, 300)), ("Effelsberg", sim.sigma_jy(20, ms, 512e6, 300)),
                             ("10 VLBA dishes stacked", sim.sigma_jy(327, ms, 512e6, 300) / np.sqrt(10))):
            rows.append(dict(dish=label, sefd_jy=ms, partner=partner, sigma_mjy=sig * 1e3, det_mjy=7e3 * sig,
                             tb_min_full=sim.tb_min(B, 7 * sig), tb_min_5D=sim.tb_min(5 * geom.D_EARTH, 7 * sig)))
    out["detect"] = rows
    lov = sim.sigma_jy(50000, 50, 512e6, 300, npol=1, eta=1 / 1.7566)
    out["lovex_tianma"] = dict(sigma_mjy=lov * 1e3, tb_min_full=sim.tb_min(B, 7 * lov), tb_min_5p5D=sim.tb_min(5.5 * geom.D_EARTH, 7 * lov),
                               tb_min_0p37D=sim.tb_min(0.37 * geom.D_EARTH, 7 * sim.sigma_jy(50000, 50, 64e6, 300, npol=1, eta=1 / 1.7566)))
    out["radioastron_3c273"] = dict(b_km=171000.0, corr_flux_mjy_for_1e13K=1e13 / sim.tb_min(171000.0, 1e-3))
    out["data"] = {f"{bw} MHz": dict(gbps=2 * bw * 1e6 * 2 * 2 / 1e9, tb_per_hour=sim.data_volume_tb_per_hour(bw * 1e6),
                                     downlink_hours_at_500mbps=2 * bw * 1e6 * 2 * 2 / 500e6) for bw in (64, 512, 2048)}
    out["clock"] = {f"{f} GHz": dict(coherence_lovex_maser_s=sim.coherence_time(sim.FREQS[f], cap=1e9),
                                     sigma_y_needed_for_300s=1 / (2 * np.pi * sim.FREQS[f] * 1e9 * 300),
                                     velocity_error_mm_s_for_1rad_in_300s=geom.C_KM * 1e6 / (2 * np.pi * sim.FREQS[f] * 1e9 * 300)) for f in sim.FREQS}
    # delay rate and fringe rate of a real baseline over the month (VLBA Mauna Kea - lunar pole, 3C 279)
    et, t = geom.times("2028-03-01T00:00:00", np.arange(0, 27.32 * 86400, 60.0))
    r_moon, rot = geom.moon(et)
    ra, dec = geom.source_radec(geom.SOURCES["3C 279"])
    b = geom.surface_site(*geom.SITES["pole"], r_moon, rot)[0] - geom.earth_station(geom.station_xyz(7617), t)
    rate = np.gradient(b @ geom.unit(ra, dec), 60.0)             # km/s
    u, v = geom.uv(b, ra, dec)
    out["rates"] = dict(max_delay_rate_us_per_s=float(np.abs(rate).max() / geom.C_KM * 1e6), max_fringe_rate_khz_8p4=float(np.abs(rate).max() / geom.C_KM * sim.FREQS[8.4] * 1e6),
                        max_uv_speed_km_s=float(np.hypot(np.gradient(u, 60.0), np.gradient(v, 60.0)).max()),
                        delay_ns_per_metre=1e9 / (geom.C_KM * 1e3))
    out["sgr_a_scatter_mas_at_8p4"] = 1.380 * (geom.C_KM * 1e5 / (sim.FREQS[8.4] * 1e9)) ** 2
    out["truth"] = {f: dict(fwhm_uas=sim.components(8.4, f)[:, 3].tolist(), flux_jy=sim.components(8.4, f)[:, 0].tolist()) for f in (2e12, 2e13)}
    dump("physics.json", out)
    print(json.dumps(out, indent=1, default=float))
    return out


# ---------------------------------------------------------------- figures of reconstructions (hard part 4)

def show(ax, img, freq, comps_scale, vmax, label=None):
    l, m, pix = sim.grid(freq)
    b = sim.blur(img, 20 * comps_scale / pix)
    ax.imshow(np.sqrt(np.clip(b, 0, None) / vmax), origin="lower", extent=[l[0] + pix / 2, l[-1] - pix / 2, m[0] - pix / 2, m[-1] + pix / 2],
              cmap=SEQ, vmin=0, vmax=1, interpolation="nearest")
    ax.set_xlim(140 * comps_scale, -560 * comps_scale), ax.set_ylim(-330 * comps_scale, 170 * comps_scale)
    ax.grid(False), ax.set_xticks([]), ax.set_yticks([])
    if label:
        ax.text(0.03, 0.04, label, transform=ax.transAxes, fontsize=8, color=INK, va="bottom")


def triptych():
    dev = jets.device()
    res = {}
    for tag, cfg in (("3C279_nearside", dict(site="nearside", source="3C 279")), ("0454-234_pole", dict(site="pole", source="0454-234"))):
        fig, axes = plt.subplots(3, 4, figsize=(13.2, 7.6))
        res[tag] = {}
        for r, days in enumerate((1, 7, 27)):
            c, out, (d, g, sel, comps, imE, imM) = evaluate({**cfg, "days": days}, dev, {})
            # the same campaign with the inner knot moving outward at 1 uas/day (0.37 mas/yr): an assumed, ordinary blazar speed
            g2 = sim.month_geometry(c["source"], c["site"], c["array"], c["freq"])
            d2 = sim.simulate(g2, c["freq"], sim.SEFD, out["moon_sefd_jy"], c["bw_mhz"] * 1e6, comps, tau=out["tau_s"], motion=(1, -0.866, -0.5))
            _, imV, chiV, _, _ = sim.image_pair(d2, sel, c["freq"], dev)
            mid = comps.copy()
            mid[1, 1:3] += np.array([-0.866, -0.5]) * (sel[0] + sel[1]) / 2 * g["cadence"] / 86400
            vmax = sim.blur(sim.truth_image(comps, c["freq"]), 20 / sim.grid(c["freq"])[2]).max()
            nV = sim.fidelity(imV, mid, c["freq"], 20)
            res[tag][days] = dict(out, ncc_fine_EM_moving=nV, chi2_moon_moving=chiV[1], window_days=[sel[0] / 96, sel[1] / 96])
            name = {1: "one pass", 7: "one week", 27: "one month"}[days]
            show(axes[r, 0], sim.truth_image(comps, c["freq"]), c["freq"], 1, vmax, "truth, 20 uas beam" if r == 0 else None)
            show(axes[r, 1], imE, c["freq"], 1, vmax, f"NCC {out['ncc_fine_E']:.2f}   chi2 {out['chi2_E']:.2f}\n{out['n_earth_vis']} visibilities")
            show(axes[r, 2], imM, c["freq"], 1, vmax, f"NCC {out['ncc_fine_EM']:.2f}   chi2 lunar {out['chi2_EM_moon']:.2f}\n{out['n_det_scans']} lunar scans, |B| {out['bproj_window_D'][0]:.0f}-{out['bproj_window_D'][1]:.0f} D")
            show(axes[r, 3], imV, c["freq"], 1, vmax, f"NCC {nV:.2f}   chi2 lunar {chiV[1]:.2f}\nknot moved {(sel[1] - sel[0]) / 96:.0f} uas")
            axes[r, 0].set_ylabel(f"{name}\n(days {sel[0] / 96:.1f}-{sel[1] / 96:.1f})", color=INK, fontsize=10)
            axes[r, 0].plot([-420, -520], [-300, -300], color=INK, lw=2)
            axes[r, 0].text(-470, -285, "100 uas", ha="center", fontsize=8)
            print(tag, days, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[tag][days].items() if k.startswith(("ncc", "dmin", "chi2", "n_", "det", "bproj", "gpu"))})
        for a, ttl in zip(axes[0], ("Truth", f"Earth only ({c['array']})", f"Earth + Moon ({ELABEL[c['site']]})", "Earth + Moon, knot moving 1 uas/day")):
            a.set_title(ttl, loc="left")
        fig.suptitle(f"{c['source']}, {c['freq']} GHz, {c['bw_mhz']:.0f} MHz, lunar dish {c['dish_m']:.0f} m / {c['tsys_k']:.0f} K, core T_b {c['tb_max']:.0e} K.  "
                     f"\nAll panels convolved to 20 uas (fringe spacing of the longest baseline: {res[tag][27]['fringe_min_uas']:.0f} uas), square-root scale.  NCC: against the truth at 20 uas.",
                     x=0.01, ha="left", fontsize=9.5)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(os.path.join(OUT, f"triptych_{tag}.png"), dpi=130)
        plt.close(fig)
    dump("triptych.json", res)


def film():
    dev = jets.device()
    c = {**DEFAULT}
    g = sim.month_geometry(c["source"], c["site"], c["array"], c["freq"])
    comps = sim.components(c["freq"], c["tb_max"])
    d = sim.simulate(g, c["freq"], sim.SEFD, sim.lunar_sefd(c["dish_m"], c["tsys_k"], 0.6), c["bw_mhz"] * 1e6, comps)
    k = 1 / KM_PER_GL(c["freq"])
    frames = os.path.join(OUT, "film_frames")
    os.makedirs(frames, exist_ok=True)
    vmax = sim.blur(sim.truth_image(comps, c["freq"]), 20 / sim.grid(c["freq"])[2]).max()
    m, e = d["M"], d["E"]
    hist, chis = [], []
    for day in range(1, 28):
        sel = (0, day * 96)
        imE, imM, chi, nM, _ = sim.image_pair(d, sel, c["freq"], dev)
        ncc = sim.fidelity(imM, comps, c["freq"], 20)
        hist.append(ncc)
        chis.append(chi[1])
        fig = plt.figure(figsize=(12.8, 7.2))
        ax = fig.add_axes([0.06, 0.1, 0.42, 0.75])
        ax.plot(g["uc"] * k, g["vc"] * k, color="#d5d4cf", lw=0.8), ax.plot(-g["uc"] * k, -g["vc"] * k, color="#d5d4cf", lw=0.8)
        km = (m["slot"] < sel[1]) & m["det"]
        for sgn in (1, -1):
            ax.plot(sgn * g["uM"][km] * k, sgn * g["vM"][km] * k, ".", color=BLUE, ms=2.5, label="Moon - VLBA, detected" if sgn == 1 else None)
        ke = e["slot"] < sel[1]
        ax.plot(np.r_[g["uE"][ke], -g["uE"][ke]] * k, np.r_[g["vE"][ke], -g["vE"][ke]] * k, ".", color=ORANGE, ms=1.5, label="VLBA - VLBA")
        ax.set_xlim(12, -12), ax.set_ylim(-12, 12), ax.set_aspect("equal")
        ax.set_xlabel("u (G-lambda)"), ax.set_ylabel("v (G-lambda)")
        ax.legend(loc="upper left", markerscale=4, fontsize=9)
        ax.set_title(f"(u, v) coverage after {day} day{'s' if day > 1 else ''}", loc="left")
        ax2 = fig.add_axes([0.54, 0.08, 0.44, 0.56])
        show(ax2, imM, c["freq"], 1, vmax)
        ax2.set_title(f"Earth + Moon, 20 uas beam.  NCC with truth {ncc:.2f}, lunar chi2 {chi[1]:.2f}", loc="left")
        ax2.plot([-420, -520], [-300, -300], color=INK, lw=2)
        ax2.text(-470, -285, "100 uas", ha="center", fontsize=8)
        ax3 = fig.add_axes([0.80, 0.665, 0.18, 0.225])
        show(ax3, sim.truth_image(comps, c["freq"]), c["freq"], 1, vmax)
        ax3.set_title("truth", fontsize=8, loc="left", pad=2)
        for sp in list(ax3.spines.values()) + list(ax2.spines.values()):
            sp.set_visible(True)
        fig.text(0.06, 0.93, f"{c['source']} at {c['freq']} GHz: VLBA plus a {c['dish_m']:.0f} m dish on the lunar near side, one 300 s scan every 15 min, {nM} lunar visibilities",
                 fontsize=12, color=INK)
        fig.savefig(os.path.join(frames, f"f{day:03d}.png"), dpi=100)
        plt.close(fig)
        print(f"film day {day}: {nM} lunar vis, NCC {ncc:.3f}, lunar chi2 {chi[1]:.2f}", flush=True)
    mp4 = os.path.join(OUT, "moon_month.mp4")
    subprocess.run(["/opt/homebrew/bin/ffmpeg", "-y", "-loglevel", "error", "-framerate", "3", "-i", os.path.join(frames, "f%03d.png"),
                    "-vf", "tpad=stop_mode=clone:stop_duration=3", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", "30", mp4], check=True)
    dump("film.json", dict(ncc_by_day=hist, lunar_chi2_by_day=chis))
    print("wrote", mp4)


# ---------------------------------------------------------------- the sweep (hard part 5)

def local_grid():
    dishes = [(4.2, 89.3), (12.0, 40.0), (25.0, 40.0)]
    grid = [dict(site=s, source=q, dish_m=dm, tsys_k=ts, days=dy, tb_max=tb)
            for s in ("pole", "nearside", "farside", "orbiter") for q in ("3C 279", "1334-127", "0454-234", "BL Lac")
            for dm, ts in dishes for dy in (1, 27) for tb in (2e12, 2e13)]
    one = [dict(days=7), dict(freq=15), dict(freq=22), dict(freq=43), dict(freq=22, clock="x10"), dict(freq=43, clock="x10"),
           dict(bw_mhz=64.0), dict(bw_mhz=2048.0), dict(array="EVN"), dict(array="EVN+VLBA"), dict(tsys_k=90.0),
           dict(site="artemis84"), dict(site="artemis84", source="1334-127"), dict(site="pole", source="1334-127", horizon=5.0),
           dict(site="pole", source="3C 279", horizon=5.0), dict(site="pole", source="0454-234", horizon=5.0)]
    one += [dict(source=q) for q in ("3C 273", "OJ 287", "M87", "3C 84", "3C 454.3", "AO 0235+164", "3C 120")]
    return [dict(c, group="factorial") for c in grid] + [dict(c, group="one-at-a-time") for c in one]


def sweep():
    dev = jets.device()
    cache, rows = {}, []
    t0 = time.perf_counter()
    path = os.path.join(OUT, "sweep.jsonl")
    with open(path, "w") as fh:
        for i, cfg in enumerate(local_grid()):
            group = cfg.pop("group")
            c, out, _ = evaluate(cfg, dev, cache)
            log_wandb(c, out, group)
            rows.append({**c, **out, "group": group})
            fh.write(json.dumps(rows[-1], default=float) + "\n")
            fh.flush()
            print(f"{i + 1:3d} {group[:4]} {c['site']:9s} {c['source']:11s} {c['dish_m']:4.1f} m {c['freq']:4.1f} GHz {c['days']:2d} d tb {c['tb_max']:.0e}: up {out['joint_frac']:.2f} "
                  f"det {out['det_frac']:.2f} dmin {out['dmin_E_uas']:6.0f} -> {out['dmin_EM_uas']:6.1f} uas, NCC {out['ncc_fine_E']:.2f} -> {out['ncc_fine_EM']:.2f}, "
                  f"gpu {out['gpu_s']:.1f} s wall {out['wall_s']:.1f} s", flush=True)
    wall = time.perf_counter() - t0
    gpu = sum(r["gpu_s"] for r in rows)
    print(f"{len(rows)} designs in {wall:.0f} s wall, {gpu:.0f} GPU s on {dev}")
    dump("sweep_timing.json", dict(designs=len(rows), wall_s=wall, gpu_s=gpu, device=str(dev)))


def summary():
    rows = [json.loads(l) for l in open(os.path.join(OUT, "sweep.jsonl"))]
    fac = [r for r in rows if r["group"] == "factorial"]
    tim = json.load(open(os.path.join(OUT, "sweep_timing.json")))
    dish = lambda r: f"{r['dish_m']:g} m"
    variables = [("site", lambda r: r["site"]), ("source", lambda r: r["source"]), ("lunar dish", dish),
                 ("core T_b", lambda r: f"{r['tb_max']:.0e} K"), ("campaign", lambda r: f"{r['days']} d")]
    metrics = [("det_frac", "lunar scans detected (fraction)", False), ("dmin_EM_uas", "smallest double told from single (uas)", True),
               ("ncc_fine_gain", "gain in NCC at 20 uas from the Moon", False)]
    # 1. main effects in the factorial: every design a dot, level means as bars
    fig, axes = plt.subplots(len(metrics), len(variables), figsize=(15, 8.6), sharey="row")
    effects = {}
    for i, (mk, ml, logy) in enumerate(metrics):
        for j, (vn, vf) in enumerate(variables):
            ax = axes[i, j]
            levels = list(dict.fromkeys(vf(r) for r in fac))
            means = []
            for x, lv in enumerate(levels):
                y = np.array([r[mk] for r in fac if vf(r) == lv])
                means.append(float(np.exp(np.log(y).mean()) if logy else y.mean()))
                ax.plot(x + np.linspace(-0.25, 0.25, len(y)), np.sort(y), ".", color=BLUE, ms=3, alpha=0.45)
                ax.plot([x - 0.33, x + 0.33], [means[-1]] * 2, color=INK, lw=2)
            effects.setdefault(mk, {})[vn] = dict(zip(levels, means))
            if logy:
                ax.set_yscale("log")
            ax.set_xticks(range(len(levels)))
            ax.set_xticklabels(levels, rotation=20, ha="right", fontsize=8)
            if j == 0:
                ax.set_ylabel(ml, fontsize=8.5)
            if i == 0:
                ax.set_title(vn, loc="left")
    fig.suptitle(f"Main effects in the factorial grid ({len(fac)} designs: 8.4 GHz, 512 MHz, VLBA).  Dots: designs (sorted within a level).  Bars: level means (geometric for the middle row).",
                 x=0.01, ha="left", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(OUT, "sweep_main_effects.png"), dpi=130)
    plt.close(fig)
    # 2. which choices move the result: spread of the level means per variable
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    spread = {}
    for ax, (mk, ml, logy) in zip(axes, metrics):
        s = {vn: (np.log10(max(m.values()) / min(m.values())) if logy else max(m.values()) - min(m.values())) for vn, m in effects[mk].items()}
        spread[mk] = s
        order = sorted(s, key=s.get)
        ax.barh(order, [s[k] for k in order], color=BLUE, height=0.55)
        for k in order:
            ax.text(s[k], k, f" {s[k]:.2f}", va="center", fontsize=8.5, color=INK2)
        ax.set_title(ml, loc="left", fontsize=9)
        ax.set_xlabel("range of the level means" + (" (dex)" if logy else ""))
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, max(s.values()) * 1.18)
    fig.suptitle("Which design choices move the result (factorial grid)", x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(OUT, "sweep_importance.png"), dpi=130)
    plt.close(fig)
    # 3. site x source for the month-long campaign: detected fraction and resolution, per dish and T_b
    sites, srcs = ["pole", "nearside", "farside", "orbiter"], ["3C 279", "1334-127", "0454-234", "BL Lac"]
    fig, axes = plt.subplots(2, 6, figsize=(17, 5.6))
    col = 0
    for tb in (2e12, 2e13):
        for dm in (4.2, 12.0, 25.0):
            for rr, (mk, fmt) in enumerate((("det_frac", "{:.2f}"), ("dmin_EM_uas", "{:.0f}"))):
                ax = axes[rr, col]
                a = np.array([[next(r[mk] for r in fac if r["site"] == s and r["source"] == q and r["dish_m"] == dm and r["tb_max"] == tb and r["days"] == 27)
                               for q in srcs] for s in sites])
                up = np.array([[next(r["n_moon_vis"] for r in fac if r["site"] == s and r["source"] == q and r["dish_m"] == dm and r["tb_max"] == tb and r["days"] == 27)
                                for q in srcs] for s in sites])
                z = a if rr == 0 else 1 - (np.log10(a) - 0.5) / 2.2          # dark = good in both rows
                ax.imshow(z, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
                for y in range(4):
                    for x in range(4):
                        ax.text(x, y, fmt.format(a[y, x]) if up[y, x] or rr == 0 else "-", ha="center", va="center", fontsize=9, color="white" if z[y, x] > 0.55 else INK)
                ax.set_xticks(range(4)), ax.set_yticks(range(4))
                ax.set_xticklabels(srcs if rr == 1 else [], rotation=25, ha="right", fontsize=8)
                ax.set_yticklabels(sites if col == 0 else [], fontsize=8.5)
                ax.grid(False)
                if rr == 0:
                    ax.set_title(f"T_b {tb:.0e} K, {dm:g} m dish", loc="left", fontsize=9)
            col += 1
    axes[0, 0].set_ylabel("lunar scans detected\n(fraction)", fontsize=9)
    axes[1, 0].set_ylabel("smallest double told\nfrom single (uas)", fontsize=9)
    fig.suptitle("One month, 8.4 GHz, VLBA: site against source ('-': the Moon adds nothing; the Earth-only value is ~200 uas)", x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(OUT, "sweep_site_source.png"), dpi=130)
    plt.close(fig)
    # 4. one variable at a time around the default design
    base = next(r for r in fac if all(r[k] == v for k, v in DEFAULT.items()))
    oat = [("default", base)] + [(", ".join(f"{k}={r[k]:g}" if isinstance(r[k], float) else f"{k}={r[k]}" for k in DEFAULT if r[k] != DEFAULT[k]), r)
                                 for r in rows if r["group"] == "one-at-a-time"]
    fig, axes = plt.subplots(1, 4, figsize=(15, 0.3 * len(oat) + 1.6), sharey=True)
    ylab = [n for n, _ in oat][::-1]
    for ax, (mk, ml, logx) in zip(axes, (("det_frac", "lunar scans detected", False), ("dmin_EM_uas", "smallest double (uas); tick: Earth only", True),
                                         ("ncc_fine_EM", "NCC at one fringe spacing; tick: Earth only", False), ("tb_min_K", "T_b needed at the median baseline (K)", True))):
        x = [r.get(mk, np.nan) for _, r in oat][::-1]
        ax.plot(x, ylab, "o", color=BLUE, ms=6)
        ek = {"dmin_EM_uas": "dmin_E_uas", "ncc_fine_EM": "ncc_fine_E"}.get(mk)
        if ek:
            ax.plot([r[ek] for _, r in oat][::-1], ylab, "|", color=INK2, ms=9, mew=1.6)
        ax.axvline(base.get(mk, np.nan), color=GRID, lw=1.2, zorder=0)
        if logx:
            ax.set_xscale("log")
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        if mk == "tb_min_K":
            ax.set_xlim(1e11, 1e13)
        ax.set_title(ml, loc="left", fontsize=9)
    fig.suptitle("One choice changed at a time (default: near side, 3C 279, 12 m / 40 K, 8.4 GHz, 512 MHz, VLBA, one month, core T_b 2e13 K, LOVEX-class maser)", x=0.01, ha="left", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(OUT, "sweep_one_at_a_time.png"), dpi=130)
    plt.close(fig)
    # throughput and the cost of the full grid of sweep.yaml
    import re
    y = open(os.path.join(HERE, "sweep.yaml")).read()
    nfull = int(np.prod([len(v.split(",")) for v in re.findall(r"values: \[(.*?)\]", y)]))
    by = {dy: float(np.mean([r["gpu_s"] for r in rows if r["days"] == dy])) for dy in (1, 7, 27)}
    per = float(np.mean(list(by.values())))
    s = dict(designs=len(rows), gpu_s=tim["gpu_s"], wall_s=tim["wall_s"], device=tim["device"], gpu_s_per_design=tim["gpu_s"] / len(rows),
             wall_s_per_design=tim["wall_s"] / len(rows), gpu_s_by_campaign_days=by, full_grid_designs=nfull,
             full_grid_gpu_hours=nfull * per / 3600, full_grid_wall_hours_one_gpu=nfull * per / 3600 * tim["wall_s"] / tim["gpu_s"],
             effects=effects, spread=spread)
    name = lambda r: "{site}|{source}|{dish_m:g}m|{freq:g}GHz|{days}d|{array}|{tb_max:.0e}K".format(**r)
    s["not_converged"] = {name(r): r["chi2_EM_moon"] for r in rows if r["n_moon_vis"] and r["chi2_EM_moon"] > 1.2}     # lunar chi2 after all restarts
    s["worse_with_moon"] = {name(r): [r["ncc_fine_E"], r["ncc_fine_EM"]] for r in rows if r["ncc_fine_gain"] < -0.03}
    dump("sweep_summary.json", s)
    print(json.dumps({k: v for k, v in s.items() if k not in ("effects",)}, indent=1, default=float))
    print(json.dumps(effects, indent=1, default=float))
    print("one at a time:")
    for n, r in oat:
        print(f"  {n:45s} up {r['joint_frac']:.2f} det {r['det_frac']:.2f} tau {r['tau_s']:5.0f} s  sigma_stack {r['sigma_stack_mjy']:.2f} mJy  Tb_min {r.get('tb_min_K', np.nan):.1e} K  "
              f"dmin {r['dmin_E_uas']:6.1f} -> {r['dmin_EM_uas']:6.1f} (worst PA {r['dmin_EM_worst_uas']:6.1f}) uas  NCC {r['ncc_fine_E']:.2f} -> {r['ncc_fine_EM']:.2f} (lunar chi2 {r['chi2_EM_moon']:.2f})  fringe {r.get('fringe_min_uas', np.nan):.1f} uas")


def one(argv):
    p = argparse.ArgumentParser()
    for k, v in DEFAULT.items():
        p.add_argument("--" + k, type=type(v), default=v)
    c = vars(p.parse_args(argv))
    c, out, _ = evaluate(c, jets.device(), {})
    log_wandb(c, out, "sweep")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    if cmd == "one":
        one(sys.argv[2:])
    else:
        for name in ("geometry", "physics", "triptych", "sweep", "summary", "film") if cmd == "all" else (cmd,):
            {"geometry": geometry, "physics": physics, "triptych": triptych, "sweep": sweep, "summary": summary, "film": film}[name]()

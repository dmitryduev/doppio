#!/usr/bin/env python3
"""How an agent plans an observation with doppio, with the scientist in control.

The goal is a sentence such as "position JUICE against a quasar with European and Chinese
antennas some time in the next six weeks". This program does what a careful agent would:

  (a) geometry first: follow the spacecraft across the sky over the whole range and find when
      a bright, compact calibrator passes close to it (the target moves, so this is what
      changes most from day to day);
  (b) for the best days, plan a handful of arrays (the whole network and subsets) and time
      windows (the whole pass, its densest hours, the hours the regions share);
  (c) compare the plans on what the planner computed (calibrator separation, SNR on the
      weakest station, hours, baselines, beam, Sun angle), keep the few that are best in
      different ways, and say in words why each is there and what it gives up;
  (d) write them as a proposals file for `crema --proposals FILE`, where the scientist looks,
      edits and chooses;
  (e) with --wait (or later with --act), read the decision file and act on it: the chosen
      plan and its VEX file, or, if the scientist changed the request, a new plan around the
      change and a second round of proposals where something better was found.

Every number printed or written comes from doppio.track, doppio.calibrators or doppio.plan.

  agent_plan.py juice --from 2027-02-15 --days 42 --orbit horizons:-28 \\
      --region Europe=Germany,Italy,Spain,Sweden,Finland,Poland,Latvia,"The Netherlands" \\
      --region China=China --out juice/plans.json --wait
  agent_plan.py mex --from 2013-12-20 --days 11 --out mex/plans.json
  agent_plan.py --act mex/plans.json        # after crema wrote mex/plans.decision.json
"""

import argparse
import datetime as dt
import itertools
import json
import math
import pathlib
import sys
import time

import numpy as np

import doppio

C = 299_792_458.0  # m/s
DEG = math.degrees(1.0)  # degrees per radian
MAS = DEG * 3.6e6
HOUR = dt.timedelta(hours=1)
# the planner's detection limit on the weakest baseline (docs/CLI.md, "plan"); a calibrator within
# a factor two of it is reported as marginal
DETECTION_SNR = 7.0


def when(text):
    """An epoch of a plan or of a request (`2013-12-29T00:50:00.000Z`) as a naive UTC datetime."""
    return dt.datetime.fromisoformat(text.replace("Z", "")).replace(tzinfo=None)


def iso(t):
    return t.strftime("%Y-%m-%dT%H:%M:%S")


def hhmm(text):
    return when(text).strftime("%H:%M")


def unit(ra, dec):
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def angle(a, b):
    """Angle [rad] between unit vectors (the columns of `a` against `b`)."""
    return np.arctan2(np.linalg.norm(np.cross(a.T, b), axis=-1), a.T @ b)


# ---------------------------------------------------------------------------------------------
# (a) geometry: when does a calibrator pass close to the target?


def geometry(args, config):
    start = when(args.start)
    stop = start + dt.timedelta(days=args.days) - HOUR  # the last hourly sample of the last day
    sky = doppio.track(args.spacecraft, iso(start), iso(stop), step=3600.0, orbit=args.orbit, config=config)
    points = sky["track"]
    path = unit(np.array([p["ra"] for p in points]), np.array([p["dec"] for p in points]))
    # every calibrator near the track: a cone search each time the target has moved half a radius
    found, last = {}, None
    for k, p in enumerate(points):
        if last is None or angle(path[:, k], last) > math.radians(args.max_separation) / 2:
            near = doppio.calibrators(
                p["ra"], p["dec"], args.max_separation, band=args.band, min_flux_jy=args.min_flux, config=config
            )
            found.update((c["name"], c) for c in near)
            last = path[:, k]
    events = []
    for c in found.values():
        sep = angle(path, unit(c["ra"], c["dec"])) * DEG  # one value per hour
        k = int(sep.argmin())
        total = c["flux_total"]
        events.append(
            {
                "calibrator": c["name"],
                "closest_deg": float(sep[k]),
                "utc": points[k]["utc"],
                "edge": k in (0, len(points) - 1),  # still approaching at an end of the range
                "flux_unresolved_jy": c["flux_unresolved"],
                "flux_total_jy": total,
                "compact": c["flux_unresolved"] / total if total else None,
                "icrf3": c["icrf3"],
                "nobs": c["nobs"],
                "sep": sep,
            }
        )
    # an hour is coarse for a pass through a beam: follow the closest ones minute by minute
    coarse = sum(p["rate"] for p in points) / len(points) * 3600 * DEG
    for e in events:
        if e["closest_deg"] < 5 * coarse and not e["edge"]:
            t = when(e["utc"])
            fine = doppio.track(args.spacecraft, iso(t - HOUR), iso(t + HOUR), step=60.0, config={"spacecraft": [sky["orbit"]]})["track"]
            near = unit(np.array([p["ra"] for p in fine]), np.array([p["dec"] for p in fine]))
            sep = angle(near, unit(found[e["calibrator"]]["ra"], found[e["calibrator"]]["dec"])) * DEG
            e["closest_deg"], e["utc"] = float(sep.min()), fine[int(sep.argmin())]["utc"]
    events.sort(key=lambda e: e["closest_deg"])
    return sky, [start, stop], events


def half_beam_deg(args, config):
    """Half of lambda / D of the largest dish of the network: inside it the calibrator is in beam."""
    craft = next((s for s in doppio.spacecraft(config=config) if s["slug"] == args.spacecraft), {})
    carrier = craft.get("downlink_hz", {}).get(args.band.lower()) or doppio.BAND_CENTRE[args.band]
    dishes = [
        s["diameter"]
        for s in doppio.stations(config=config)
        if args.network in s["networks"] and s["sefd"].get(args.band) and s["diameter"] and not s["decommissioned"]
    ]
    return 0.5 * C / carrier / max(dishes) * DEG if dishes else 0.0


def show_geometry(args, sky, span, events, beam):
    points = sky["track"]
    print(f"(a) {sky['spacecraft']} from the geocentre, {iso(span[0])} .. {iso(span[1])}, orbit from {sky['orbit_source']}")
    for note in sky["notes"]:
        print(f"    note: {note}")
    print(
        f"    it moves {sum(p['rate'] for p in points) / len(points) * DEG * 86400:.2f} deg/day on the sky; "
        f"Sun angle {min(p['sun_separation'] for p in points) * DEG:.0f} to "
        f"{max(p['sun_separation'] for p in points) * DEG:.0f} deg"
    )
    print(
        f"    {len(events)} calibrators of at least {args.min_flux} Jy unresolved at {args.band} band come within "
        f"{args.max_separation} deg (in beam of the largest {args.network} dish: within {beam * 60:.2f} arcmin)"
    )
    print("    calibrator   closest[deg]  when (UTC)        unres[Jy]  total[Jy]  compact  ICRF3  nobs")
    for e in events[:12]:
        mark = " in beam" if e["closest_deg"] < beam else ""
        mark += " (at the edge of the range: still approaching)" if e["edge"] else ""
        compact = f"{e['compact']:.2f}" if e["compact"] else "-"
        print(
            f"    {e['calibrator']:<12} {e['closest_deg']:>12.3f}  {e['utc'][:16].replace('T', ' ')}  "
            f"{e['flux_unresolved_jy']:>9.3f}  {e['flux_total_jy'] or float('nan'):>9.3f}  {compact:>7}  "
            f"{'yes' if e['icrf3'] else 'no':>5}  {e['nobs']:>4}{mark}"
        )
    print("    day by day, the nearest calibrator at its closest that day:")
    for d in range(args.days):
        sl = slice(24 * d, 24 * d + 24)
        e = min(events, key=lambda e: e["sep"][sl].min(), default=None)
        if e is not None and len(e["sep"][sl]):
            print(f"      {points[24 * d]['utc'][:10]}  {e['calibrator']:<12} {e['sep'][sl].min():6.2f} deg  {e['flux_unresolved_jy']:.3f} Jy")


# ---------------------------------------------------------------------------------------------
# (b) arrays and windows


def arrays(args, config, took):
    """Array choices from the antennas the planner took of the network (`took`: the stations of a
    whole-network plan) and their country: the whole network, the antennas of the named regions,
    the more sensitive half and the two (four, without regions) most sensitive."""
    country = {s["station"]: s["country"] for s in doppio.stations(config=config)}
    by_sefd = sorted(took, key=lambda s: s["sefd"] or math.inf)
    groups = {name: [s for s in by_sefd if country.get(s["name"]) in countries] for name, countries in args.region}
    for name, members in groups.items():
        if len(members) < 2:
            sys.exit(f"region {name}: {len(members)} antennas of {args.network} at {args.band} band; two are needed")
    names = lambda stations: sorted(s["name"] for s in stations)  # noqa: E731
    out = [{"key": "network", "label": f"the whole {args.network}", "request": {"network": args.network}, "names": names(took)}]
    each = list(groups.values()) or [by_sefd]
    of = " of each region" if groups else ""
    choices = [
        ("regions", " + ".join(groups), [s for g in groups.values() for s in g]),
        ("sensitive", f"the more sensitive half{of}", [s for g in each for s in g[: max(2, math.ceil(len(g) / 2))]]),
        ("lean", f"the {'two' if groups else 'four'} most sensitive{of}", [s for g in each for s in g[: 2 if groups else 4]]),
    ]
    for key, label, members in choices:
        if len(members) >= 2 and all(names(members) != a["names"] for a in out):
            out.append({"key": key, "label": label, "request": {"stations": names(members)}, "names": names(members)})
    regions = {name: [s["name"] for s in members] for name, members in groups.items()}
    return out, regions


def joint(plan, regions):
    """The longest stretch of the window in which at least two antennas of every region have the
    target up together, and the hours of all such stretches: (start, stop, hours)."""
    w = plan["windows"][0]
    t0, minutes = when(w["start"]), int((when(w["stop"]) - when(w["start"])).total_seconds() // 60)
    up = {s["name"]: [(when(i["start"]), when(i["stop"])) for i in s["up"]] for s in plan["stations"]}
    ok = []
    for m in range(minutes + 1):
        t = t0 + dt.timedelta(minutes=m)
        ok.append(all(sum(any(a <= t <= b for a, b in up.get(n, [])) for n in names) >= 2 for names in regions.values()))
    runs = [list(g) for shared, g in itertools.groupby(range(len(ok)), key=lambda m: ok[m]) if shared]
    if not runs:
        return None, None, 0.0
    longest = max(runs, key=len)
    minute = lambda m: t0 + dt.timedelta(minutes=m)  # noqa: E731
    return minute(longest[0]), minute(longest[-1]), sum(len(r) - 1 for r in runs) / 60


def figures(plan, regions):
    """The numbers of one computed plan that candidates are compared on, and what to mind about it;
    or (None, why it is no candidate)."""
    note = plan["notes"][-1] if plan["notes"] else "nothing planned"
    if not plan["windows"] or not plan["scans"] or not plan["precision"]:
        return None, note
    too_close = [n for n in plan["notes"] if n.startswith("TOO CLOSE")]
    if too_close:
        return None, too_close[0]
    w, s = plan["windows"][0], plan["setup"]
    cal = next(c for c in plan["calibrators"] if c["name"] == plan["calibrator"])
    weakest = cal["snr"]["weakest"] if cal["snr"] else None
    if not cal["detectable"]:
        snr = f"SNR {weakest['snr']:.1f}" if weakest else "no SNR (no SEFD)"
        return None, f"{cal['name']} is not detected on the weakest baseline in one scan ({snr})"
    target = [scan for scan in plan["scans"] if scan["kind"] == "target"]
    u = v = 0.0  # extent of the projected baselines of the target scans, east-west and north-south
    for _, group in itertools.groupby(plan["uv"], key=lambda p: p["scan"]):
        for p, q in itertools.combinations(list(group), 2):
            u, v = max(u, abs(p["u"] - q["u"])), max(v, abs(p["v"] - q["v"]))
    # the keys crema checks against its own planner are spelt as it spells them (window_start, window_h,
    # stations, baseline_hours, max_baseline_km, min_sun_deg, calibrator, separation_deg, flux_jy,
    # calibrator_snr, scans, on_target_h, beam_mas); the rest are this program's own
    fig = {
        "window_start": iso(when(w["start"])),
        "window_stop": iso(when(w["stop"])),
        "window_h": (when(w["stop"]) - when(w["start"])).total_seconds() / 3600,
        "stations": len(w["stations"]),
        "stations_up": [w["fewest"], w["most"]],
        "baseline_hours": w["baseline_hours"],
        "max_baseline_km": w["max_baseline"] / 1e3,
        "min_sun_deg": w["min_sun_separation"] * DEG,
        "calibrator": cal["name"],
        "separation_deg": cal["separation"][1] * DEG,  # in mid-window
        "separation_range_deg": [x * DEG for x in cal["separation"]],  # start, middle, end
        "closest_deg": cal["closest"] * DEG,
        "in_beam": cal["in_beam"],
        "flux_jy": cal["flux_unresolved"],
        "flux_total_jy": cal["flux_total"],
        "calibrator_snr": cal["snr"]["median"]["snr"],
        "snr_weakest": weakest["snr"],
        "snr_baseline": "-".join(weakest["stations"]),
        "scan_s": cal["snr"]["scan"],
        "path_error_mm": cal["path_error"] * 1e3,
        "scans": len(plan["scans"]),
        "on_target_h": sum(scan["length"] for scan in target) / 3600,
        "antenna_hours": sum(scan["length"] * len(scan["stations"]) for scan in plan["scans"]) / 3600,
        "beam_mas": plan["precision"]["beam"] * MAS,
        "ns_over_ew": v / u if u else None,
        "precision_uas": plan["precision"]["total"] * MAS * 1e3,
    }
    if regions:
        fig["joint_h"] = joint(plan, regions)[2]
    # what the agent must not settle alone
    mind = [f"TEMPLATE frequency set-up ({len(s['channels'])} x {s['bandwidth'] / 1e6:.0f} MHz at {s['carrier'] / 1e6:.3f} MHz): the stations' real set-up is yours to give"]
    if not s["carrier_documented"]:
        mind.append(f"no downlink carrier on record for {plan['spacecraft']}: planned at the band centre")
    estimated = [st["name"] for st in plan["stations"] if st["sefd_estimated"]]
    if estimated:
        mind.append(f"SEFD estimated from the dish diameter, not a catalogue value: {', '.join(estimated)}")
    thin = []
    if weakest["snr"] < 2 * DETECTION_SNR:
        thin.append(f"SNR {weakest['snr']:.0f} on {fig['snr_baseline']} is within a factor two of the detection limit")
    if not cal["icrf3"]:
        thin.append("its position is the RFC's, it is not an ICRF3 source")
    if cal["flux_total"] and cal["flux_unresolved"] < 0.5 * cal["flux_total"]:
        thin.append(f"only {cal['flux_unresolved'] / cal['flux_total']:.2f} of its flux is unresolved on long baselines")
    if thin:
        mind.append(f"calibrator {cal['name']} on thin evidence: {'; '.join(thin)} (catalogue flux densities are medians, not today's)")
    mind += [n for n in plan["notes"] if n.startswith("PLANNING GRADE") or "predictions" in n or "dropped" in n or "shorten" in n]
    return fig, mind


class Search:
    """Plans made so far: every candidate with its request and figures, and what was not planned."""

    def __init__(self, args, config, regions=None):
        self.args, self.config, self.regions = args, config, regions or {}
        self.candidates, self.rejected, self.plans, self.seconds = [], [], 0, 0.0

    def plan(self, request):
        t = time.monotonic()
        try:
            return doppio.plan(request, config=self.config)
        finally:
            self.plans, self.seconds = self.plans + 1, self.seconds + time.monotonic() - t

    def add(self, array, kind, request, event=""):
        """Plan `request` and keep it as a candidate; returns the plan, or None with the reason in
        `rejected` (or because the same request was planned before, from another day)."""
        if any(c["asked"] == request for c in self.candidates + self.rejected):
            return None
        try:
            plan = self.plan(request)
            fig, mind = figures(plan, self.regions)
            if fig and fig["stations"] < self.args.min_antennas:
                fig, mind = None, f"only {fig['stations']} antennas are up in the window"
            elif fig and fig["window_h"] < self.args.min_hours:
                fig, mind = None, f"{fig['window_h']:.1f} h is shorter than --min-hours"
        except (doppio.MissingError, ValueError, RuntimeError) as e:
            fig, mind = None, str(e).split(" (offline")[0]
        if fig is None:
            self.rejected.append({"day": request["from"][:10], "array": array["key"], "kind": kind, "asked": request, "why": mind})
            return None
        self.candidates.append(
            {
                "event": event,
                "array": array["key"],
                "label": array["label"],
                "kind": kind,
                "asked": request,
                # the proposal names the calibrator the planner ranked first, so that an edit elsewhere keeps it
                "request": request | {"calibrator": fig["calibrator"]},
                "fig": fig,
                "mind": mind,
                "notes": plan["notes"],
            }
        )
        return plan

    def passes(self, array, event, span):
        """The candidates of one array around one event (the closest approach of a calibrator): of
        the two passes nearest to it the whole pass, its densest hours, and the hours the regions
        share."""
        args, around = self.args, when(event["utc"])
        label = f"{event['calibrator']} closest on {event['utc'][:10]}"
        base = {"spacecraft": args.spacecraft} | array["request"] | {"min_stations": args.min_antennas}
        base |= {"band": args.band} if args.band != "X" else {}
        # two days around the epoch, inside the range searched
        lo = max(span[0], min(around - 24 * HOUR, span[1] - 48 * HOUR))
        hi = min(span[1], lo + 48 * HOUR)
        try:
            windows = self.plan(base | {"from": iso(lo), "to": iso(hi)})["windows"]
        except (doppio.MissingError, ValueError, RuntimeError) as e:
            windows, why = [], str(e).split(" (offline")[0]
        else:
            why = f"never {args.min_antennas} antennas up together"
        # a pass cut by these two days is not one; a pass cut by the range searched is what there is
        start, stop = (lambda w: when(w["start"])), (lambda w: when(w["stop"]))
        real = [w for w in windows if (start(w) > lo or lo == span[0]) and (stop(w) < hi or hi == span[1])]
        if not real:
            self.rejected.append({"day": iso(around)[:10], "array": array["key"], "kind": "pass", "asked": None, "why": why})
        for w in sorted(real, key=lambda w: abs(start(w) + (stop(w) - start(w)) / 2 - around))[:2]:
            inside = base | {"from": iso(start(w)), "to": iso(stop(w))}
            plan = self.add(array, "pass", inside, label)
            if not plan:
                continue
            if start(w) == span[0] or stop(w) == span[1]:
                self.candidates[-1]["mind"].append("the pass is cut by the range searched: it goes on beyond it")
            if stop(w) - start(w) > (args.core_hours + 0.5) * HOUR:
                self.add(array, "core", inside | {"duration_h": args.core_hours}, label)
            if self.regions:
                a, b, _ = joint(plan, self.regions)
                if a and b - a >= args.min_hours * HOUR and b - a < stop(w) - start(w) - HOUR / 2:
                    self.add(array, "joint", base | {"from": iso(a), "to": iso(b)}, label)


# ---------------------------------------------------------------------------------------------
# (c) the handful that are best in different ways


def criteria(regions):
    """(key, what it is best at, value where smaller is better, how to say the value). The first
    is the planner's own figure for a calibrator: the path error of the separation in quadrature
    with the phase noise of one calibrator solution on the weakest baseline."""
    mean = lambda f: sum(f["separation_range_deg"]) / 3  # noqa: E731
    cal = lambda f: f"{f['path_error_mm']:.2f} mm at {mean(f):.2f} deg and SNR {f['snr_weakest']:.0f}"  # noqa: E731
    out = [
        ("calibrator", "the smallest calibrator path error, separation and phase noise together", lambda f: f["path_error_mm"], cal),
        ("coverage", "the most baseline-hours", lambda f: -f["baseline_hours"], lambda f: f"{f['baseline_hours']:.0f} baseline-hours"),
        ("beam", "the finest beam", lambda f: f["beam_mas"], lambda f: f"{f['beam_mas']:.2f} mas"),
        ("ask", "the smallest ask of antenna time", lambda f: f["antenna_hours"], lambda f: f"{f['antenna_hours']:.0f} antenna-hours"),
    ]
    if regions:
        shared = " and ".join(regions)
        hours = lambda f: f"{f['joint_h']:.1f} h shared by {shared}"  # noqa: E731
        out.insert(1, ("joint", f"the longest common visibility of {shared}", lambda f: -f["joint_h"], hours))
    return out


def times_worse(mine, best):
    """How many times worse than the best a criterion value is (smaller is better; the negated
    ones, where larger is, compare the other way round)."""
    a, b = (mine, best) if mine > 0 else (best, mine)
    return abs(a / b) if b else math.inf


def best_of(candidates, value):
    """The best candidate on a criterion. Values within 5 % of the best count as equal (a few
    per cent of baseline-hours are not a reason to change the date) and the smaller rule-of-thumb
    position error decides among them."""
    top = min(value(c["fig"]) for c in candidates)
    return min((c for c in candidates if value(c["fig"]) <= top + 0.05 * abs(top)), key=lambda c: c["fig"]["precision_uas"])


def keep(candidates, limit, regions=None):
    """For each criterion in turn its best candidate; one that already won is not taken twice, it
    is credited with the second win. If all of them were planned for one closest approach, the
    best plan of another is added: dates slip. Returns [(candidate, [criteria it wins])]."""
    kept = []
    for key, _, value, _ in criteria(regions):
        best = best_of(candidates, value)
        won = next((wins for c, wins in kept if c is best), None)
        if won is not None:
            won.append(key)
        elif len(kept) < limit:
            kept.append((best, [key]))
    events = {c["event"] for c, _ in kept}
    others = [c for c in candidates if c["event"] not in events]
    if len(events) == 1 and others and len(kept) < limit:
        kept.append((min(others, key=lambda c: c["fig"]["precision_uas"]), ["date"]))
    return kept


def rationale(c, wins, candidates, kept, regions):
    """Why this one, what it gives up, what to mind: every number is a figure of a computed plan."""
    f, crit = c["fig"], criteria(regions)
    say = {key: (label, value, text) for key, label, value, text in crit}
    top = lambda k: min(say[k][1](o["fig"]) for o in candidates)  # noqa: E731
    why = [f"{say[k][0]} ({say[k][2](f)}{'' if say[k][1](f) == top(k) else ', within 5 % of the best'})" for k in wins if k in say]
    if "date" in wins:
        why.append(f"the smallest rule-of-thumb position error of the plans for another approach ({c['event']}), should the date slip")
    lines = [f"Why: of the {len(candidates)} candidate plans this one has {'; and '.join(why)}." if why else "As decided."]
    a, north, sep = f["window_start"], f["ns_over_ew"], f["separation_range_deg"]
    lines.append(
        f"{f['calibrator']} ({f['flux_jy']:.3f} Jy unresolved) is {sep[0]:.2f} to "
        f"{sep[2]:.2f} deg from the target{', in beam at its closest' if f['in_beam'] else ''}; "
        f"one {f['scan_s']:.0f} s scan gives SNR {f['snr_weakest']:.0f} on the weakest baseline {f['snr_baseline']}. "
        f"{f['window_h']:.1f} h from {a[:16].replace('T', ' ')} UTC with {f['stations_up'][0]} to {f['stations_up'][1]} of "
        f"{f['stations']} antennas up, {f['on_target_h']:.1f} h on the target, beam {f['beam_mas']:.2f} mas"
        + (f" (baselines reach {north:.2f} as far north-south as east-west)" if north else "")
        + f", Sun {f['min_sun_deg']:.0f} deg away; rule-of-thumb position error {f['precision_uas']:.0f} uas."
    )
    # the two criteria on which it is furthest behind the proposal that wins them (else the best plan)
    behind = []
    for key, _, value, text in crit:
        winner = next((i for i, (_, won) in enumerate(kept) if key in won), None)
        best = kept[winner][0] if winner is not None else min(candidates, key=lambda o: value(o["fig"]))
        if key not in wins and value(f) != value(best["fig"]):
            where = f"proposal {chr(97 + winner)}" if winner is not None else "a plan not kept"
            behind.append((times_worse(value(f), value(best["fig"])), f"{text(f)} where {where} has {text(best['fig'])}"))
    behind = [text for ratio, text in sorted(behind, reverse=True)[:2] if ratio > 1.05]
    if behind:
        lines.append(f"Gives up: {'; '.join(behind)}.")
    lines.append(f"Mind: {'; '.join(c['mind'])}.")
    return " ".join(lines)


def title(c):
    a, b = c["fig"]["window_start"], c["fig"]["window_stop"]
    b = hhmm(b) + ("" if a[:10] == b[:10] else " next day")
    kind = {"pass": "whole pass", "core": "densest hours", "joint": "shared hours", "decided": "as decided", "free": "re-planned"}[c["kind"]]
    return f"{a[:10]} {hhmm(a)}-{b} UTC, {c['label']} ({c['fig']['stations']} antennas), {kind}, {c['fig']['calibrator']}"


def proposals_of(question, candidates, kept, regions):
    return {
        "author": "examples/agent_plan.py (doppio %s)" % doppio.__version__,
        "created": iso(dt.datetime.now(dt.timezone.utc)),
        "question": question,
        "proposals": [
            {
                "id": chr(97 + i),
                "title": title(c),
                "rationale": rationale(c, wins, candidates, kept, regions),
                "request": c["request"],
                "claims": c["fig"] | {"wins": wins, "notes": c["notes"]},
            }
            for i, (c, wins) in enumerate(kept)
        ],
    }


def show_candidates(search, kept):
    joint_h = any("joint_h" in c["fig"] for c in search.candidates)
    print("    array      window  from (UTC)        hours  ant  calibrator   sep[deg]    SNR  path[mm]  bl-h  beam[mas]  ant-h  uas" + ("  joint[h]" if joint_h else "") + "  kept")
    for c in search.candidates:
        f = c["fig"]
        mark = next((f"{chr(97 + i)}: {', '.join(wins)}" for i, (k, wins) in enumerate(kept) if k is c), "")
        print(
            f"    {c['array']:<9}  {c['kind']:<6}  {f['window_start'][:16].replace('T', ' ')}  {f['window_h']:5.1f}  "
            f"{f['stations']:>3}  {f['calibrator']:<11}  {sum(f['separation_range_deg']) / 3:8.2f}  {f['snr_weakest']:5.0f}  "
            f"{f['path_error_mm']:8.2f}  {f['baseline_hours']:4.0f}  {f['beam_mas']:9.2f}  {f['antenna_hours']:5.0f}  "
            f"{f['precision_uas']:3.0f}  " + (f"{f['joint_h']:8.1f}  " if joint_h else "") + mark
        )
    for r in search.rejected:
        print(f"    {r['array']:<9}  {r['kind']:<6}  {r['day']}  not a candidate: {r['why']}")


def search(args):
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    sky, span, events = geometry(args, None)
    config = {"spacecraft": [sky["orbit"]]}  # every plan on the orbit of the track: nothing more is fetched
    show_geometry(args, sky, span, events, half_beam_deg(args, config))
    if not events:
        sys.exit("no calibrator near the track: widen --max-separation or lower --min-flux")
    days = []  # the day of the closest approach of each of the best events, a day once
    for e in events:
        if e["utc"][:10] not in [d for d, _ in days] and len(days) < args.plan_days:
            days.append((e["utc"][:10], e))
    print("\n(b) planning " + ", ".join("%s (%s at %.2f deg)" % (d, e["calibrator"], e["closest_deg"]) for d, e in days))
    found = Search(args, config)
    # what the planner takes of the network (in service, a receiver in the band, a position at the date)
    first = {"spacecraft": args.spacecraft, "network": args.network, "from": iso(span[0]), "to": iso(min(span[1], span[0] + 24 * HOUR))}
    took = found.plan(first | ({"band": args.band} if args.band != "X" else {}))
    choices, found.regions = arrays(args, config, took["stations"])
    regions = found.regions
    for a in choices:
        print(f"    array {a['key']:<9} {a['label']}: {len(a['names'])} antennas ({', '.join(a['names'])})")
    for (_, e), array in itertools.product(days, choices):
        found.passes(array, e, span)
    if not found.candidates:
        show_candidates(found, [])
        sys.exit("no plan could be made: see the reasons above")
    kept = keep(found.candidates, args.keep, regions)
    print(f"\n(c) {found.plans} plans in {found.seconds:.0f} s; {len(found.candidates)} candidates, {len(found.rejected)} rejected")
    show_candidates(found, kept)
    for _, e in days:
        mine = [c["fig"] for c in found.candidates if c["event"].startswith(e["calibrator"])]
        seen = any(when(f["window_start"]) <= when(e["utc"]) <= when(f["window_stop"]) for f in mine)
        if mine and not seen:
            print(
                f"    {e['calibrator']}: its closest approach ({e['closest_deg']:.3f} deg at {e['utc'][:16].replace('T', ' ')}) falls outside "
                f"every pass planned; the plans have it at {min(f['closest_deg'] for f in mine):.2f} deg at best"
            )
    question = args.question or f"{sky['spacecraft']} against a calibrator with {args.network}, {iso(span[0])[:10]} + {args.days} days"
    file = proposals_of(question, found.candidates, kept, regions)
    doppio.write_proposals(out, file)
    # the record of the search, for --act and for whoever asks where a number came from
    record = {"config": config, "regions": regions, "span": [iso(t) for t in span], "events": [{k: v for k, v in e.items() if k != "sep"} for e in events]}
    record |= {"candidates": found.candidates, "rejected": found.rejected, "plans": found.plans}
    out.with_suffix(".search.json").write_text(json.dumps(record, indent=1) + "\n")
    print(f"\n(d) {len(kept)} proposals in {out} (all {found.plans} plans: {out.with_suffix('.search.json')})")
    for p in file["proposals"]:
        print(f"\n  {p['id']}  {p['title']}\n     {p['rationale']}")
    edge = [e["calibrator"] for _, e in days if e["edge"]]
    print(
        f"\nNot explored: days other than {', '.join(d for d, _ in days)}; other networks than {args.network} and other subsets "
        f"than the {len(choices)} above; passes other than the two nearest each closest approach; cycle times, elevation "
        f"limits and the calibrator flux limit (planner defaults); a second calibrator per plan (the planner's first-ranked "
        f"one is scheduled); station availability, which doppio does not know."
        + (f" {', '.join(edge)}: still approaching at the edge of the range, a date beyond it may be better." if edge else "")
    )
    print(f"\nOpen them:  crema --proposals {out}\nthen (or with --wait):  {sys.argv[0]} --act {out}")
    return out


# ---------------------------------------------------------------------------------------------
# (e) the decision


def agree(claim, ours):
    """A claimed figure against the one computed now: numbers within 1 %, lists item by item, the
    rest equal."""
    if isinstance(claim, list) and isinstance(ours, list):
        return len(claim) == len(ours) and all(map(agree, claim, ours))
    number = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)  # noqa: E731
    if number(claim) and number(ours):
        return abs(ours - claim) <= 0.01 * abs(claim)
    return claim == ours


def against(claims, fig):
    """The claims of a proposal held against the figures of the plan computed now: (those that
    disagree, those there is no figure for). `wins` and `notes` are words of this program, not
    figures of a plan."""
    names = [k for k in claims if k not in ("wins", "notes")]
    return [k for k in names if k in fig and not agree(claims[k], fig[k])], [k for k in names if k not in fig]


def act(path):
    """Act on the decision for the proposals file `path`: report the chosen plan and its VEX file,
    or plan again around what the scientist changed."""
    path = pathlib.Path(path)
    proposals, decision = doppio.read_proposals(path), doppio.read_decision(doppio.decision_path(path))
    record = path.with_suffix(".search.json")
    record = json.loads(record.read_text()) if record.exists() else {}
    config, regions = record.get("config"), record.get("regions") or {}
    chosen = next((p for p in proposals["proposals"] if p["id"] == decision["chosen"]), None)
    request = {k: v for k, v in decision["request"].items() if v is not None}
    print(f"(e) decision of {decision['decided']}: " + (f"proposal {chosen['id']} ({chosen['title']})" if chosen else "a plan of the scientist's own") + (", edited" if decision["edited"] else ""))
    if decision.get("note"):
        print(f"    note: {decision['note']}")
    found = Search(argparse.Namespace(min_antennas=0, min_hours=0.0), config, regions)
    mine = {"key": "decided", "label": request.get("network") or f"{len(request.get('stations', []))} named antennas"}
    plan = found.add(mine, "decided", request)
    if not found.candidates:
        print(f"    the request as decided gives no plan: {found.rejected[-1]['why']}\n    nothing written; change the request in crema, or ask for another search")
        return 1
    decided = found.candidates[0]
    f = decided["fig"]
    vex = decision["vex"]
    if not vex:
        vex = str(path.with_name(f"{path.stem}.{decision['chosen'] or 'own'}.vex"))
        doppio.plan(request, vex=vex, config=config)
    print(f"    {title(decided)}")
    print(f"    {f['window_h']:.1f} h, {f['stations']} antennas, {f['calibrator']} at {sum(f['separation_range_deg']) / 3:.2f} deg, SNR {f['snr_weakest']:.0f} on {f['snr_baseline']}, beam {f['beam_mas']:.2f} mas, {f['precision_uas']:.0f} uas (rule of thumb)")
    print(f"    VEX: {vex}  ({len(plan['scans'])} scans; near field '{plan['near_field'][0]}={plan['near_field'][1]}')")
    for m in decided["mind"]:
        print(f"    mind: {m}")
    if chosen and not decision["edited"]:
        # "reproduced" only when every claim was compared and agreed: a count, a name or a date that differs
        # is named, and so is a claim this program has no figure for
        off, unchecked = against(chosen["claims"], f)
        said = [f"these claims are not reproduced (numbers to 1 %): {', '.join(off)}"] if off else []
        said += [f"not checked, no such figure here: {', '.join(unchecked)}"] if unchecked else []
        print("    the plan is the one proposed" + (f", but {'; '.join(said)}" if said else ": every figure claimed is reproduced"))
        return 0
    # edited, or the scientist's own: what changed, what it costs, and whether the rest should follow
    changed = set()
    if chosen:
        before, after = doppio.complete_request(chosen["request"]), doppio.complete_request(request)
        same = lambda a, b: math.isclose(a, b, rel_tol=1e-9) if isinstance(a, float) and isinstance(b, float) else a == b  # noqa: E731
        changed = {k for k in before.keys() | after.keys() if not same(before.get(k), after.get(k))}
        print(f"    changed against proposal {chosen['id']}: {', '.join(sorted(changed)) or 'nothing the planner sees'}")
        for key, _, value, text in criteria(regions):
            try:
                was, now = text(chosen["claims"]), text(f)
            except (KeyError, TypeError):  # a proposals file of another author: its claims are its own
                continue
            if was != now:
                print(f"      {key}: {was} -> {now}")
    # what followed from what the scientist changed is planned again: the calibrator ranking, and for
    # another array the placement of the window within the day around it (inside the range searched)
    free = dict(request)
    if "calibrator" not in changed:
        free.pop("calibrator", None)
    if changed & {"stations", "network"} and not changed & {"from", "to", "duration_h"}:
        middle = when(f["window_start"]) + (when(f["window_stop"]) - when(f["window_start"])) / 2
        lo, hi = middle - 12 * HOUR, middle + 12 * HOUR
        if record.get("span"):
            lo, hi = max(lo, when(record["span"][0])), min(hi, when(record["span"][1]))
        free |= {"from": iso(lo), "to": iso(hi)}
    if free != request:
        found.add(mine, "free", free)
    for r in found.rejected:
        print(f"    planned again around the change, but no plan: {r['why']}")
    better = []
    for c in found.candidates[1:]:
        wins = [key for key, _, value, _ in criteria(regions) if value(c["fig"]) < value(f) - 0.05 * abs(value(f))]
        if wins:
            better.append((c, wins))
    if not better:
        print(f"    planned again around the change ({found.plans - 1} more): nothing beats the plan as decided by 5 % on any criterion; it stands")
        return 0
    kept = [(decided, [])] + better
    file = proposals_of(f"second round: {proposals['question']}", found.candidates, kept, regions)
    second = path.with_name(f"{path.stem}.round2.json")
    doppio.write_proposals(second, file)
    for p in file["proposals"][1:]:
        print(f"    with the rest planned again around the change: {p['title']}\n      {p['rationale']}")
    print(f"    the plan as decided stands unless you choose otherwise:  crema --proposals {second}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("spacecraft", nargs="?", help="library name: slug, name or id (juice, mex, -41)")
    ap.add_argument("--from", dest="start", metavar="DATE", help="first day of the range (UTC)")
    ap.add_argument("--days", type=int, default=42, help="length of the range [42]")
    ap.add_argument("--network", default="EVN", help="network of the planner station catalogue [EVN]")
    ap.add_argument("--region", action="append", default=[], metavar="NAME=COUNTRY,...", help="antennas the goal names, by country (repeat); subsets keep every region and the hours they share are tried")
    ap.add_argument("--band", default="X", help="S, X or Ka [X]")
    ap.add_argument("--orbit", metavar="SOURCE", help="orbit source (horizons:-28, esa:MEX) [the library's first that delivers]")
    ap.add_argument("--max-separation", type=float, default=3.0, metavar="DEG", help="calibrators that come this close are followed [3]")
    ap.add_argument("--min-flux", type=float, default=0.05, metavar="JY", help="least unresolved flux density [0.05, the planner's]")
    ap.add_argument("--plan-days", type=int, default=3, metavar="N", help="days planned: those of the N closest approaches [3]")
    ap.add_argument("--core-hours", type=float, default=4.0, metavar="H", help="length of the 'densest hours' window [4]")
    ap.add_argument("--min-antennas", type=int, default=3, metavar="N", help="antennas up together for a pass to count, and in a plan [3: the fewest that close a phase triangle]")
    ap.add_argument("--min-hours", type=float, default=2.0, metavar="H", help="no shorter plan is proposed [2; a choice, not physics: the planner does not know the SNR of the spacecraft signal]")
    ap.add_argument("--keep", type=int, default=5, metavar="N", help="proposals kept at most [5]")
    ap.add_argument("--question", help="the goal in one line, for the proposals file")
    ap.add_argument("--out", default="plans.json", metavar="FILE", help="proposals file to write [plans.json]")
    ap.add_argument("--wait", type=float, nargs="?", const=math.inf, metavar="SEC", help="then wait for the decision file (at most SEC seconds) and act on it")
    ap.add_argument("--act", metavar="FILE", help="act on the decision for this proposals file (no search)")
    args = ap.parse_args()
    if args.act:
        return act(args.act)
    if not args.spacecraft or not args.start:
        ap.error("a spacecraft and --from are needed (or --act FILE)")
    args.start = args.start if "T" in args.start else f"{args.start}T00:00:00"
    args.band = {"s": "S", "x": "X", "ka": "Ka"}[args.band.lower()]
    args.region = [(name, countries.split(",")) for name, countries in (r.split("=", 1) for r in args.region)]
    out = search(args)
    if args.wait is None:
        return 0
    decision, deadline = pathlib.Path(doppio.decision_path(out)), time.monotonic() + args.wait
    print(f"\nwaiting for {decision} ...", flush=True)
    while not (decision.exists() and decision.stat().st_mtime >= out.stat().st_mtime):
        if time.monotonic() > deadline:
            print(f"no decision after {args.wait:.0f} s; later:  {sys.argv[0]} --act {out}")
            return 2
        time.sleep(1.0)
    return act(out)


if __name__ == "__main__":
    sys.exit(main())

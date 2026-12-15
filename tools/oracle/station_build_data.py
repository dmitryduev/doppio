#!/usr/bin/env python3
"""Build the embedded runtime data of doppio-station (crates/doppio-station/data/) from the raw
catalogue files in .notes/downloads and the legacy pypride catalogues. Every output keeps the
native format of its source (so the crate's public parsers read it), trimmed of what is not used.

  itrf2020-u2024_vlbi.ssc, itrf2020-u2024_psd_vlbi.dat   ITRF2020-u2024 (IGN/IERS), verbatim
  ns-codes.txt             IVS network-station codes: code, name, DOMES, CDP (comments dropped)
  antenna-info.txt         IVS antenna-info (Nothnagel), content 2025-10-26, records only
  gravity_deform.txt       IVS gravitational-deformation models v2023-01-24, comments dropped
  rfc_fallback.sta/.vel    RFC 2026c (Petrov) stations that are NOT in ITRF2020, aligned to
                           ITRF2020 with a 14-parameter similarity fitted on the common stations
  rfc_fallback.axof        RFC 2026c axis offsets for antennas that are not in antenna-info
  legacy_fallback.sit/.vel pypride glo.sit/glo.vel rows of stations in neither catalogue
  icrf3sx.txt              ICRF3 S/X: IERS name, ICRF name, RA, Dec, defining flag
  source_aliases.txt       common source names (IVS) -> IERS designation

Run: .venv/bin/python -I tools/oracle/station_build_data.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from station_common import *  # noqa: E402,F403

OUT = CRATE / "data"
OUT.mkdir(exist_ok=True)
SSC = DL / "itrf2020/ITRF2020-u2024_VLBI.SSC.txt"
PSD = DL / "itrf2020/ITRF2020-u2024-psd-vlbi.dat"


def write(name, text):
    (OUT / name).write_text(text)
    print(f"  {name:32s} {len(text.encode()):7d} bytes")


# --- verbatim / trimmed copies --------------------------------------------------------------
write("itrf2020-u2024_vlbi.ssc", SSC.read_text())
write("itrf2020-u2024_psd_vlbi.dat", PSD.read_text())

ns = read_ns_codes()
write(
    "ns-codes.txt",
    "* IVS ns-codes.txt (010717 format), retrieved 2026-11-21; descriptions and comments dropped\n"
    + "".join(f" {c} {n:8s} {d} {cdp}\n" for c, n, d, cdp, _ in ns),
)

ai_lines = [l.rstrip() for l in open(DL / "ivs/antenna-info.txt", encoding="latin-1")]
ai_names = {l.split()[1] for l in ai_lines if l.startswith("ANTENNA_INFO")}
write(
    "antenna-info.txt",
    "\n".join(ai_lines[:3])
    + "\n# A. Nothnagel (2009), J. Geod. 83, 787-792, doi:10.1007/s00190-008-0284-z (CC-BY-4.0); records only\n"
    + "\n".join(l for l in ai_lines if l.startswith("ANTENNA_INFO"))
    + "\n",
)

grav = [l.rstrip() for l in open(DL / "ivs/gravity_deform_model_v2023-01-24.txt", encoding="latin-1")]
write(
    "gravity_deform.txt",
    "# IVS gravitational deformation models, " + grav[0] + " (J. Gipson); comments dropped.\n"
    "# Blocks: NAME NUM_PTS SCALE [EPOCH yyyymmdd yyyymmdd]; rows: elevation_deg value; value*SCALE = ps.\n"
    + "\n".join(" ".join(l.split()[:3] if l[:1].isalpha() else l.split()[:2]) for l in grav[1:] if l.strip() and not l.startswith("#"))
    + "\n",
)

# --- RFC fallback, aligned to ITRF2020 --------------------------------------------------------
frame, epoch, entries = read_ssc(SSC)
psd = read_psd(PSD)
itrf = itrf_names(entries, ns)
itrf_all = set(itrf) | {a for _, al in itrf.values() for a in al}
rfc = read_rfc()
T0 = mjd_ymd(2000, 1, 1)  # RFC position reference date


def rfc_meta(path, tag):
    """-> {name: (max sigma [m or m/yr], sessions used, first year, last year)} from GETPAR lines."""
    out = {}
    for l in open(path):
        if l.startswith(tag):
            f = l.split()
            sg = max(float(f[f.index(k) + 3]) for k in ("X:", "Y:", "Z:")) * 1e-3
            yr = lambda k: float(f[f.index(k) + 1][:4]) + (float(f[f.index(k) + 1][5:7]) - 0.5) / 12 if k in f else None  # noqa: E731
            out[f[1]] = (sg, int(f[f.index("Ses_used:") + 1]) if "Ses_used:" in f else 0, yr("Date_beg:"), yr("Date_end:"))
    return out


meta, meta_v = rfc_meta(DL / "rfc/rfc_2026c.sta", "STA_GCX:"), rfc_meta(DL / "rfc/rfc_2026c.vel", "STA_GVX:")
sig_p, sig_v = {n: m[0] for n, m in meta.items()}, {n: m[0] for n, m in meta_v.items()}


def design(x):
    return np.array([[1, 0, 0, x[0], 0, x[2], -x[1]], [0, 1, 0, x[1], -x[2], 0, x[0]], [0, 0, 1, x[2], x[1], -x[0], 0]], float)


def mjd_year(y):
    return mjd_ymd(2000, 1, 1) + (y - 2000.0) * YEAR_D


def rfc_at(n, y):
    return rfc[n][0] + rfc[n][1] * (y - 2000.0)


def fit14(samples):
    """samples: (name, year). Least squares for d(t) = A(x) (p + pdot (t - 2000)), d = ITRF2020 - RFC."""
    A = np.vstack([np.hstack([design(rfc[n][0]), design(rfc[n][0]) * (y - 2000.0)]) for n, y in samples])
    b = np.concatenate([itrf_position(itrf[n][0], epoch, psd, mjd_year(y)) - rfc_at(n, y) for n, y in samples])
    return np.linalg.lstsq(A, b, rcond=None)[0]


def predict(q, n, y):
    x = rfc[n][0]
    return rfc_at(n, y) + design(x) @ (q[:7] + q[7:] * (y - 2000.0))


def resid(q, n, y):
    return np.linalg.norm(itrf_position(itrf[n][0], epoch, psd, mjd_year(y)) - predict(q, n, y))


# Well-observed common stations with one ITRF solution and no PSD; each contributes the position
# difference at the two ends of its RFC data span, so position and velocity are fitted in mm.
cand = [
    n for n in rfc
    if n in itrf and len(itrf[n][0]["solns"]) == 1 and itrf[n][0]["cdp"] not in psd
    and meta[n][1] >= 30 and meta[n][3] >= 2005.0 and meta[n][3] - meta[n][2] >= 8.0
]
span = {n: (max(meta[n][2], 1990.0), min(meta[n][3], 2026.0)) for n in cand}
keep = list(cand)
for _ in range(50):  # iterative clipping at 3 robust sigma (MAD), floor 5 mm
    q = fit14([(n, y) for n in keep for y in span[n]])
    res = {n: max(resid(q, n, y) for y in span[n]) for n in cand}
    lim = max(3 * 1.4826 * float(np.median([res[n] for n in keep])), 0.005)
    new = [n for n in cand if res[n] < lim]
    if new == keep:
        break
    keep = new
rms = float(np.sqrt(np.mean([resid(q, n, y) ** 2 for n in keep for y in span[n]])))
# leave-one-out prediction error of the kept stations, against the raw (untransformed) difference
# (evaluated at both ends of each station's own data span: no extrapolation)
loo, raw = [], []
for n in keep:
    q1 = fit14([(m, y) for m in keep if m != n for y in span[m]])
    for yr in span[n]:
        loo.append(resid(q1, n, yr))
        raw.append(np.linalg.norm(itrf_position(itrf[n][0], epoch, psd, mjd_year(yr)) - rfc_at(n, yr)))
pp, pv = q[:7], q[7:]
MAS = 4.84813681109536e-9
stats = dict(
    n_candidates=len(cand), n_used=len(keep), rms_mm=rms * 1e3, stations=keep,
    T_mm=(pp[:3] * 1e3).tolist(), D_ppb=pp[3] * 1e9, R_mas=(pp[4:] / MAS).tolist(),
    Tdot_mm_yr=(pv[:3] * 1e3).tolist(), Ddot_ppb_yr=pv[3] * 1e9, Rdot_mas_yr=(pv[4:] / MAS).tolist(),
    loo_median_mm=float(np.median(loo)) * 1e3, loo_p90_mm=float(np.percentile(loo, 90)) * 1e3, loo_max_mm=float(max(loo)) * 1e3,
    raw_median_mm=float(np.median(raw)) * 1e3, raw_p90_mm=float(np.percentile(raw, 90)) * 1e3,
)
print("  RFC -> ITRF2020 similarity:", json.dumps({k: v for k, v in stats.items() if k != "stations"}, indent=1))
(CRATE / "tests/fixtures").mkdir(parents=True, exist_ok=True)
(CRATE / "tests/fixtures/rfc_alignment.json").write_text(json.dumps(stats, indent=1) + "\n")

fallback = sorted(n for n in rfc if n not in itrf_all)
head = (
    "# GETPAR_STA format version 1.1  of 2023.03.11\n"
    f"# Solution ID:      rfc_2026c aligned to {frame} (14-parameter similarity on {len(keep)} stations, rms {rms * 1e3:.1f} mm)\n"
    "# Position reference date: 2000.01.01-00:00:00\n"
    "# L. Petrov, Radio Fundamental Catalogue station solution rfc_2026c (astrogeo.org); only the stations\n"
    f"# absent from {frame}, transformed by tools/oracle/station_build_data.py: X' = X + T + D X + R x X at 2000.0,\n"
    "# V' = V + Tdot + Ddot X + Rdot x X. Units: mm, mm/yr. The sigma repeated on each axis is the largest\n"
    "# of the three RFC formal errors.\n"
)
sta_lines, vel_lines = [], []
for n in fallback:
    x, v = rfc[n]
    x2 = (x + design(x) @ pp) * 1e3
    v2 = (v + design(x) @ pv) * 1e3
    sta_lines.append(f"STA_GCX:  {n:8s}  X: {x2[0]:15.2f} -+ {sig_p[n] * 1e3:10.3f}  Y: {x2[1]:15.2f} -+ {sig_p[n] * 1e3:10.3f}  Z: {x2[2]:15.2f} -+ {sig_p[n] * 1e3:10.3f}")
    vel_lines.append(f"STA_GVX:  {n:8s}  X: {v2[0]:9.2f} -+ {sig_v[n] * 1e3:8.3f}  Y: {v2[1]:9.2f} -+ {sig_v[n] * 1e3:8.3f}  Z: {v2[2]:9.2f} -+ {sig_v[n] * 1e3:8.3f}")
write("rfc_fallback.sta", head + "\n".join(sta_lines) + "\n")
write("rfc_fallback.vel", head.replace("GETPAR_STA", "GETPAR_VEL") + "\n".join(vel_lines) + "\n")

axof = [l.rstrip() for l in open(DL / "rfc/rfc_2026c.axof")]
rows = [l[:56].rstrip() for l in axof if l and not l.startswith("#") and l[10:14] != "GNSS" and l[:8].strip() not in ai_names]
write(
    "rfc_fallback.axof",
    "# STATION DESCRIPTION   Format version of 2023.02.18\n"
    "# L. Petrov, rfc_2026c.axof: antennas that are not in the IVS antenna-info file; plus WSTRBORK (the tied\n"
    "# array of the equatorial WSTRB-nn dishes) and DSS14 (70-m DSN antenna, same design as DSS43/DSS63).\n"
    "# Name    AxTyp Apriori   Adjust    Error   Plate  Diam\n"
    + "\n".join(rows)
    # two rows that are not in rfc_2026c.axof, added here with their reasoning:
    + "\nWSTRBORK  EQUA   4.9500   4.9500            EURA   25.9"  # tied array of the equatorial WSTRB-nn dishes
    + "\nDSS14     AZEL   0.0000   0.0000            NOAM   70.0\n",  # 70-m DSN antenna, same design as DSS43/DSS63
)

# --- third tier: legacy pypride rows -----------------------------------------------------------
have = itrf_all | set(rfc)
THIRD = ["ARECIBO", "ATCAPN5", "CEBREROS", "DAITO", "DSS14", "DWINGELO", "EVPATORI", "HITA32", "JODRELL1", "KALYAZIN",
         "MALARGUE", "NWNORCIA", "PUSHCHIN", "USSURISK", "VLA", "WSTRBORK", "YAMAGU32"]
assert not [n for n in THIRD if n in have]
sit = [l.rstrip() for l in open(LEGACY / "glo.sit", encoding="latin-1")]
vel = [l.rstrip() for l in open(LEGACY / "glo.vel", encoding="latin-1")]
keep = lambda lines: [l for l in lines if not l.startswith("$") and l[4:12].strip() in THIRD]  # noqa: E731
write(
    "legacy_fallback.sit",
    "$$  SIT-MODFILE Format 2001.09.26\n$$  EPOCH 2000.01.01\n"
    "$$  Rows of pypride cats/glo.sit (D. Duev) for stations found neither in ITRF2020 nor in RFC 2026c.\n"
    "$$  Heterogeneous provenance (last column); accuracy cm to m; reference epochs uncertain.\n"
    + "\n".join(keep(sit)) + "\n",
)
write("legacy_fallback.vel", "$$  VEL-MODFILE Format 2001.09.26\n$$  Rows of pypride cats/glo.vel, mm/yr\n" + "\n".join(keep(vel)) + "\n")

# --- aliases (hand-curated: pypride cats/station.names plus common VEX/agency names) -------------
write("station_aliases.txt", """\
# canonical station name, then other names under which it appears in VEX files and schedules
# (pypride cats/station.names, D. Duev 2013; ESA mnemonics). Two-letter IVS codes come from ns-codes.
BR-VLBA   VLBA_BR BR_VLBA
FD-VLBA   VLBA_FD FD_VLBA
HN-VLBA   VLBA_HN HN_VLBA
KP-VLBA   VLBA_KP KP_VLBA
LA-VLBA   VLBA_LA LA_VLBA
MK-VLBA   VLBA_MK MK_VLBA
NL-VLBA   VLBA_NL NL_VLBA
OV-VLBA   VLBA_OV OV_VLBA
PIETOWN   VLBA_PT PT_VLBA PT-VLBA
SC-VLBA   VLBA_SC SC_VLBA
GBT-VLBA  GBT_VLBA VLBA_GBT
HARTRAO   HART
HOBART26  HOB_MK5
# SHANGHAI is the EVN/VEX name of the Sheshan 25-m antenna (not the old Shanghai site of glo.sit)
SESHAN25  SHANGHAI
WARK12M   WARK
ATCA-104  ATCA At
TIDBIN64  DSS43
PUSHCHIN  PUSH
ONSALA85  ONS_DBBC
IRBENE32  IRBENE Ir
# the Miyun 50-m antenna is BEIJING in the RFC (the glo.sit row MIYUN50 is that position, 0.35 m away)
BEIJING   MIYUN50
# NEW_NORCIA: the name of the ESTRACK station kernels (the NAIF name of id 398990)
NWNORCIA  NNO DSS32 NEW_NORCIA
# SCHED's station names of the two AuScope 12-m antennas (stations_RDBE.dat: STATION=KATHERIN with
# DBNAME=KATH12M, STATION=YARRAGAD with DBNAME=YARRA12M), which it writes as the VEX site_name
KATH12M   KATHERIN
YARRA12M  YARRAGAD
# Yamaguchi 32 m: YAMAGU32 in SCHED and VEX files, YAMAGUCH for the IVS (ns-codes, code Ym), in the
# RFC axis offsets and in the VMF3 site list
YAMAGU32  YAMAGUCH Ym
# the 43-m (140 ft) telescope at Green Bank as a tracking station (pypride cats/station.names)
NRAO_140  GBTS
CEBREROS  CEB
MALARGUE  MLG
""")

# --- sources -----------------------------------------------------------------------------------
src, iers = [], set()
for l in open(DL / "icrf3/icrf3sx.txt"):
    if l.startswith("ICRF J"):
        f = l[40:].split()
        iers.add(l[25:33].strip())
        src.append(f"{l[25:33].strip():8s} {l[5:21]} {f[0]} {f[1]} {f[2]} {f[3]:>3s} {f[4]} {f[5]}{' D' if l[35] == 'D' else ''}")
assert len(src) == 4536
write(
    "icrf3sx.txt",
    "# ICRF3 S/X (Charlot et al. 2020, A&A 644, A159), epoch 2015.0: IERS name, ICRF name, RA (h m s), Dec (d ' \"), D = defining\n"
    + "\n".join(src) + "\n",
)
al = []
for l in open(LEGACY / "source.names", encoding="latin-1"):
    if l.startswith("#") or len(l) < 30:
        continue
    ivs, b1950 = l[0:8].strip(), l[22:30].strip()
    if b1950 in iers and ivs != b1950 and ivs not in iers:
        al.append(f"{b1950:8s} {ivs}")
write("source_aliases.txt", "# IERS designation, common (IVS) name; from L. Petrov's SOURCE-NAMES list shipped with pypride\n" + "\n".join(sorted(set(al))) + "\n")

total = sum(p.stat().st_size for p in OUT.iterdir())
print(f"  total {total} bytes in {OUT}")
assert total < 500_000

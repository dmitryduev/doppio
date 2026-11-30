"""Oracle for the typed vgosDB session view and the NGS card reader of doppio-validate.

Reads the committed Intensive (tests/data/20131229-i13363, KOKEE-WETTZELL, 31 obs) with
netCDF4-python through an independent wrapper resolver (validate_common.Session), builds the same
SI quantities the Rust `Session` exposes, parses tests/data/13DEC29XU_N003.ngs by fixed columns,
and writes tests/fixtures/vgosdb_i13363.json.

usage: .venv/bin/python -I tools/oracle/validate_vgosdb.py
"""
import json
import os
import sys

import erfa
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_common import FIXTURES, TEST_DATA, Session, session_dirs  # noqa: E402


def lst(a):
    return np.asarray(a, dtype=float).reshape(-1).tolist()


def epochs(ymdhm, sec):
    out = []
    for (y, mo, d, h, mi), s in zip(ymdhm, sec):
        _, mjd = erfa.cal2jd(int(y), int(mo), int(d))
        out.append([int(mjd), float(int(h) * 3600.0 + int(mi) * 60.0 + s)])
    return out


def erfa_rotation(s, nmax=None):
    """Independent physics check of the reading (transpose, UT1-TAI, polar motion in rad, X/Y/s, time
    tags): TRF->CRF rebuilt with ERFA from the EOP stored next to the matrix (CIO based:
    c2ixys(X, Y, s), era00(UT1), pom00(xp, yp, s')), for the first `nmax` scans. Dates are passed
    two-part (day, fraction): collapsing MJD + fraction into one double costs 1 us = 7e-11 rad."""
    ymdhm, sec = s.var("Scan", "TimeUTC", "YMDHM"), s.var("Scan", "TimeUTC", "Second")
    leap = float(s.var("Session", "LeapSecond", "LeapSecond")[0])
    ut1, pm = s.var("Scan", "ERPApriori", "UT1"), s.var("Scan", "ERPApriori", "PolarMotion")
    nut, rot = s.var("Scan", "NutationNRO", "NutationNRO"), s.var("Scan", "Rot-CF2J2K", "Rot-CF2J2K")
    built = []
    for i in range(len(sec) if nmax is None else min(nmax, len(sec))):
        (mjd, sod), = epochs(ymdhm[i : i + 1], sec[i : i + 1])
        d1, tai = 2400000.5 + mjd, sod + leap
        rc2i = erfa.c2ixys(*nut[i, 0])
        rpom = erfa.pom00(pm[i, 0], pm[i, 1], erfa.sp00(d1, (tai + 32.184) / 86400.0))
        built.append(erfa.c2tcio(rc2i, erfa.era00(d1, (tai + ut1[i]) / 86400.0), rpom).T)
    built = np.array(built)
    worst = np.abs(built - np.transpose(rot[: len(built), 0], (0, 2, 1))).max()
    print("%-16s max |Rot-CF2J2K^T - ERFA(stored EOP)| = %.2e over %d scans" % (os.path.basename(s.dir), worst, len(built)))
    return lst(built)


def vgosdb(d):
    s = Session(d)
    out = {"wrapper": os.path.basename(s.wrapper)}
    nobs = int(s.var("", "Head", "NumObs")[0])
    nscan = int(s.var("", "Head", "NumScan")[0])
    out.update(nobs=nobs, nscan=nscan, name=s.text("", "Head", "Session"), tai_minus_utc=float(s.var("Session", "LeapSecond", "LeapSecond")[0]))
    out["calc_version"] = float(s.text("ObsTheoretical", "DelayTheoretical", "CalcVer").split()[-1])
    out["producer"] = " ".join(s.text("ObsTheoretical", "DelayTheoretical", "Program").split())
    out["ephemeris"] = s.path("Scan", "Ephemeris")[1]
    out["nutation"] = s.path("Scan", "NutationNRO")[1]

    stn = s.text("Apriori", "Station", "AprioriStationList")
    ant = s.text("Apriori", "Antenna", "AntennaStationList")
    src = s.text("Apriori", "Source", "AprioriSourceList")
    xs = s.text("CrossReference", "StationCrossRef", "CrossRefStationList")
    s2s = s.var("CrossReference", "StationCrossRef", "Scan2Station", rows=nscan)
    o2s = s.var("CrossReference", "ObsCrossRef", "Obs2Scan", rows=nobs) - 1
    xsrc = s.text("CrossReference", "SourceCrossRef", "CrossRefSourceList")
    s2src = s.var("CrossReference", "SourceCrossRef", "Scan2Source", rows=nscan) - 1
    bl = np.array(s.text("Observables", "Baseline", "Baseline", rows=nobs)).reshape(nobs, 2)

    # station sign convention: hydrostatic slant delay must come out positive
    dry0 = s.var(stn[0], "Cal-SlantPathTropDry", "Cal-SlantPathTropDry", station=True)[0, 0]
    sign = float(np.sign(dry0))
    out["station_sign"] = sign
    stations = []
    for i, name in enumerate(stn):
        a = ant.index(name)
        row = (s2s[:, xs.index(name)] - 1).tolist()  # -1 = not in scan
        n = sum(r >= 0 for r in row)

        def sv(stem, var, col=None, optional=False, n=n, name=name):
            v = s.var(name, stem, var, station=True, rows=n)
            if v is None:
                assert optional, (name, stem)
                return np.full(n, np.nan)
            return v if col is None else v[:, col]

        st = dict(
            name=name,
            xyz=lst(s.var("Apriori", "Station", "AprioriStationXYZ")[i]),
            axis_type=int(s.var("Apriori", "Antenna", "AntennaAxisType", rows=len(ant))[a]),
            axis_offset=float(s.var("Apriori", "Antenna", "AntennaAxisOffset", rows=len(ant))[a]),
            axis_tilt=lst(s.var("Apriori", "Antenna", "AntennaAxisTilt", rows=len(ant))[a]),
            row=row,
            cable=lst(sv("Cal-Cable", "Cal-Cable", optional=True)),
            temperature=lst(sv("Met", "TempC", optional=True) + 273.15),
            pressure=lst(sv("Met", "AtmPres", optional=True) * 100.0),
            humidity=lst(sv("Met", "RelHum", optional=True)),
        )
        for key, stem, var, k in [
            ("az", "AzEl", "AzTheo", 1.0),
            ("el", "AzEl", "ElTheo", 1.0),
            ("axis_delay", "Cal-AxisOffset", "Cal-AxisOffset", sign),
            ("trop_dry", "Cal-SlantPathTropDry", "Cal-SlantPathTropDry", sign),
            ("trop_wet", "Cal-SlantPathTropWet", "Cal-SlantPathTropWet", sign),
            ("nmf_dry", "Part-ZenithPathTropDry", "Part-ZenithPathTropDry", sign),
            ("nmf_wet", "Part-ZenithPathTropWet", "Part-ZenithPathTropWet", sign),
        ]:
            st[key] = lst(sv(stem, var, 0) * k)
            st[key + "_rate"] = lst(sv(stem, var, 1) * k)
        stations.append(st)
    out["stations"] = stations
    radec = s.var("Apriori", "Source", "AprioriSource2000RaDec")
    out["sources"] = [dict(name=n, ra=float(radec[i, 0]), dec=float(radec[i, 1])) for i, n in enumerate(src)]

    # observations (X band)
    def per_obs(key, which):
        return [stations[stn.index(bl[i, which])][key][s2s[o2s[i], xs.index(bl[i, which])] - 1] for i in range(nobs)]

    iono = s.var("ObsDerived", "Cal-SlantPathIonoGroup", "Cal-SlantPathIonoGroup", band="X", rows=nobs)
    iosig = s.var("ObsDerived", "Cal-SlantPathIonoGroup", "Cal-SlantPathIonoGroupSigma", band="X", rows=nobs)
    out["obs"] = dict(
        epoch=epochs(s.var("Observables", "TimeUTC", "YMDHM"), s.var("Observables", "TimeUTC", "Second")),
        sta1=bl[:, 0].tolist(),
        sta2=bl[:, 1].tolist(),
        src=s.text("Observables", "Source", "Source"),
        delay=lst(s.var("ObsEdit", "GroupDelayFull", "GroupDelayFull", band="X", rows=nobs)),
        delay_sigma=lst(s.var("Observables", "GroupDelay", "GroupDelaySig", band="X", rows=nobs)),
        rate=lst(s.var("Observables", "GroupRate", "GroupRate", band="X", rows=nobs)),
        rate_sigma=lst(s.var("Observables", "GroupRate", "GroupRateSig", band="X", rows=nobs)),
        ambiguity=lst(s.var("Observables", "AmbigSize", "AmbigSize", band="X", rows=nobs)),
        delay_flag=lst(s.var("ObsEdit", "Edit", "DelayFlag", rows=nobs)),
        iono_delay=lst(iono[:, 0]),
        iono_rate=lst(iono[:, 1]),
        iono_delay_sigma=lst(iosig[:, 0]),
        iono_rate_sigma=lst(iosig[:, 1]),
        iono_flag=[0.0] * nobs,  # this session has no Cal-SlantPathIonoGroupDataFlag variable
        cable=[per_obs("cable", 0), per_obs("cable", 1)],
        temperature=[per_obs("temperature", 0), per_obs("temperature", 1)],
        pressure=[per_obs("pressure", 0), per_obs("pressure", 1)],
        humidity=[per_obs("humidity", 0), per_obs("humidity", 1)],
    )
    out["obs_scan"] = o2s.tolist()
    out["group_delay_raw"] = lst(s.var("Observables", "GroupDelay", "GroupDelay", band="X", rows=nobs))
    out["num_ambig"] = lst(s.var("ObsEdit", "NumGroupAmbig", "NumGroupAmbig", band="X", rows=nobs))
    out["snr"] = lst(s.var("Observables", "SNR", "SNR", band="X", rows=nobs))
    out["quality_code"] = s.var("Observables", "QualityCode", "QualityCode", band="X").tobytes().decode()

    # scans
    rot = s.var("Scan", "Rot-CF2J2K", "Rot-CF2J2K", rows=nscan)
    nut = s.var("Scan", "NutationNRO", "NutationNRO", rows=nscan)
    earth = s.var("Scan", "Ephemeris", "EarthXYZ", rows=nscan)
    out["scans"] = dict(
        epoch=epochs(s.var("Scan", "TimeUTC", "YMDHM"), s.var("Scan", "TimeUTC", "Second")),
        source=[xsrc[k] for k in s2src],
        rot_m=lst(np.transpose(rot[:, 0], (0, 2, 1))),  # TRF->CRF = stored block transposed
        rot_dm=lst(np.transpose(rot[:, 1], (0, 2, 1))),
        rot_ddm=lst(np.transpose(rot[:, 2], (0, 2, 1))),
        ut1_minus_tai=lst(s.var("Scan", "ERPApriori", "UT1", rows=nscan)),
        polar_motion=lst(s.var("Scan", "ERPApriori", "PolarMotion", rows=nscan)),
        nut_xys=lst(nut[:, 0]),
        nut_xys_rate=lst(nut[:, 1]),
        earth_pos=lst(earth[:, 0]),
        earth_vel=lst(earth[:, 1]),
        earth_acc=lst(earth[:, 2]),
        sun=lst(s.var("Scan", "Ephemeris", "SunXYZ", rows=nscan)),
        moon=lst(s.var("Scan", "Ephemeris", "MoonXYZ", rows=nscan)),
    )
    # orthonormality of the transposed blocks is the same either way; the physical check that the
    # transpose is the right one: third COLUMN of TRF->CRF ~ (X, Y, 1) of the CIP
    m = np.transpose(rot[:, 0], (0, 2, 1))
    assert np.abs(m[:, 0, 2] - nut[:, 0, 0]).max() < 3e-6 and np.abs(m[:, 1, 2] - nut[:, 0, 1]).max() < 3e-6

    theo = dict(delay=lst(s.var("ObsTheoretical", "DelayTheoretical", "DelayTheoretical")), rate=lst(s.var("ObsTheoretical", "RateTheoretical", "RateTheoretical")))
    for key, stem, var in [
        ("bend", "Cal-Bend", "Cal-Bend"),
        ("earth_tide", "Cal-EarthTide", "Cal-EarthTide"),
        ("pole_tide", "Cal-PoleTide", "Cal-PoleTide"),
        ("bend_sun", "Cal-BendSun", "Cal-BendSun"),
        ("bend_sun_higher", "Cal-BendSunHigher", "Cal-BendSunHigher"),
        ("ocean_load", "Cal-OceanLoad", "Cal-OceanLoad"),
        ("ocean_load_old", "Cal-OceanLoadOld", "Cal-OceanLoadOld"),
        ("ocean_pole_tide_load", "Cal-OceanPoleTideLoad", "Cal-OceanPoleTideLoad"),
        ("hf_wobble", "Cal-HiFreqERP", "Cal-WobOrtho"),
        ("hf_ut1", "Cal-HiFreqERP", "Cal-UT1Ortho"),
        ("libration_wobble", "Cal-HiFreqLibration", "Cal-HiFreqLibrationPM"),
        ("libration_ut1", "Cal-HiFreqLibration", "Cal-HiFreqLibrationUT1"),
        ("wobble_x", "Cal-Wobble", "Cal-Xwobble"),
        ("wobble_y", "Cal-Wobble", "Cal-Ywobble"),
        ("pole_tide_old_restore", "Cal-PoleTideOldRestore", "Cal-PoleTideOldRestore"),
        ("tilt_remover", "Cal-TiltRemover", "Cal-TiltRemover"),
    ]:
        v = s.var("ObsCalTheo", stem, var, rows=nobs)
        theo[key] = lst(v[:, 0])
        theo[key + "_rate"] = lst(v[:, 1])
    fr = s.var("Solve", "FractC", "FractC", rows=nobs)
    theo["coord_time"] = [[e[0], float(f * 86400.0)] for e, f in zip(out["obs"]["epoch"], fr)]
    out["theo"] = theo
    pxyz = s.var("ObsPart", "Part-XYZ", "Part-XYZ", rows=nobs)
    prd = s.var("ObsPart", "Part-RaDec", "Part-RaDec", rows=nobs)
    out["partials"] = dict(site_delay=lst(pxyz[:, 0]), site_rate=lst(pxyz[:, 1]), radec_delay=lst(prd[:, 0]), radec_rate=lst(prd[:, 1]))
    ui, wi = s.var("Solve", "CalcERP", "UT1ArrayInfo"), s.var("Solve", "CalcERP", "WobArrayInfo")
    mas = np.pi / 180 / 3600 / 1000
    out["erp_table"] = dict(
        ut1_start_mjd=float(ui[0] - 2400000.5),
        ut1_step=float(ui[1] * 86400),
        ut1_minus_tai=lst(-s.var("Solve", "CalcERP", "UT1Values")),
        wobble_start_mjd=float(wi[0] - 2400000.5),
        wobble_step=float(wi[1] * 86400),
        wobble=lst(s.var("Solve", "CalcERP", "WobValues") * mas),
    )
    return out


def ngs(path):
    """NGS card file by fixed columns (1-based columns of the 1983 spec -> 0-based slices)."""
    lines = [ln.rstrip("\n").ljust(80) for ln in open(path, encoding="latin-1")]
    fl = lambda t: float(t.replace("D", "E")) if t.strip() else float("nan")  # noqa: E731
    i = 2
    sites, sources = [], []
    while not lines[i].startswith("$END"):
        ln = lines[i]
        sites.append(dict(name=ln[0:8].strip(), xyz=[fl(ln[10:25]), fl(ln[25:40]), fl(ln[40:55])], axis=ln[56:60], offset=fl(ln[60:70])))
        i += 1
    i += 1
    while not lines[i].startswith("$END"):
        ln = lines[i]
        ra = (int(ln[10:12]) + int(ln[13:15]) / 60.0 + fl(ln[16:28]) / 3600.0) * 15.0
        de = int(ln[30:32]) + int(ln[33:35]) / 60.0 + fl(ln[36:48]) / 3600.0
        sources.append(dict(name=ln[0:8].strip(), ra=float(np.deg2rad(ra)), dec=float(np.deg2rad(-de if ln[29] == "-" else de))))
        i += 1
    aux = lines[i + 1]
    i += 3
    obs = {k: [] for k in "epoch sta1 sta2 src delay delay_sigma rate rate_sigma delay_flag iono_delay iono_delay_sigma iono_rate iono_rate_sigma iono_flag cable1 cable2 t1 t2 p1 p2 h1 h2 sigma_mod rate_sigma_mod".split()}
    for ln in lines[i:]:
        card = ln[78:80]
        if card == "01":
            _, mjd = erfa.cal2jd(int(ln[29:33]), int(ln[34:36]), int(ln[37:39]))
            obs["epoch"].append([int(mjd), int(ln[40:42]) * 3600.0 + int(ln[43:45]) * 60.0 + fl(ln[46:60])])
            obs["sta1"].append(ln[0:8].strip())
            obs["sta2"].append(ln[10:18].strip())
            obs["src"].append(ln[20:28].strip())
        elif card == "02":
            obs["delay"].append(fl(ln[0:20]) / 1e9)
            obs["delay_sigma"].append(fl(ln[20:30]) / 1e9)
            obs["rate"].append(fl(ln[30:50]) / 1e12)
            obs["rate_sigma"].append(fl(ln[50:60]) / 1e12)
            obs["delay_flag"].append(float(int(ln[60:62])))
        elif card == "05":
            obs["cable1"].append(fl(ln[0:10]) / 1e9)
            obs["cable2"].append(fl(ln[10:20]) / 1e9)
        elif card == "06":
            obs["t1"].append(fl(ln[0:10]) + 273.15)
            obs["t2"].append(fl(ln[10:20]) + 273.15)
            obs["p1"].append(fl(ln[20:30]) * 100.0)
            obs["p2"].append(fl(ln[30:40]) * 100.0)
            obs["h1"].append(fl(ln[40:50]) / 100.0)
            obs["h2"].append(fl(ln[50:60]) / 100.0)
        elif card == "08":
            obs["iono_delay"].append(fl(ln[0:20]) / 1e9)
            obs["iono_delay_sigma"].append(fl(ln[20:30]) / 1e9)
            obs["iono_rate"].append(fl(ln[30:50]) / 1e12)
            obs["iono_rate_sigma"].append(fl(ln[50:60]) / 1e12)
            obs["iono_flag"].append(float(int(ln[61:63])))
        elif card == "09":
            obs["sigma_mod"].append(fl(ln[20:30]) / 1e9)
            obs["rate_sigma_mod"].append(fl(ln[50:60]) / 1e12)
    n = len(obs["epoch"])
    assert all(len(v) == n for v in obs.values()), {k: len(v) for k, v in obs.items()}
    return dict(title=lines[0].strip(), sites=sites, sources=sources, ref_freq=fl(aux[0:20]) * 1e6, delay_type=aux[31:33], rate_type=aux[34:36], obs=obs)


def main():
    committed = os.path.join(TEST_DATA, "20131229-i13363")
    out = dict(vgosdb=vgosdb(committed), ngs=ngs(os.path.join(TEST_DATA, "13DEC29XU_N003.ngs")))
    # ERFA rotation matrices: every scan of the committed session, the first 20 of each downloaded one
    out["erfa_rot"] = {"committed": erfa_rotation(Session(committed))}
    for d in session_dirs():
        out["erfa_rot"][os.path.basename(d)] = erfa_rotation(Session(d), 20)
    path = os.path.join(FIXTURES, "vgosdb_i13363.json")
    json.dump(out, open(path, "w"), separators=(",", ":"), allow_nan=False)
    print(path, os.path.getsize(path), "bytes; nobs", out["vgosdb"]["nobs"], "ngs obs", len(out["ngs"]["obs"]["epoch"]))


if __name__ == "__main__":
    main()

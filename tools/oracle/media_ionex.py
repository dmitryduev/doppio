#!/usr/bin/env python3
"""Oracle for the IONEX / ionosphere code of doppio-media -> crates/doppio-media/tests/fixtures/ionex.json

    .venv/bin/python -I tools/oracle/media_ionex.py

An independent implementation written from the IONEX 1.0 specification (Schaer, Gurtner & Feltens
1998, https://files.igs.org/pub/data/format/ionex1.pdf), run on the two real CODE files in
crates/doppio-media/tests/data. It shares no code and no algorithmic shortcut with the Rust crate:

* parser: column slicing with numpy;
* space: scipy.interpolate.RegularGridInterpolator (linear) on the map with ascending latitude;
* time: the specification's eq. for rotated maps, lon'_i = lon + (t - T_i) * 360 deg / day, linear blend;
* pierce point: SPHERICAL TRIGONOMETRY from the station's geocentric radius, geocentric latitude,
  geocentric zenith angle z and geocentric azimuth A of the ray (station position from erfa.gd2gc on
  GRS80):  sin z' = r / (R + H) sin z,  psi = z - z',
           lat_ipp = asin(sin lat cos psi + cos lat sin psi cos A),
           lon_ipp = lon + atan2(sin psi sin A, cos lat cos psi - sin lat sin psi cos A),
           STEC = VTEC / cos z'.
  (The Rust code intersects the ray with the shell by solving the quadratic in Cartesian coordinates.)

Also emitted: an emulation of the legacy pypride `ion_igs` geometry (vintlib.py:15421-15555) as coded
(unwrapped longitude, division by sin(lat), no map rotation), with bilinear instead of the legacy
bicubic-spline interpolation and the out-of-range longitude clamped to the map edge as scipy's
interp2d did, for the "tracks" of a source at the position of Mars on 2013-12-28 (GR035).
"""
import gzip
import json
import math
import subprocess
from pathlib import Path

import erfa
import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates/doppio-media/tests/data"
OUT = ROOT / "crates/doppio-media/tests/fixtures/ionex.json"


class Ionex:
    def __init__(self, text: str):
        L = text.splitlines()
        hdr = {}
        k = 0
        while "END OF HEADER" not in L[k]:
            hdr.setdefault(L[k][60:].strip(), L[k][:60])
            k += 1
        self.exp = int(hdr.get("EXPONENT", "-1").split()[0])
        self.R = float(hdr["BASE RADIUS"].split()[0])  # km
        h1, h2, _ = (float(hdr["HGT1 / HGT2 / DHGT"][2 + 6 * i : 8 + 6 * i]) for i in range(3))
        assert h1 == h2
        self.H = h1  # km
        lat1, lat2, dlat = (float(hdr["LAT1 / LAT2 / DLAT"][2 + 6 * i : 8 + 6 * i]) for i in range(3))
        lon1, lon2, dlon = (float(hdr["LON1 / LON2 / DLON"][2 + 6 * i : 8 + 6 * i]) for i in range(3))
        self.lat = lat1 + dlat * np.arange(round((lat2 - lat1) / dlat) + 1)  # deg, as in the file (descending)
        self.lon = lon1 + dlon * np.arange(round((lon2 - lon1) / dlon) + 1)
        nlon, nrow = len(self.lon), -(-len(self.lon) // 16)
        self.t, maps = [], []
        exp = self.exp
        while k < len(L):
            if L[k][60:].strip() == "START OF TEC MAP":
                m = np.full((len(self.lat), nlon), np.nan)
                k += 1
                while L[k][60:].strip() != "END OF TEC MAP":
                    lab = L[k][60:].strip()
                    if lab == "EPOCH OF CURRENT MAP":
                        y, mo, d, hh, mi, ss = (int(x) for x in L[k][:36].split())
                        self.t.append((y, mo, d, hh * 3600 + mi * 60 + ss))
                    elif lab == "EXPONENT":
                        exp = int(L[k][:6])
                    elif lab == "LAT/LON1/LON2/DLON/H":
                        j = round((float(L[k][2:8]) - lat1) / dlat)
                        vals = "".join(x.ljust(80) for x in L[k + 1 : k + 1 + nrow])
                        row = np.array([int(vals[5 * i : 5 * i + 5]) for i in range(nlon)], dtype=float)
                        row[row == 9999] = np.nan
                        m[j] = row * 10.0**exp
                        k += nrow
                    k += 1
                maps.append(m)
            k += 1
        self.maps = np.array(maps)  # TECU
        d0 = erfa.cal2jd(*self.t[0][:3])[1]
        self.sec = np.array([(erfa.cal2jd(*e[:3])[1] - d0) * 86400.0 + e[3] for e in self.t])
        # ascending-latitude interpolators
        self.f = [RegularGridInterpolator((self.lat[::-1], self.lon), m[::-1], method="linear") for m in self.maps]

    def seconds(self, ymd, sod):
        return (erfa.cal2jd(*ymd)[1] - erfa.cal2jd(*self.t[0][:3])[1]) * 86400.0 + sod

    def bilinear(self, i, lat, lon, wrap=True):
        lat = min(max(lat, self.lat.min()), self.lat.max())  # polar cap: nearest row
        if wrap:
            lon = (lon - self.lon[0]) % 360.0 + self.lon[0]
        else:
            lon = min(max(lon, self.lon[0]), self.lon[-1])  # scipy interp2d(fill_value=None) behaviour
        return float(self.f[i]([lat, lon])[0])

    def vtec(self, lat, lon, t, rotate=True, wrap=True):
        """lat, lon in deg; t seconds after the first map; TECU."""
        assert self.sec[0] <= t <= self.sec[-1]
        i = min(max(int(np.searchsorted(self.sec, t, side="right")) - 1, 0), len(self.sec) - 2)
        t0, t1 = self.sec[i], self.sec[i + 1]
        r = 360.0 / 86400.0 if rotate else 0.0
        e0 = self.bilinear(i, lat, lon + r * (t - t0), wrap)
        e1 = self.bilinear(i + 1, lat, lon + r * (t - t1), wrap)
        return ((t1 - t) * e0 + (t - t0) * e1) / (t1 - t0)


def los_ecef(lat, lon, az, el):
    """Unit vector of (az, el) given w.r.t. the geodetic horizon at geodetic (lat, lon) [rad]."""
    e = np.array([-math.sin(lon), math.cos(lon), 0.0])
    n = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    u = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    return math.cos(el) * math.sin(az) * e + math.cos(el) * math.cos(az) * n + math.sin(el) * u


def pierce(ion, lat, lon, h, az, el):
    """Spherical-trigonometry pierce point; returns (lat_ipp, lon_ipp) [deg], mapping factor."""
    xyz = erfa.gd2gc(2, lon, lat, h)  # GRS80
    r = float(np.linalg.norm(xyz))
    latc, lonc = math.asin(xyz[2] / r), math.atan2(xyz[1], xyz[0])
    u = los_ecef(lat, lon, az, el)
    rhat = xyz / r
    nc = np.array([-math.sin(latc) * math.cos(lonc), -math.sin(latc) * math.sin(lonc), math.cos(latc)])
    ec = np.array([-math.sin(lonc), math.cos(lonc), 0.0])
    z = math.acos(float(u @ rhat))
    A = math.atan2(float(u @ ec), float(u @ nc))
    zp = math.asin(r / ((ion.R + ion.H) * 1e3) * math.sin(z))
    psi = z - zp
    lat_ipp = math.asin(math.sin(latc) * math.cos(psi) + math.cos(latc) * math.sin(psi) * math.cos(A))
    dlon = math.atan2(math.sin(psi) * math.sin(A), math.cos(latc) * math.cos(psi) - math.sin(latc) * math.sin(psi) * math.cos(A))
    lon_ipp = (math.degrees(lonc + dlon) + 180.0) % 360.0 - 180.0
    return math.degrees(lat_ipp), lon_ipp, 1.0 / math.cos(zp)


def legacy(ion, lat, lon, h, az, el, t):
    """Legacy pypride ion_igs as coded (see module docstring). Returns STEC [TECU] or None (asin domain)."""
    xyz = erfa.gd2gc(2, lon, lat, h)
    lat_gcen = math.atan2(xyz[2], math.hypot(xyz[0], xyz[1]))
    lon_gcen = math.atan2(xyz[1], xyz[0]) % (2 * math.pi)
    H, RE = ion.H * 1e3, ion.R * 1e3
    a, f = 6378137.0, 1.0 / 298.2572235630
    b = a * (1.0 - f)
    ec = math.sqrt((a * a - b * b) / (a * a))
    beta = math.asin(math.cos(el) / (1 + H / RE))
    r_oscul = a * math.sqrt(1.0 - ec**2) / (1.0 - (ec * math.sin(lat)) ** 2)
    z = math.pi / 2 - el
    dz = z - math.asin(r_oscul / (RE + H) * math.sin(z))
    arg = math.sin(dz) * math.sin(az) / math.sin(lat_gcen)
    if abs(arg) > 1:
        return None
    lon_ipp = math.degrees(lon_gcen + math.asin(arg))
    lat_ipp = math.degrees(math.asin(math.sin(lat_gcen) * math.cos(dz) + math.cos(lat_gcen) * math.sin(dz) * math.cos(az)))
    return ion.vtec(lat_ipp, lon_ipp, t, rotate=False, wrap=False) / math.cos(beta)


def azel(lat, lon, ra, dec, jd_ut):
    """Direction of a fixed (ra, dec) from geodetic (lat, lon): az from north through east, el [rad]."""
    ha = erfa.gmst06(jd_ut, 0.0, jd_ut, 0.0) + lon - ra
    az, el = erfa.hd2ae(ha, dec, lat)
    return az, el


def main() -> None:
    rng = np.random.default_rng(20261121)
    files = {
        "CODG3620.13I.Z": subprocess.run(["gzip", "-dc", str(DATA / "CODG3620.13I.Z")], capture_output=True, check=True).stdout.decode("ascii"),
        "COD0OPSFIN_20263000000_01D_01H_GIM.INX.gz": gzip.decompress((DATA / "COD0OPSFIN_20263000000_01D_01H_GIM.INX.gz").read_bytes()).decode("ascii"),
    }
    out = {"_meta": {"generator": "tools/oracle/media_ionex.py", "units": "angles in rad, heights in m, TEC in TECU, t = UT seconds after the first map"}, "files": {}}
    for name, text in files.items():
        ion = Ionex(text)
        span = float(ion.sec[-1])
        block = {
            "n_maps": len(ion.sec), "interval_s": float(ion.sec[1] - ion.sec[0]), "first_epoch": list(ion.t[0]),
            "nlat": len(ion.lat), "nlon": len(ion.lon), "base_radius_m": ion.R * 1e3, "height_m": ion.H * 1e3,
            "sum_tecu": float(np.nansum(ion.maps)), "max_tecu": float(np.nanmax(ion.maps)), "n_missing": int(np.isnan(ion.maps).sum()),
        }  # fmt: skip
        # vertical TEC at random points: nodes, epochs of maps, polar caps, wrapped longitudes
        vt = []
        for k in range(60):
            lat = rng.uniform(-87.5, 87.5) if k % 10 else rng.choice([88.9, -89.3, 87.5, -87.5, 0.0])
            lon = rng.uniform(-360.0, 360.0) if k % 7 else rng.choice([-180.0, 180.0, 0.0, 177.5, 182.5])
            t = rng.uniform(0.0, span) if k % 5 else float(rng.choice(ion.sec))
            vt.append({"lat": math.radians(lat), "lon": math.radians(lon), "t": t, "vtec": ion.vtec(lat, lon, t)})
        block["vtec"] = vt
        # slant TEC for random sites and directions (both hemispheres, all longitudes)
        st = []
        for k in range(60):
            lat, lon = math.asin(rng.uniform(-0.985, 0.985)), rng.uniform(-math.pi, math.pi)
            h, az, el = rng.uniform(0.0, 4000.0), rng.uniform(0.0, 2 * math.pi), math.radians(rng.uniform(3.0, 90.0))
            t = rng.uniform(0.0, span)
            la, lo, m = pierce(ion, lat, lon, h, az, el)
            v = ion.vtec(la, lo, t)
            # CODE's modified single-layer mapping (Schaer 1999): R = 6371 km, H = 506.7 km, alpha = 0.9782
            mslm = 1.0 / math.cos(math.asin(6371.0 / (6371.0 + 506.7) * math.sin(0.9782 * (math.pi / 2 - el))))
            st.append({"lat": lat, "lon": lon, "h": h, "az": az, "el": el, "t": t,
                       "ipp_lat": math.radians(la), "ipp_lon": math.radians(lo), "mapping": m, "vtec": v, "stec": v * m,
                       "mapping_mslm": mslm, "stec_mslm": v * mslm})  # fmt: skip
        block["stec"] = st
        out["files"][name] = block

    # tracks of a source at the position of Mars on the GR035 day, every 10 min, el > 10 deg
    ion = Ionex(files["CODG3620.13I.Z"])
    ra, dec = math.radians(190.97), math.radians(-2.3)
    jd0 = sum(erfa.cal2jd(2013, 12, 28))
    stations = [  # name, geodetic lat, lon [deg], h [m] (TU Wien vlbi.ell / VLBA)
        ("ONSALA60", 57.3958, 11.9264, 59.3), ("BADARY", 51.7703, 102.2339, 821.6), ("YEBES40M", 40.5247, -3.0886, 988.9),
        ("DSS14", 35.4259, -116.8895, 1001.4), ("SC-VLBA", 17.7566, -64.5836, -15.0), ("HARTRAO", -25.8897, 27.6854, 1415.7),
        ("HOBART26", -42.8036, 147.4405, 65.1), ("NWNORCIA", -31.0482, 116.1915, 252.2),
    ]  # fmt: skip
    tracks = []
    for name, la, lo, h in stations:
        lat, lon = math.radians(la), math.radians(lo)
        rows = []
        for t in np.arange(0.0, 86400.0 + 1, 600.0):
            az, el = azel(lat, lon, ra, dec, jd0 + t / 86400.0)
            if el < math.radians(10.0):
                continue
            ila, ilo, m = pierce(ion, lat, lon, h, az, el)
            lg = legacy(ion, lat, lon, h, az, el, t)
            rows.append([float(t), float(az), float(el), ion.vtec(ila, ilo, t) * m, ion.vtec(ila, ilo, t, rotate=False) * m, lg])
        tracks.append({"station": name, "lat": lat, "lon": lon, "h": h, "columns": ["t", "az", "el", "stec", "stec_no_rotation", "stec_legacy"], "rows": rows})
    out["tracks"] = tracks

    # d(STEC)/dt along the same tracks from a +-30 s difference of this implementation, with the
    # direction rates formed the same way (the Rust code differentiates its own model over +-1 s)
    rates = []
    for name, la, lo, h in stations:
        lat, lon = math.radians(la), math.radians(lo)
        for _ in range(6):
            while True:
                t = rng.uniform(60.0, 86340.0)
                if azel(lat, lon, ra, dec, jd0 + t / 86400.0)[1] > math.radians(12.0):
                    break
            d = []
            for dt in (-30.0, 0.0, 30.0):
                az, el = azel(lat, lon, ra, dec, jd0 + (t + dt) / 86400.0)
                ila, ilo, m = pierce(ion, lat, lon, h, az, el)
                d.append((az, el, ion.vtec(ila, ilo, t + dt) * m))
            daz = (d[2][0] - d[0][0] + math.pi) % (2 * math.pi) - math.pi
            rates.append({"station": name, "lat": lat, "lon": lon, "h": h, "t": t, "az": d[1][0], "el": d[1][1],
                          "az_rate": daz / 60.0, "el_rate": (d[2][1] - d[0][1]) / 60.0, "stec": d[1][2], "stec_rate": (d[2][2] - d[0][2]) / 60.0})  # fmt: skip
    out["rates"] = rates

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=None, separators=(",", ":")).replace('},{"', '},\n{"').replace("],[", "],\n[") + "\n")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")
    for tr in tracks:
        r = np.array([[x if x is not None else np.nan for x in row] for row in tr["rows"]], dtype=float)
        d = r[:, 5] - r[:, 3]
        print(f"  {tr['station']:9s} n={len(r):3d} mean STEC {np.mean(r[:, 3]):6.1f}  legacy-correct rms {np.sqrt(np.nanmean(d**2)):6.2f} max {np.nanmax(np.abs(d)):6.2f} TECU"
              f"  no-rotation rms {np.sqrt(np.mean((r[:, 4] - r[:, 3]) ** 2)):5.2f} TECU  legacy NaN {int(np.isnan(r[:, 5]).sum())}")  # fmt: skip


if __name__ == "__main__":
    main()

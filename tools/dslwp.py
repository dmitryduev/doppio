#!/usr/bin/env python3
"""Replay one 435.4 MHz DSLWP-B telemetry packet. See docs/DSLWP.md."""

import argparse
import json
import struct
import subprocess
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import GCRS, ITRS, CartesianDifferential, CartesianRepresentation
from astropy.time import Time
from astropy.utils import iers
from fetch_dslwp import ORBIT_SHA, ORBIT_SIZE, PACKETS
from n24l2 import verify

# ITRS meters from the WGS84 geodetic coordinates in the observers' GMAT script.
SITES = {
    "Dw": ("dwingeloo", [3839332.951, 430390.282, 5057946.473]),
    "Sh": ("shahe", [-2158760.014, 4381397.917, 4088008.373]),
}
RF = 435400000


def orbit(source, dest):
    verify(source, ORBIT_SIZE, ORBIT_SHA)
    table = np.loadtxt(source)
    times = Time(table[:, 0], format="unix", scale="utc")
    fixed = CartesianRepresentation(
        table[:, 1:4].T * u.km,
        differentials=CartesianDifferential(table[:, 4:7].T * u.km / u.s),
    )
    # Transform position and velocity together, including Earth rotation.
    iers.conf.auto_download = False
    inertial = ITRS(fixed, obstime=times).transform_to(GCRS(obstime=times))
    states = np.column_stack(
        (inertial.cartesian.xyz.to_value(u.km).T, inertial.velocity.d_xyz.to_value(u.km / u.s).T)
    )
    with dest.open("w") as stream:
        stream.write(f"""CCSDS_OEM_VERS = 2.0
CREATION_DATE = {Time.now().utc.isot}
ORIGINATOR = doppio DSLWP-B replay
META_START
OBJECT_NAME = DSLWP-B
OBJECT_ID = 2018-045C
CENTER_NAME = EARTH
REF_FRAME = GCRF
TIME_SYSTEM = UTC
START_TIME = {times[0].isot}
STOP_TIME = {times[-1].isot}
INTERPOLATION = HERMITE
INTERPOLATION_DEGREE = 7
META_STOP
""")
        for epoch, state in zip(times.isot, states):
            print(epoch, *state, file=stream)


def vdif(source, dest, station, packet):
    verify(source, 6400000, packet.iq_sha)
    iq = np.fromfile(source, dtype="<c8")
    # Advance to the next UTC second including the sub-sample remainder.
    # Shift the analytic spectrum to 0..40 kHz before taking its real part
    # at 80 kSa/s. The carrier phase origin is common at that second.
    advance = (1 - packet.fraction) * 40000
    bins = np.fft.fft(iq) * np.exp(2j * np.pi * np.fft.fftfreq(len(iq)) * (advance % 1))
    real = np.fft.ifft(np.fft.fftshift(bins), n=2 * len(iq)).real
    start = 2 * int(advance)
    samples = real[start : start + 19 * 80000] * (-1) ** int(advance)
    threshold = 0.98 * samples.std()
    codes = np.digitize(samples, [-threshold, 0, threshold])
    frames = (codes.reshape(-1, 4) @ [1, 4, 16, 64]).astype("u1").reshape(-1, 1000)
    # VDIF epoch 36, day 161, 04:49:55 UTC. One thread, 20 frames/s.
    second = 160 * 86400 + 4 * 3600 + 49 * 60 + 55
    code = int.from_bytes(station.encode("ascii"), "big")
    with dest.open("wb") as stream:
        for i, frame in enumerate(frames):
            stream.write(
                struct.pack("<8I", second + i // 20, 36 << 24 | i % 20, 129, 1 << 26 | code, 0, 0, 0, 0)
            )
            stream.write(frame)


def prepare(raw, out):
    out.mkdir(parents=True)
    orbit(raw / "hit9.txt", out / "dslwp.oem")
    cfg = f"""[[spacecraft]]
name = "dslwp"
oem = {json.dumps(str((out / "dslwp.oem").resolve()), ensure_ascii=False)}
[media]
troposphere = "gpt3"
ionosphere = "off"
"""
    # Synthetic transport schedule. The fixed direction for the plane-wave
    # control is the geocentric HIT direction at 04:50:02 UTC.
    vex = """VEX_rev = 1.5;
$EXPER;def DSLWP;exper_name=DSLWP;enddef;
$MODE;def M;ref $FREQ=F:Dw:Sh;ref $THREADS=T:Dw:Sh;enddef;
$THREADS;def T;thread=0:0:1:0.160:1:2:::1000;channel=&CH01:0:0;enddef;
$ANTENNA;def A;axis_type=az:el;axis_offset=0 m;enddef;
$SCHED;scan N;start=2018y161d04h49m55s;mode=M;source=DSLWP;
station=Dw:0 sec:19 sec;station=Sh:0 sec:19 sec;endscan;
$FREQ;def F;sample_rate=80000 s/sec;chan_def=:435.38 MHz:U:40 kHz:&CH01:&BBC1;enddef;
$SOURCE;def DSLWP;source_name=DSLWP;ra=01h58m22.486114s;dec=+05d34'29.248871";ref_coord_frame=J2000;enddef;
$STATION;
"""
    sites = "$SITE;\n"
    for code, (name, xyz) in SITES.items():
        vdif(raw / f"{name}.cf32", out / f"{code}.vdif", code, PACKETS[name])
        cfg += f'[[stations.override]]\nname = "IQ{code}"\nposition = {xyz}\n'
        vex += f"def {code};ref $SITE=IQ{code};ref $ANTENNA=A;enddef;\n"
        sites += f"def IQ{code};site_ID={code};site_name=IQ{code};site_position={xyz[0]} m:{xyz[1]} m:{xyz[2]} m;enddef;\n"
    (out / "dslwp.toml").write_text(cfg)
    (out / "dslwp.vix").write_text(vex + sites)


def raw_doppler(raw):
    # Blind check over the entire 40 kHz. No orbit, frequency window or
    # conversion to real two-bit voltages. Align only by recorded UTC.
    aligned = []
    for name in ("dwingeloo", "shahe"):
        samples = np.fromfile(raw / f"{name}.cf32", "<c8").astype(np.complex128)
        advance = (2 - PACKETS[name].fraction) * 40000
        shift = np.exp(2j * np.pi * np.fft.fftfreq(len(samples)) * advance)
        aligned.append(np.fft.ifft(np.fft.fft(samples) * shift)[: 15 * 40000])
    product = aligned[0] * aligned[1].conj()
    amp = abs(np.fft.fft(product, n=4 * len(product)))
    k = int(amp.argmax())
    left, peak, right = amp[k - 1], amp[k], amp[(k + 1) % len(amp)]
    offset = 0.5 * (right - left) / (2 * peak - left - right)
    if k >= len(amp) // 2:
        k -= len(amp)
    return float((k + offset) * 40000 / len(amp))


def measure(path):
    doc = json.loads(path.read_text())
    rows = doc["integrations"]
    vis = np.array([row["baselines"][0]["spectrum"] for row in rows]) @ [1, 1j]
    hz = doc["edge_hz"] - RF + np.arange(vis.shape[1]) * doc["bandwidth_hz"] / doc["channels"]
    # GMSK packet. Sum a fixed passband, then search the whole unaliased
    # residual fringe-rate interval on the same grid for all three runs.
    z = vis[:, abs(hz) <= 250].sum(axis=1)
    rates = np.fft.fftfreq(10000, d=rows[0]["seconds"])
    power = abs(np.fft.fft(z, n=len(rates)))
    k = power.argmax()
    mid = rows[len(rows) // 2]
    d, s = mid["delay_rates_s_s"]
    return {
        "model_hz": RF * (s - d),
        "residual_hz": float(rates[k]),
        "mean_peak_amplitude": float(power[k] / len(z)),
        "phase_coherence": float(power[k] / abs(z).sum()),
    }


# The public packet gives 19.1. Peaks of noise alone differ by tens of percent,
# so a bare comparison passed a few percent of noise-only replays.
MARGIN = 5.0


def verdict(results):
    """Why the replay fails, or None."""
    if not abs(results["raw_iq_hz"] - results["fx_hz"]) <= 1 / 15:
        return "FX and raw IQ differ by more than one 15-second Fourier bin"
    near = results["near"]["mean_peak_amplitude"]
    if not all(near >= MARGIN * results[c]["mean_peak_amplitude"] for c in ("far", "shift")):
        return f"near-field peak is below {MARGIN:g} times a control"
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="directory from fetch_dslwp.py")
    parser.add_argument("out", type=Path, help="new directory for converted inputs and reports")
    parser.add_argument("--doppio", default="doppio")
    args = parser.parse_args()
    raw, out = args.raw, args.out
    prepare(raw, out)
    command = [
        args.doppio,
        "correlate",
        "fx",
        str(out / "dslwp.vix"),
        "-c",
        str(out / "dslwp.toml"),
        "--scan",
        "N",
        "--start",
        "2018-06-10T04:49:56",
        "--seconds",
        "1",
        "--integrations",
        "15",
        "--input",
        f"Dw={out / 'Dw.vdif'}",
        "--input",
        f"Sh={out / 'Sh.vdif'}",
        "--near-field",
        "dslwp",
        "--channels",
        "1024",
    ]
    results = {}
    for name, options in [("near", []), ("far", ["--far-field"]), ("shift", ["--shift", "Sh=1"])]:
        report = out / f"{name}.json"
        subprocess.run([*command, *options, "-o", str(report)], check=True)
        results[name] = measure(report)
    results["raw_iq_hz"] = raw_doppler(raw)
    near = results["near"]
    results["fx_hz"] = near["model_hz"] + near["residual_hz"]
    summary = json.dumps(results, indent=2, allow_nan=False)
    (out / "summary.json").write_text(summary + "\n")
    print(summary)
    if reason := verdict(results):
        raise SystemExit(reason)


if __name__ == "__main__":
    main()

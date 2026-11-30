"""Oracle for the pure-Rust netCDF-3 reader (crates/doppio-validate/src/netcdf.rs), using netCDF4-python.

Writes
  tests/data/synthetic_{cdf1,cdf2,single_record}.nc   small files exercising what vgosDB never uses
                                                      (CDF-2, record variables, byte/float, global attrs)
  tests/fixtures/netcdf_synthetic.json                their full content
  tests/fixtures/netcdf_digests.json                  per-file digest of every variable of every
                                                      downloaded vgosDB session (bit patterns)

Digest (mirrored in tests/netcdf.rs): each value becomes a u64 word (f64/f32 bit pattern, sign-extended
integer, or char byte); data digest = sum_i (2i+1)*w_i mod 2^64; variable hash = polynomial hash (FNV
prime) over name bytes, shape, type code, REPEAT attribute (if any) and data digest; file digest = sum
of variable hashes mod 2^64.

usage: .venv/bin/python -I tools/oracle/validate_netcdf.py
"""
import json
import os
import sys

import netCDF4
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_common import FIXTURES, TEST_DATA, session_dirs  # noqa: E402

MASK = (1 << 64) - 1
P = 1099511628211
TYPECODE = {"i1": 1, "S1": 2, "i2": 3, "i4": 4, "f4": 5, "f8": 6}


def words(a):
    a = np.asarray(a)
    k = a.dtype.kind + str(a.dtype.itemsize)
    if k == "S1":
        return np.frombuffer(a.tobytes(), dtype=np.uint8).astype(np.uint64)
    if k == "f8":
        return np.ascontiguousarray(a, dtype="<f8").view("<u8").reshape(-1)
    if k == "f4":
        return np.ascontiguousarray(a, dtype="<f4").view("<u4").reshape(-1).astype(np.uint64)
    return a.astype(np.int64).view(np.uint64).reshape(-1)


def data_digest(a):
    w = words(a)
    i = np.arange(len(w), dtype=np.uint64)
    with np.errstate(over="ignore"):
        return int((w * (2 * i + 1)).sum(dtype=np.uint64))


def var_hash(v):
    a = np.asarray(v[:])
    h = 0
    for b in v.name.encode("latin-1"):
        h = (h * P + b) & MASK
    for d in v.shape:
        h = (h * P + d) & MASK
    h = (h * P + TYPECODE[a.dtype.kind + str(a.dtype.itemsize)]) & MASK
    if "REPEAT" in v.ncattrs():
        h = (h * P + int(v.getncattr("REPEAT"))) & MASK
    return (h * P + data_digest(a)) & MASK


def file_digest(path):
    ds = netCDF4.Dataset(path)
    ds.set_auto_maskandscale(False)
    assert ds.data_model in ("NETCDF3_CLASSIC", "NETCDF3_64BIT_OFFSET"), ds.data_model
    return [len(ds.variables), "%016x" % (sum(var_hash(v) for v in ds.variables.values()) & MASK)]


def write_synthetic(path, fmt, single):
    rng = np.random.default_rng(20131229)
    ds = netCDF4.Dataset(path, "w", format=fmt)
    ds.set_fill_off()
    ds.createDimension("rec", None)
    ds.createDimension("x", 3)
    ds.createDimension("len", 5)
    if single:  # exactly one record variable of a 1-byte type: records are NOT padded to 4 bytes
        v = ds.createVariable("only", "i1", ("rec", "x"))
        v[:] = rng.integers(-128, 127, size=(4, 3)).astype("i1")
    else:
        ds.setncattr("title", "doppio netCDF-3 reader test")
        ds.setncattr("version", np.int32(-7))
        ds.setncattr("scale", np.float64(1.0 / 3.0))
        ds.setncattr("shorts", np.array([1, -2, 300], dtype="i2"))
        ds.setncattr("bytes", np.array([-128, 127], dtype="i1"))
        ds.setncattr("single", np.float32(2.5))
        for name, ty, dims in [("fb", "i1", ("x",)), ("fs", "i2", ("x",)), ("fi", "i4", ("x", "x")), ("ff", "f4", ("x",)), ("fd", "f8", ("x", "x")), ("scalar", "f8", ())]:
            v = ds.createVariable(name, ty, dims)
            shape = tuple(len(ds.dimensions[d]) for d in dims)
            if ty[0] == "f":
                v[...] = rng.standard_normal(shape) * 1e3
            else:
                v[...] = rng.integers(-100, 100, size=shape)
        v = ds.createVariable("fc", "S1", ("x", "len"))
        v[:] = netCDF4.stringtochar(np.array(["KOKEE", "WETTZ", "ab   "], dtype="S5"))
        v.setncattr("Units", "none")
        v.setncattr("REPEAT", np.int32(42))
        rd = ds.createVariable("rd", "f8", ("rec", "x"))
        rs = ds.createVariable("rs", "i2", ("rec",))
        rc = ds.createVariable("rc", "S1", ("rec", "len"))
        rf = ds.createVariable("rf", "f4", ("rec",))
        rd.setncattr("Units", "second")
        for r in range(4):
            rd[r, :] = rng.standard_normal(3) * 1e-9
            rs[r] = r * 1000 - 1500
            rc[r, :] = netCDF4.stringtochar(np.array(["rec%02d" % r], dtype="S5"))
            rf[r] = np.float32(0.1 * r)
    ds.close()


def dump(path):
    ds = netCDF4.Dataset(path)
    ds.set_auto_maskandscale(False)

    def val(a):
        a = np.asarray(a)
        if a.dtype.kind in "SU":
            return a.tobytes().decode("latin-1") if a.dtype.kind == "S" else str(a)
        return [x.item() for x in a.reshape(-1)]

    out = {"version": 1 if ds.data_model == "NETCDF3_CLASSIC" else 2, "dims": {k: len(d) for k, d in ds.dimensions.items()}, "attrs": {a: val(ds.getncattr(a)) for a in ds.ncattrs()}, "vars": {}}
    for k, v in ds.variables.items():
        a = np.asarray(v[:])
        out["vars"][k] = {
            "type": TYPECODE[a.dtype.kind + str(a.dtype.itemsize)],
            "dims": list(v.dimensions),
            "shape": list(v.shape),
            "attrs": {n: val(v.getncattr(n)) for n in v.ncattrs()},
            "values": val(a),
        }
    return out


def main():
    synth = {}
    for name, fmt, single in [("synthetic_cdf1.nc", "NETCDF3_CLASSIC", False), ("synthetic_cdf2.nc", "NETCDF3_64BIT_OFFSET", False), ("synthetic_single_record.nc", "NETCDF3_CLASSIC", True)]:
        p = os.path.join(TEST_DATA, name)
        write_synthetic(p, fmt, single)
        assert open(p, "rb").read(4) == (b"CDF\x02" if "cdf2" in name else b"CDF\x01")
        synth[name] = dump(p)
    json.dump(synth, open(os.path.join(FIXTURES, "netcdf_synthetic.json"), "w"), indent=1)

    digests, nfiles = {}, 0
    for d in session_dirs():
        files = {}
        for dp, _, fns in os.walk(d):
            for fn in sorted(fns):
                if fn.endswith(".nc"):
                    p = os.path.join(dp, fn)
                    files[os.path.relpath(p, d).replace(os.sep, "/")] = file_digest(p)
        digests[os.path.basename(d)] = dict(sorted(files.items()))
        nfiles += len(files)
    json.dump(digests, open(os.path.join(FIXTURES, "netcdf_digests.json"), "w"), indent=0)
    print("sessions", len(digests), "files", nfiles, "variables", sum(v[0] for s in digests.values() for v in s.values()))


if __name__ == "__main__":
    main()

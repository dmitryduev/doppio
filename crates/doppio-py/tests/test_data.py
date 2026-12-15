"""Tests on real data through the data store (DE440, C04, ESOC orbits, VMF3, CODE maps). They skip
when ``DOPPIO_DATA`` is not set; with it set, a file the store lacks is a failure (fill the store
with ``cargo run -p doppio --example fetch``)."""

import datetime
import math
import struct
import threading
import time
import tomllib

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet
import pytest
from conftest import IO_DATA, MEX_SOURCES, store_context

import doppio

PS = 1e-12
G = doppio.GEOCENTRE


def bits(x):
    """An f64 as the bit pattern the Rust reference writes; None (not modelled) and NaN as None."""
    return None if x is None or math.isnan(x) else struct.pack(">d", x).hex()


def del_delays(path):
    """The delay column of an SFXC table, read with struct (layout: doppio-io src/del.rs): an int32
    header size, the header, then per scan two 81-byte names, an int32 MJD and rows of 7 float64
    ended by a zero row."""
    raw = path.read_bytes()
    offset, delays = 4 + struct.unpack_from("<i", raw)[0], []
    while offset < len(raw):
        offset += 166
        while True:
            row = struct.unpack_from("<7d", raw, offset)
            offset += 56
            if row[0] == 0 and row[4] == 0:
                break
            delays.append(row[4])
    return np.array(delays)


def flat(result, prefix=""):
    """The float attributes of a result object under the names of the vectorised calls."""
    out = {}
    for name in (n for n in dir(result) if not n.startswith("_")):
        value = getattr(result, name)
        if type(value).__module__ == "doppio":
            out |= flat(value, f"{prefix}{name}_")
        elif isinstance(value, float) or (value is None and name not in ("troposphere_source", "gradient", "utc_tx")):
            out[prefix + name] = value
    return out


def calls(ctx, ref):
    """The calls of examples/reference.rs: name -> (scalar call, vectorised call)."""
    f, link = (
        ref["frequency"],
        dict(uplink=ref["uplink"], turnaround=ref["turnaround"], tx="NWNORCIA", count=ref["count"]),
    )
    return {
        "delay_near_field": (
            lambda t: ctx.delay(G, "HARTRAO", "mex", t, frequency=f),
            lambda t: ctx.delays(G, "HARTRAO", "mex", t, frequency=f),
        ),
        "delay_far_field": (
            lambda t: ctx.delay("ONSALA60", "HARTRAO", "0923+392", t, frequency=f),
            lambda t: ctx.delays("ONSALA60", "HARTRAO", "0923+392", t, frequency=f),
        ),
        "uvw": (
            lambda t: ctx.uvw("ONSALA60", "HARTRAO", "mex", t),
            lambda t: ctx.uvws("ONSALA60", "HARTRAO", "mex", t),
        ),
        "doppler_three_way": (
            lambda t: ctx.doppler("HARTRAO", "mex", t, **link),
            lambda t: ctx.dopplers("HARTRAO", "mex", t, **link),
        ),
        "pointing": (
            lambda t: ctx.pointing("HARTRAO", "mex", t, refraction=True),
            lambda t: ctx.pointings("HARTRAO", "mex", t, refraction=True),
        ),
    }


def test_bit_for_bit_against_rust(ctx, reference):
    """Every number the Rust crate computed on its own comes out of Python with the same bits,
    whatever form the epoch is given in. A mismatch after a change of the physics or of the data
    means the reference is stale: regenerate it (see examples/reference.rs)."""
    ref = reference
    assert ctx.provenance()["config_sha256"] == ref["config_sha256"]
    mjd_sec = (ref["mjd"], ref["sec"])
    scalar_epochs = [ref["utc"], mjd_sec, np.datetime64(ref["utc"]), datetime.datetime.fromisoformat(ref["utc"])]
    vector_epochs = [
        (np.array([ref["mjd"]]), np.array([ref["sec"]])),
        np.array([ref["utc"]], dtype="datetime64[ns]"),
        [ref["utc"]],
    ]
    compared = 0
    for name, (scalar, vector) in calls(ctx, ref).items():
        expected = ref["cases"][name]
        for utc in scalar_epochs:
            result = scalar(utc)
            assert getattr(result, "utc", mjd_sec) == mjd_sec
            got = {k: bits(v) for k, v in flat(result).items()}
            assert got == expected, f"{name} at {utc!r}"
        for utc in vector_epochs:
            columns = vector(utc)
            assert {k: bits(v[0]) for k, v in columns.items()} == expected, f"{name} at {utc!r}"
            assert all(v.dtype == np.float64 and v.shape == (1,) for v in columns.values())
        compared += len(expected)
    sent = ctx.doppler(
        "HARTRAO", "mex", mjd_sec, uplink=ref["uplink"], turnaround=ref["turnaround"], tx="NWNORCIA", count=ref["count"]
    ).utc_tx
    assert [sent[0], bits(sent[1])] == ref["utc_tx"]
    assert compared > 100


def test_scalar_and_vectorised_agree(ctx, reference):
    """A vectorised call is the scalar call at every epoch: same names, same bits, None as NaN."""
    start = np.datetime64(reference["start"], "ns")
    utc = start + np.arange(0, 3600, 97) * np.timedelta64(1, "s")
    for name, (scalar, vector) in calls(ctx, reference).items():
        columns = vector(utc)
        assert all(len(column) == len(utc) for column in columns.values())
        for i in (0, len(utc) // 2, len(utc) - 1):
            one = flat(scalar(utc[i]))
            assert {k: bits(v) for k, v in one.items()} == {k: bits(v[i]) for k, v in columns.items()}, name
    # (mjd, sec) arrays carry the same epochs at full resolution
    day = (utc - np.datetime64("1858-11-17", "ns")) // np.timedelta64(1, "D")
    sec = (utc - np.datetime64("1858-11-17", "ns") - day * np.timedelta64(1, "D")) / np.timedelta64(1, "s")
    a = ctx.delays(G, "HARTRAO", "mex", utc)
    b = ctx.delays(G, "HARTRAO", "mex", (day, sec))
    assert all(np.array_equal(a[k], b[k], equal_nan=True) for k in a)
    with pytest.raises(TypeError, match="one-dimensional"):
        ctx.delays(G, "HARTRAO", "mex", utc.reshape(2, -1)[:, :2])
    with pytest.raises(ValueError):
        ctx.delays(G, "HARTRAO", "mex", (day, sec[:-1]))
    assert len(ctx.delays(G, "HARTRAO", "mex", utc[:0])["total"]) == 0


def test_delay_anatomy(ctx, reference):
    utc = reference["utc"]
    d = ctx.delay(G, "HARTRAO", "mex", utc, frequency=8.42e9)
    parts = d.geometric + d.troposphere + d.atmosphere_coupling + d.ionosphere + d.solar_plasma
    parts += d.axis_offset + d.thermal + d.antenna_gravity
    assert abs(d.total - parts) < 1e-18 and abs(d.total) < 0.0215
    assert d.near_field and d.model["total"] == d.geometric and 600 < d.model["light_time"] < 800
    assert d.gravitational["Sun"] != 0.0 and d.d_range is not None and len(d.gradient) == 3
    # the geocentre has no site terms; Hartebeesthoek has them all above the horizon
    assert d.station1.troposphere is None and math.isnan(d.station1.el)
    s = d.station2
    assert 4e-9 < s.troposphere < 3e-8 and 0 < s.ionosphere < 3e-9 and s.troposphere_source == "vmf3"
    assert abs(s.troposphere - (s.troposphere_hydrostatic + s.troposphere_wet + s.troposphere_gradient)) < 1e-20
    # Cebreros is not in TU Wien's site files: its troposphere is read from the grid, and says so
    assert ctx.delay(G, "CEBREROS", "mex", utc).station2.troposphere_source == "vmf3-grid"
    assert d.phase_delay == d.total - 2 * (d.ionosphere + d.solar_plasma)
    # without a frequency the dispersive terms are not modelled; one that is not a positive number
    # is refused (0 used to give an infinite delay)
    assert ctx.delay(G, "HARTRAO", "mex", utc).station2.ionosphere is None
    for bad in (0.0, float("nan")):
        with pytest.raises(ValueError, match="frequency"):
            ctx.delay(G, "HARTRAO", "mex", utc, frequency=bad)
    with pytest.raises(AttributeError):
        d.total = 0.0
    assert repr(d).startswith("Delay(utc=(56655, 7200.5), total=-0.016")

    # a far-field source by name and by its coordinates
    far = ctx.delay("ONSALA60", "HARTRAO", "0923+392", utc)
    assert not far.near_field and far.d_range is None and set(far.model) >= {"consensus", "higher_order"}
    p = ctx.pointing(G, "0923+392", utc)
    assert p.light_time is None and math.isnan(p.el)
    same = ctx.delay("ONSALA60", "HARTRAO", (p.ra, p.dec), utc)
    assert abs(same.total - far.total) < 1e-15

    for station, target, error in [
        ("NOWHERE", "mex", doppio.MissingError),
        ("HARTRAO", "no-such-source", doppio.MissingError),
    ]:
        with pytest.raises(error):
            ctx.delay(G, station, target, utc)
    with pytest.raises(TypeError):
        ctx.delay(G, "HARTRAO", 42, utc)


def test_doppler_links(ctx, reference):
    utc, k, f_up = reference["utc"], reference["turnaround"], reference["uplink"]
    three = ctx.doppler("HARTRAO", "mex", utc, uplink=f_up, turnaround=k, tx="NWNORCIA", count=10.0)
    two = ctx.doppler("NWNORCIA", "mex", utc, uplink=f_up, turnaround=k)
    one = ctx.doppler("HARTRAO", "mex", utc, frequency=8.42e9)
    for d in (three, two):
        assert abs(d.frequency / (f_up * k) - 1) < 1e-3 and 1300 < d.uplink.light_time + d.downlink.light_time < 1500
        assert d.frequency == d.vacuum + d.downlink.total + d.uplink.total
        # the signal left about 23 minutes before it came back
        assert d.utc_tx[0] == d.utc[0] and 1300 < d.utc[1] - d.utc_tx[1] < 1500
    assert one.uplink is None and one.utc_tx is None and abs(one.frequency / 8.42e9 - 1) < 1e-3
    # an uplink history as ramp segments: an unramped segment is the constant
    segment = [("2013-12-29T00:00:00", "2013-12-29T03:00:00", f_up, 0.0)]
    ramped = ctx.doppler("HARTRAO", "mex", utc, uplink=segment, turnaround=k, tx="NWNORCIA", count=10.0)
    assert abs(ramped.frequency - three.frequency) < 1e-5
    with pytest.raises(ValueError, match="ramp table"):  # no uplink at the transmission epoch
        late = [("2013-12-29T02:00:00", "2013-12-29T03:00:00", f_up, 0.0)]
        ctx.doppler("HARTRAO", "mex", utc, uplink=late, turnaround=k, tx="NWNORCIA")
    for bad in (dict(), dict(frequency=8.42e9, uplink=f_up), dict(uplink=f_up), dict(frequency=8.42e9, tx="NWNORCIA")):
        with pytest.raises(TypeError, match="one-way"):
            ctx.doppler("HARTRAO", "mex", utc, **bad)
    with pytest.raises(RuntimeError, match="radio source"):
        ctx.doppler("HARTRAO", "0923+392", utc, frequency=8.42e9)
    # a count, ratio or frequency that is not a positive number is refused (count=0 used to give
    # NaN, count=nan an error about pole offsets)
    for bad in (dict(count=0.0), dict(count=float("nan")), dict(turnaround=0.0), dict(uplink=0.0)):
        with pytest.raises(ValueError, match="positive"):
            ctx.doppler("HARTRAO", "mex", utc, **(dict(uplink=f_up, turnaround=k, tx="NWNORCIA") | bad))


def test_legacy_defect_through_python(ctx, reference):
    """One defect switched on from Python changes what its registry entry says it changes."""
    config = tomllib.loads(reference["config"])
    config["legacy"]["enable"] = ["double-shapiro"]
    # the reference configuration spells every key out: beside the id, its `false` is a contradiction
    with pytest.raises(ValueError, match="legacy_double_shapiro"):
        doppio.Context(config, start=reference["start"], stop=reference["stop"])
    del config["model"]["legacy_double_shapiro"]
    legacy = store_context(config, reference["start"], reference["stop"])
    assert "legacy_double_shapiro = true" in legacy.config
    args = (G, "HARTRAO", "mex", "2013-12-29T02:00:00")
    change = legacy.delay(*args).geometric - ctx.delay(*args).geometric
    assert legacy.delay(*args).model["legacy_double_shapiro"] == pytest.approx(change, abs=1e-15)
    assert -420 * PS < change < -370 * PS  # the Rust registry test measures -394.3 ps here
    assert [d for d in doppio.DEFECTS if d.id == "double-shapiro"][0].affects == "delay"


def test_experiment_tables(gr035, gr035_ctx):
    ctx, plan = gr035_ctx, dict(step=60.0, stations=["Hh", "On"], near_field=MEX_SOURCES)
    table = ctx.delay_table(gr035, frequency=8.42e9, **plan)
    assert len(table) == table.num_rows > 1000 and table.column_names[:6] == [
        "mjd",
        "sec",
        "scan",
        "station",
        "source",
        "near_field",
    ]

    # pyarrow and polars import the same buffers: nothing is copied
    arrow, batch, frame = pa.table(table), pa.record_batch(table), pl.DataFrame(table)
    assert arrow.num_rows == batch.num_rows == frame.height == len(table)
    assert arrow.column_names == frame.columns == table.column_names
    address = arrow["delay"].chunk(0).buffers()[1].address
    assert batch["delay"].buffers()[1].address == address
    assert pa.table(table)["delay"].chunk(0).buffers()[1].address == address
    assert frame["delay"].to_arrow().buffers()[1].address == address
    assert (
        frame["sec"].to_numpy(allow_copy=False).__array_interface__["data"][0]
        == arrow["sec"].chunk(0).buffers()[1].address
    )
    assert arrow.schema.field("mjd").type == pa.int32() and arrow.schema.field("delay").type == pa.float64()

    # the rows of one station on the spacecraft are what the vectorised call gives at those epochs
    hh = frame.filter(pl.col("near_field") & (pl.col("station") == "Hh"))
    assert hh.height > 100 and set(frame["station"].unique()) == {"Hh", "On"}
    site = dict(gr035.stations)["Hh"]
    columns = ctx.delays(G, site, "mex", (hh["mjd"].to_numpy(), hh["sec"].to_numpy()), frequency=8.42e9)
    for column, key in [
        ("delay", "total"),
        ("geometric", "geometric"),
        ("u", "u"),
        ("v", "v"),
        ("w", "w"),
        ("phase_delay", "phase_delay"),
        ("troposphere", "station2_troposphere"),
        ("ionosphere", "station2_ionosphere"),
        ("az", "station2_az"),
        ("el", "station2_el"),
    ]:
        expected = hh[column].fill_null(float("nan")).to_numpy()
        assert np.array_equal(expected, columns[key], equal_nan=True), column
    # null = not modelled: no troposphere below the horizon
    assert frame.filter(pl.col("el") <= 0)["troposphere"].null_count() == frame.filter(pl.col("el") <= 0).height

    # the other products
    uvw = pl.DataFrame(ctx.uvw_table(gr035, **plan))
    assert uvw.height == frame.height and uvw.columns[-3:] == ["u", "v", "w"]
    assert np.allclose(uvw["u"].to_numpy(), frame["u"].to_numpy(), rtol=0, atol=1e-6)
    pointings = pl.DataFrame(ctx.pointing_table(gr035, refraction=True, **plan))
    assert pointings.height == frame.height and pointings.filter(pl.col("el") > 0.2)["refraction"].min() > 0
    baselines = pl.DataFrame(ctx.delay_table(gr035, frequency=8.42e9, reference="On", **plan))
    assert set(baselines["station"].unique()) == {"Hh"} and 0 < baselines.height < frame.height

    uplink = doppio.read_uplink(IO_DATA / "ramp.mex")
    doppler = pl.DataFrame(
        ctx.doppler_table(
            gr035, step=10.0, stations=["Hh"], near_field=MEX_SOURCES, uplink=uplink, turnaround=880 / 749, count=10.0
        )
    )
    assert doppler.height > 1000 and set(doppler["tx_station"].unique()) <= set(uplink)
    assert ((doppler["frequency"] / 8.42e9 - 1).abs() < 1e-3).all()
    # one row against the observation-level call with the same uplink history
    row = doppler.row(doppler.height // 2, named=True)
    one = ctx.doppler(
        site,
        "mex",
        (row["mjd"], row["sec"]),
        uplink=uplink[row["tx_station"]],
        turnaround=880 / 749,
        tx=row["tx_station"],
        count=10.0,
    )
    print("observation-level minus table row, vacuum [Hz]:", one.vacuum - row["vacuum"])
    assert abs(one.vacuum - row["vacuum"]) < 0.1 and one.downlink.light_time == row["light_time_down"]
    with pytest.raises(TypeError, match="one-way"):
        ctx.doppler_table(gr035, near_field=MEX_SOURCES)
    with pytest.raises(doppio.MissingError):
        ctx.delay_table(gr035, stations=["Zz"])


def test_parquet_and_del(gr035, gr035_ctx, tmp_path):
    table = gr035_ctx.delay_table(gr035, step=1.0, stations=["Hh"], frequency=8.42e9, near_field=MEX_SOURCES)
    table.write_parquet(tmp_path / "delays.parquet")
    back = doppio.read_parquet(tmp_path / "delays.parquet")
    assert pa.table(back).equals(pa.table(table)) and back.provenance == table.provenance
    # the provenance travels in the file, readable without doppio
    metadata = pyarrow.parquet.read_metadata(tmp_path / "delays.parquet").metadata
    assert metadata[b"doppio.config.sha256"].decode() == table.provenance["config_sha256"]
    # what the table was computed for travels with it: in the file, and into any Arrow consumer
    product = metadata[b"doppio.product"]
    assert product.startswith(b"delays against the geocentre; experiment GR035; Plan { step: 1.0")
    assert b'"M36*"' in product and b"8420000000.0" in product
    assert pa.table(table).schema.metadata[b"doppio.product"] == product == pa.table(back).schema.metadata[b"doppio.product"]
    provenance = table.provenance
    # the record is the same wherever the data store is: no [data] in it
    assert tomllib.loads(provenance["config_toml"])["data"] == {"dir": "", "offline": False}
    assert provenance["ephemeris"] == "de440s" and "HARTRAO" in provenance["station_coordinates"]
    assert any(f["path"].endswith("de440s.bsp") and len(f["sha256"]) == 64 for f in provenance["files"])

    paths = table.write_del(tmp_path / "del", gr035.name)
    assert [p.name for p in paths] == ["GR035_Hh.del"] and paths[0].stat().st_size > 100_000
    # the dispersive terms in the delay column: left out by default, or with the sign asked for
    frame = pl.DataFrame(table)
    delay, ionosphere = frame["delay"].to_numpy(), frame["ionosphere"].fill_null(0.0).to_numpy()
    assert frame["solar_plasma"].null_count() == frame.height and (ionosphere > 1e-11).sum() > 1000
    columns = {None: delay - ionosphere, "off": delay - ionosphere, "group": delay}
    columns["phase"] = frame["phase_delay"].to_numpy()
    for choice, column in columns.items():
        written = del_delays(table.write_del(tmp_path / "del", gr035.name, ionosphere=choice)[0])
        assert np.array_equal(written, column), choice
    with pytest.raises(ValueError, match="ionosphere"):
        table.write_del(tmp_path / "del", gr035.name, ionosphere="both")
    with pytest.raises(ValueError, match="format"):
        table.write_del(tmp_path / "del", gr035.name, format="v9")
    # a table that is not what the file would claim, also after Parquet: no padding rows in it
    with pytest.raises(ValueError, match="doppio.padding = 0"):
        back.write_del(tmp_path / "del", gr035.name, format="v1", padding=1)
    with pytest.raises(FileNotFoundError):
        doppio.read_parquet(tmp_path / "missing.parquet")


def test_gil_is_released(gr035_ctx):
    """While Rust computes, other Python threads run: the main thread keeps ticking, and two
    threads sharing one context get the same answer."""
    utc = np.datetime64("2013-12-29T00:00:00", "ns") + np.arange(150_000) * np.timedelta64(100, "ms")
    results = []
    worker = threading.Thread(
        target=lambda: results.append(gr035_ctx.delays(G, "HARTRAO", "mex", utc, frequency=8.42e9))
    )
    started = time.perf_counter()
    worker.start()
    ticks = 0
    while worker.is_alive():
        ticks += 1
        time.sleep(0.001)
    elapsed = time.perf_counter() - started
    assert len(results[0]["total"]) == len(utc)
    # with the GIL held for the whole call the loop above would not get a single turn
    assert ticks > 20, f"{ticks} ticks in {elapsed:.2f} s"
    print(f"{len(utc)} delays in {elapsed:.2f} s ({len(utc) / elapsed:.0f}/s), main thread ticked {ticks} times")

    def scalar(out):
        # Both threads need the same grid files when building the observer for Cebreros.
        times = utc[:200] + np.timedelta64(8, "h")
        out.append([gr035_ctx.delay(G, "CEBREROS", "mex", t).total for t in times])

    outs = ([], [])
    threads = [threading.Thread(target=scalar, args=(out,)) for out in outs]
    [t.start() for t in threads]
    [t.join() for t in threads]
    assert outs[0] == outs[1] and len(outs[0][0]) == 200

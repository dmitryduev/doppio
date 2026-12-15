#!/usr/bin/env python3
"""Independent read-back of what `doppio delay -o` and `doppio sfxc -d` write.

    doppio delay EXP.vex ... -o delays.parquet
    doppio sfxc  EXP.vex ... -d del            (same selection, default format v1)
    python -I tools/oracle/cli_outputs_check.py delays.parquet del/EXP_St.del [off|group|phase]

Reads the Parquet file with pyarrow and the SFXC table with `struct` (layout from SFXC
delay_table_akima.cc: int32 header size, header, per scan two 81-byte names, int32 MJD, rows of 7
float64 ended by a zero row), neither through doppio, and compares time tags, delays and u of the
station (the .del table has u, v, w from the station to the geocentre: minus the Parquet column).
The third argument is the `--ionosphere` choice the tables were written with (default off, as
`doppio sfxc`): the .del delay is then the Parquet `delay` without `ionosphere` and
`solar_plasma` (off), `delay` (group) or `phase_delay` (phase). Exit code 1 if they differ; with
`off` the delays may differ by rounding (the term was never added in one file and is subtracted
from the other): 1e-17 s is allowed.
"""
import json
import struct
import sys

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

parquet, del_file = sys.argv[1:3]
choice = sys.argv[3] if len(sys.argv) > 3 else "off"
file = pq.ParquetFile(parquet)
meta = file.metadata.metadata
provenance = json.loads(meta[b"doppio.provenance"])
print(f"{parquet}: {file.metadata.num_rows} rows, {file.metadata.num_columns} columns; doppio "
      f"{provenance['doppio_version']}, ephemeris {provenance['ephemeris']}, {len(provenance['files'])} data files, "
      f"config sha256 {meta[b'doppio.config.sha256'].decode()[:12]}")

raw = open(del_file, "rb").read()
(header_size,) = struct.unpack_from("<i", raw, 0)
version, padding = struct.unpack_from("<ii", raw, 4)
station = raw[12:14].decode()
offset, scans = 4 + header_size, []
while offset < len(raw):
    (mjd,) = struct.unpack_from("<i", raw, offset + 162)
    offset += 166
    rows = []
    while True:
        row = struct.unpack_from("<7d", raw, offset)
        offset += 56
        if row[0] == 0 and row[4] == 0:
            break
        rows.append(row)
    scans.append((mjd, np.array(rows)))
print(f"{del_file}: version {version}, padding {padding} s, station {station}, {len(scans)} scans, "
      f"{sum(len(rows) for _, rows in scans)} rows")

body = slice(padding, -padding if padding else None)
table = file.read()
table = table.filter(pc.equal(table["station"], station))
column_or_0 = lambda name: np.nan_to_num(table[name].to_numpy())  # null = not modelled
delay = {"off": lambda: table["delay"].to_numpy() - (column_or_0("ionosphere") + column_or_0("solar_plasma")),
         "group": lambda: table["delay"].to_numpy(), "phase": lambda: table["phase_delay"].to_numpy()}[choice]()
ok = True
for name, column in [("time [s]", 0), ("u [m]", 1), (f"delay [s], dispersive terms {choice}", 4)]:
    theirs = np.concatenate([rows[body, column] + (mjd * 86400.0 if column == 0 else 0.0) for mjd, rows in scans])
    ours = {0: table["mjd"].to_numpy() * 86400.0 + table["sec"].to_numpy(), 1: -table["u"].to_numpy(),
            4: delay}[column]
    if len(ours) != len(theirs):
        sys.exit(f"{name}: {len(ours)} rows in the Parquet table, {len(theirs)} in the .del table")
    worst = np.abs(ours - theirs).max()
    ok &= worst <= (1e-17 if (column, choice) == (4, "off") else 0.0)
    print(f"  {name:10} {len(ours)} rows, largest difference {worst:g}")
sys.exit(0 if ok else 1)

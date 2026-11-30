"""Minimal DAF/SPK writer and raw-segment reader used by the doppio-ephem oracle generators.

Pure stdlib. Written from the NAIF DAF Required Reading (record layout), independent of the Rust reader:
every kernel produced here is read back by CSPICE (spiceypy) in the generators, which is the check
that the layout is right.

  write_spk(path, segments, order="<", old_header=False)
      segments: list of dicts {target, center, frame, type, t0, t1, name, data: [float]}
  read_segments(path) -> list of the same dicts (data = the segment's doubles)
"""
import struct

REC = 1024
FTPSTR = b"FTPSTR:\r:\n:\r\n:\r\x00:\x81:\x10\xce:ENDFTP"


def write_spk(path, segments, order="<", old_header=False):
    """Write an SPK with one summary record (<= 25 segments). order: '<' LTL-IEEE, '>' BIG-IEEE.
    old_header=True mimics pre-N0052 files ('NAIF/DAF', no binary-format word, no FTP string)."""
    assert 0 < len(segments) <= 25
    data = b""
    summaries, names = b"", b""
    addr = 3 * REC // 8 + 1  # first data address: record 4 (1 file + 1 summary + 1 name record)
    for s in segments:
        d = struct.pack(f"{order}{len(s['data'])}d", *s["data"])
        first, last = addr, addr + len(s["data"]) - 1
        summaries += struct.pack(f"{order}2d6i", s["t0"], s["t1"], s["target"], s["center"], s["frame"], s["type"],
                                 first, last)
        names += s["name"].encode().ljust(40)[:40]
        data += d
        addr = last + 1
    data += b"\0" * (-len(data) % REC)
    fr = (b"NAIF/DAF" if old_header else b"DAF/SPK ") + struct.pack(f"{order}2i", 2, 6)
    fr += b"doppio-ephem test kernel".ljust(60)
    fr += struct.pack(f"{order}3i", 2, 2, addr)  # FWARD, BWARD, FREE
    if old_header:
        fr = fr.ljust(REC, b"\0")
    else:
        fr += b"LTL-IEEE" if order == "<" else b"BIG-IEEE"
        fr = fr.ljust(699, b"\0") + FTPSTR
        fr = fr.ljust(REC, b"\0")
    sr = struct.pack(f"{order}3d", 0.0, 0.0, float(len(segments))) + summaries
    with open(path, "wb") as f:
        f.write(fr + sr.ljust(REC, b"\0") + names.ljust(REC, b" ") + data)


def read_segments(path):
    """All segments of an SPK (either byte order) with their raw doubles."""
    b = open(path, "rb").read()
    fmt = b[88:96]
    order = "<" if fmt == b"LTL-IEEE" else ">" if fmt == b"BIG-IEEE" else None
    if order is None:  # pre-N0052
        order = "<" if struct.unpack("<i", b[8:12])[0] == 2 else ">"
    out, rec = [], struct.unpack(order + "i", b[76:80])[0]
    while rec:
        at = (rec - 1) * REC
        nxt, _, nsum = struct.unpack(order + "3d", b[at:at + 24])
        for i in range(int(nsum)):
            o = at + 24 + 40 * i
            t0, t1, tgt, ctr, frame, typ, ia, fa = struct.unpack(order + "2d6i", b[o:o + 40])
            name = b[at + REC + 40 * i:at + REC + 40 * i + 40].decode("latin1").strip()
            data = struct.unpack(f"{order}{fa - ia + 1}d", b[(ia - 1) * 8:fa * 8])
            out.append(dict(target=tgt, center=ctr, frame=frame, type=typ, t0=t0, t1=t1, name=name, data=list(data)))
        rec = int(nxt)
    return out

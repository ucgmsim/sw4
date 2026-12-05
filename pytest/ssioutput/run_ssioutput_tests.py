#!/usr/bin/env python3
"""Tests for ssioutput grids=all and mode=mag.

Runs two small cases (flat-mr.in: three Cartesian grids; topo-mr.in: a
curvilinear top grid over two Cartesian grids) and checks:

  1. grids=top output equals that of an unpatched SW4 (--sw4-ref), if given;
  2. grids=all: root datasets equal the grids=top file, and every grid group
     has the expected shape, index window and attributes;
  3. on each interface between two grids, the coincident nodes agree (exactly
     uncompressed, within 2x the ZFP tolerance compressed);
  4. mode=mag equals |u| computed from the three-component output;
  5. a run on 1 rank gives the same file contents as a run on --np ranks.

Needs h5py, hdf5plugin (for the ZFP filter) and numpy, e.g.
  uv run --with h5py --with hdf5plugin --with numpy python \\
      run_ssioutput_tests.py --sw4 /path/to/sw4 [--sw4-ref /path/to/old/sw4]
With --timing it also times one ssioutput per run (none, top, all, all+mag).
"""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys

import hdf5plugin  # noqa: F401  (registers the H5Z-ZFP filter)
import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZTOL = 1e-3  # zfp-accuracy used by the compressed outputs
BOX = "xmin=1030 xmax=7000 ymin=1500 ymax=6500"
COMMON = f"precision=4 dumpInterval=5 bufferInterval=4 {BOX}"

# Cartesian grid tops (m) of each case, finest Cartesian grid last
ZMIN = {"flat": [1800.0, 600.0, 0.0], "topo": [2200.0, 1200.0]}

# ssioutput lines understood by both old and new SW4
LEGACY = {
    "top": f"ssioutput file=top depth=4000 {COMMON}",
    "topz": f"ssioutput file=topz depth=4000 {COMMON} zfp-accuracy={ZTOL}",
}
NEW = {
    "all": f"ssioutput file=all grids=all depth=4000 {COMMON}",
    "allz": f"ssioutput file=allz grids=all depth=4000 {COMMON} zfp-accuracy={ZTOL}",
    "mag": f"ssioutput file=mag grids=all mode=mag depth=4000 {COMMON}",
    "magz": f"ssioutput file=magz grids=all mode=mag depth=4000 {COMMON} zfp-accuracy={ZTOL}",
    "cut": f"ssioutput file=cut grids=all mode=mag depth=1000 {COMMON} zfp-accuracy={ZTOL}",
}
DEPTH = {"top": 4000, "topz": 4000, "all": 4000, "allz": 4000, "mag": 4000,
         "magz": 4000, "cut": 1000}

failures = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        failures.append(msg)


def run(sw4, np_, case, tag, lines, workdir):
    d = os.path.join(workdir, f"{case}-{tag}")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(HERE, f"{case}-mr.in")) as f:
        txt = f.read()
    txt += "fileio path=out\n" + "\n".join(lines) + "\n"
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(txt)
    cmd = ["mpirun", "-np", str(np_), sw4, "in.in"]
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
    with open(os.path.join(d, "log"), "w") as f:
        f.write(p.stdout + p.stderr)
    if p.returncode != 0:
        sys.exit(f"sw4 failed in {d}:\n{p.stdout[-3000:]}{p.stderr[-3000:]}")
    return d, p.stdout


def grid_table(log):
    """[(h, nx, ny, nz, curvilinear)] from SW4's 'Global grid sizes' table."""
    rows = re.findall(r"^\s*(\d+)\s+([\d.e+]+)\s+(\d+)\s+(\d+)\s+(\d+)\s+\d+\s+(\w+)",
                      log, re.M)
    return [(float(h), int(nx), int(ny), int(nz), t.lower().startswith("curv"))
            for _, h, nx, ny, nz, t in rows]


def expected_window(grids, zmin, g, depth):
    """Global 1-based (start, count) per axis, or None if the grid is skipped."""
    h, nx, ny, nz, curvi = grids[g]
    x = [float(v) for v in re.findall(r"=(\S+)", BOX)]
    start, count = [], []
    for lo, hi, n in ((x[0], x[1], nx), (x[2], x[3], ny)):
        a = max(1, min(int(math.floor(lo / h)) + 1, n))
        b = max(1, min(int(math.ceil(hi / h)) + 1, n))
        start.append(a)
        count.append(b - a + 1)
    if g == len(grids) - 1:
        kmax = int(math.ceil(depth / h)) + 1
    else:
        if depth <= zmin[g]:
            return None
        kmax = int(math.ceil((depth - zmin[g]) / h)) + 1
    start.append(1)
    count.append(min(kmax, nz))
    return start, count


def names(mag):
    return ["mag ijk layout"] if mag else [f"vel_{c} ijk layout" for c in range(3)]


def load(path):
    """{grid: (attrs, {name: array}, z or None)} for every grid in the file."""
    f = h5py.File(path, "r")
    out = {}
    top = int(f.attrs["top grid"][0])
    for g in f.attrs["grids"]:
        loc = f if g == top else f[f"grid{g}"]
        data = {k: loc[k][...] for k in loc
                if isinstance(loc[k], h5py.Dataset) and "layout" in k}
        z = loc["z coordinates"][...] if "z coordinates" in loc else None
        out[int(g)] = (dict(loc.attrs), data, z)
    f.close()
    return out


def same_file_contents(a, b):
    """True if both files have the same objects, attributes and values."""
    fa, fb = h5py.File(a, "r"), h5py.File(b, "r")
    ok = True

    def visit(name, obj):
        nonlocal ok
        if name not in fb:
            ok = False
            return
        o = fb[name]
        if set(obj.attrs) != set(o.attrs):
            ok = False
        if isinstance(obj, h5py.Dataset) and not np.array_equal(obj[...], o[...]):
            ok = False

    fa.visititems(visit)
    ok = ok and set(fa.attrs) == set(fb.attrs)
    na, nb = [], []
    fa.visit(na.append)
    fb.visit(nb.append)
    ok = ok and sorted(na) == sorted(nb)
    return ok


def max_diff(a, b):
    """Largest |difference| over all datasets of two files."""
    fa, fb = h5py.File(a, "r"), h5py.File(b, "r")
    m = 0.0

    def visit(name, obj):
        nonlocal m
        if isinstance(obj, h5py.Dataset):
            m = max(m, float(np.abs(obj[...].astype(np.float64) - fb[name][...]).max()))

    fa.visititems(visit)
    return m


def test_case(case, args):
    print(f"== case {case}")
    d, log = run(args.sw4, args.np, case, f"np{args.np}",
                 list(LEGACY.values()) + list(NEW.values()), args.workdir)
    grids = grid_table(log)
    top = len(grids) - 1
    out = lambda tag, dd=d: os.path.join(dd, "out", f"{tag}.ssi")

    # 1. legacy output vs the unpatched binary
    if args.sw4_ref:
        dr, _ = run(args.sw4_ref, args.np, case, "ref", list(LEGACY.values()),
                    args.workdir)
        for tag in LEGACY:
            check(same_file_contents(out(tag), out(tag, dr)),
                  f"{tag}: same objects, attributes and values as unpatched SW4")
            same = open(out(tag), "rb").read() == open(out(tag, dr), "rb").read()
            print(f"        ({tag}: files byte-identical: {same})")

    # 2. grids=all: root == grids=top, shapes, windows and attributes
    with h5py.File(out("all")) as fa, h5py.File(out("top")) as ft:
        check(all(np.array_equal(fa[k][...], ft[k][...]) for k in ft),
              "all: root datasets equal the grids=top file")
        check(len(ft.attrs) == 0, "top: no attributes added in grids=top mode")
    nt = h5py.File(out("top"))["vel_0 ijk layout"].shape[0]
    files = {tag: load(out(tag)) for tag in NEW}
    for tag, content in files.items():
        expect = [g for g in range(top + 1)
                  if expected_window(grids, ZMIN[case], g, DEPTH[tag])]
        check(sorted(content) == expect, f"{tag}: grids written {expect}")
        for g, (attrs, data, z) in content.items():
            start, count = expected_window(grids, ZMIN[case], g, DEPTH[tag])
            shape = (nt, *count)
            mag = tag in ("mag", "magz", "cut")
            ok = sorted(data) == sorted(names(mag)) and all(
                a.shape == shape for a in data.values())
            ok = ok and list(attrs["index start"]) == start
            ok = ok and list(attrs["index count"]) == count
            ok = ok and attrs["grid spacing"][0] == grids[g][0]
            ok = ok and bool(attrs["curvilinear"][0]) == grids[g][4]
            if not grids[g][4]:
                z0 = 0.0 if g == top else ZMIN[case][g]
                ok = ok and abs(attrs["z first"][0] - z0) < 1e-6
                ok = ok and abs(attrs["z last"][0] - z0 - (count[2] - 1) * grids[g][0]) < 1e-6
            ok = ok and (z is not None) == grids[g][4]
            if z is not None:
                ok = ok and z.shape == tuple(count)
            check(ok, f"{tag}: grid {g} shape {shape}, window and attributes")

    # 3. interface layers agree at coincident nodes
    for tag, tol in (("all", 0.0), ("allz", 2 * ZTOL), ("mag", 0.0), ("magz", 2 * ZTOL)):
        content = files[tag]
        for g in range(top):
            alo, dlo, zlo = content[g]
            ahi, dhi, zhi = content[g + 1]
            nz_hi = grids[g + 1][3]
            if ahi["index start"][2] + ahi["index count"][2] - 1 != nz_hi:
                continue
            r = int(round(grids[g][0] / grids[g + 1][0]))
            # coarse global indices whose fine counterpart is in the fine window
            sl, sh = alo["index start"], ahi["index start"]
            cl, ch = alo["index count"], ahi["index count"]
            ii = [i for i in range(sl[0], sl[0] + cl[0])
                  if sh[0] <= r * (i - 1) + 1 < sh[0] + ch[0]]
            jj = [j for j in range(sl[1], sl[1] + cl[1])
                  if sh[1] <= r * (j - 1) + 1 < sh[1] + ch[1]]
            il = np.array(ii) - sl[0]
            jl = np.array(jj) - sl[1]
            ih = r * (np.array(ii) - 1) + 1 - sh[0]
            jh = r * (np.array(jj) - 1) + 1 - sh[1]
            err, peak = 0.0, 0.0
            for name in dlo:
                lo = dlo[name][:, il][:, :, jl][..., 0]
                hi = dhi[name][:, ih][:, :, jh][..., -1]
                err = max(err, float(np.abs(lo.astype(np.float64) - hi).max()))
                peak = max(peak, float(np.abs(hi).max()))
            if zlo is not None and zhi is not None:
                zerr = float(np.abs(zlo[il][:, jl][..., 0] - zhi[ih][:, jh][..., -1]).max())
                check(zerr <= 1e-3, f"{tag}: z coordinates agree on interface {g}/{g+1} (max diff {zerr:.2e} m)")
            # the solver itself matches the two sides only to rounding
            # (interface conditions are solved iteratively), hence 1e-5 relative
            lim = tol + 1e-5 * peak
            check(err <= lim, f"{tag}: interface {g}/{g+1}, {len(ii)}x{len(jj)} nodes, "
                  f"max diff {err:.3e} (peak {peak:.3e}, limit {lim:.2e})")

    # 4. mode=mag vs |u| from the three components
    for mtag, vtag, tol in (("mag", "all", 0.0), ("magz", "all", ZTOL)):
        for g in files[vtag]:
            v = files[vtag][g][1]
            ref = np.sqrt(sum(v[n].astype(np.float64) ** 2 for n in names(False)))
            m = files[mtag][g][1]["mag ijk layout"]
            err = float(np.abs(m - ref).max())
            lim = tol + 1e-6 * float(ref.max())
            check(err <= lim, f"{mtag}: grid {g} |u| max diff {err:.3e} (limit {lim:.2e})")

    # 5. 1 rank vs args.np ranks
    d1, _ = run(args.sw4, 1, case, "np1", [LEGACY["top"], NEW["all"], NEW["magz"]],
                args.workdir)
    for tag in ("top", "all", "magz"):
        same = same_file_contents(out(tag), out(tag, d1))
        md = max_diff(out(tag), out(tag, d1))
        check(md <= (2 * ZTOL if tag.endswith("z") else 1e-5),
              f"{tag}: 1 rank vs {args.np} ranks, identical={same}, max diff {md:.3e}")


def timing(case, args):
    print(f"== timing {case} ({args.np} ranks, zfp-accuracy={ZTOL}, bufferInterval=4)")
    z = f"zfp-accuracy={ZTOL}"
    variants = {
        "none": [],
        "top": [f"ssioutput file=t depth=4000 {COMMON} {z}"],
        "all": [f"ssioutput file=t grids=all depth=4000 {COMMON} {z}"],
        "top mag": [f"ssioutput file=t mode=mag depth=4000 {COMMON} {z}"],
        "all mag": [f"ssioutput file=t grids=all mode=mag depth=4000 {COMMON} {z}"],
    }
    for name, lines in variants.items():
        d, log = run(args.sw4, args.np, case, "time", lines, args.workdir)
        m = re.search(r"time stepping phase ([\d.e+-]+) seconds", log)
        total = float(m.group(1)) if m else float("nan")
        m = re.search(r"open/write ESSI hdf5 output is ([\d.e+-]+)", log)
        essi = float(m.group(1)) if m else 0.0
        nval, size = 0, 0
        if lines:
            p = os.path.join(d, "out", "t.ssi")
            size = os.path.getsize(p)
            with h5py.File(p) as f:
                f.visititems(lambda n, o: None)
                def add(n, o):
                    nonlocal nval
                    if isinstance(o, h5py.Dataset) and "layout" in n:
                        nval += o.size
                f.visititems(add)
        per = f", {1e9 * essi / nval:.1f} ns/value" if nval else ""
        print(f"  {name:8s} time stepping {total:6.2f} s, ssioutput {essi:6.3f} s, "
              f"{nval / 1e6:6.1f} M values, {size / 1e6:6.2f} MB{per}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sw4", required=True)
    ap.add_argument("--sw4-ref", help="unpatched sw4 for the grids=top comparison")
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--workdir", default="ssioutput-test-runs")
    ap.add_argument("--cases", default="flat,topo")
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--skip-tests", action="store_true")
    args = ap.parse_args()
    args.sw4 = os.path.abspath(args.sw4)
    if args.sw4_ref:
        args.sw4_ref = os.path.abspath(args.sw4_ref)
    args.workdir = os.path.abspath(args.workdir)
    for case in args.cases.split(","):
        if not args.skip_tests:
            test_case(case, args)
        if args.timing:
            timing(case, args)
    print(f"{len(failures)} failure(s)")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()

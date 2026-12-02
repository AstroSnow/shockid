#!/usr/bin/env python3
"""
Run shockid() on the 3D MHD kink-instability simulation (PIP runs MHD_0 / MHD_1, set KINK_RUN; Murtas, Hillier & Snow
2024, ApJ 977, 108).

PIP files hold conserved variables on a 510 x 510 x 882 grid indexed [z, y, x], including
MARGIN = 7 ghost cells on every side; these are removed, leaving the 496 x 496 x 868 interior
on x, y in [-2, 2], z in [-10, 10] with periodic boundaries. Fields are kept in float32
(shockid keeps the input dtype), the pressure is formed in float64 first:
    p = (gamma - 1) (e - rho v^2 / 2 - B^2 / 2).
PIP uses B^2/2 for the magnetic pressure, as shockid assumes.

  python run_kink_shockid.py --times 6,8,9,10 --nproc 16
"""
import argparse
import os
import sys
import time

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shockid import shockid

# which run: MHD_0 (default) or MHD_1, set with the KINK_RUN environment variable
RUN = os.environ.get("KINK_RUN", "MHD_0")
DATA_DIR = "/media/snow/store11/kink_instability/" + RUN
OUT_DIR = f"/home/snow/Documents/shockid_dev/kink_{RUN}_shocks"
MARGIN = 7
GAMMA = 5.0/3.0


def load(t, data_dir=DATA_DIR, xyhalf=None):
    """xyhalf: if given, keep only |x|, |y| <= xyhalf (the plasma outside the flux rope is
    at rest); shockid is then run with periodic=False."""
    with h5py.File(os.path.join(data_dir, f"t{t:04d}.h5"), "r") as f:
        g = {a: np.asarray(f[a + "grid"][MARGIN:-MARGIN], dtype=np.float64) for a in "xyz"}
        ix = np.arange(len(g["x"])) if xyhalf is None else np.where(np.abs(g["x"]) <= xyhalf)[0]
        iy = np.arange(len(g["y"])) if xyhalf is None else np.where(np.abs(g["y"]) <= xyhalf)[0]
        g["x"], g["y"] = g["x"][ix], g["y"][iy]
        g["ix0"], g["iy0"] = int(ix[0]), int(iy[0])     # offsets into the full interior grid
        s = (slice(MARGIN, -MARGIN), slice(MARGIN + iy[0], MARGIN + iy[-1] + 1),
             slice(MARGIN + ix[0], MARGIN + ix[-1] + 1))
        ro = np.asarray(f["ro_p"][s])
        d = {"ro": ro}
        ke = np.zeros(ro.shape, np.float64)
        for c in "xyz":
            m = np.asarray(f["m" + c + "_p"][s])
            d["v" + c] = m/ro
            ke += 0.5*m.astype(np.float64)**2/ro
            del m
        b2 = np.zeros(ro.shape, np.float64)
        for c in "xyz":
            d["b" + c] = np.asarray(f["b" + c][s])
            b2 += d["b" + c].astype(np.float64)**2
        p = (GAMMA - 1.0)*(np.asarray(f["en_p"][s], dtype=np.float64) - ke - 0.5*b2)
        d["pr"] = p.astype(np.float32)
        del ke, b2, p
    with h5py.File(os.path.join(data_dir, "time.h5"), "r") as f:
        tphys = float(np.asarray(f["time"])[t])
    return g, d, tphys


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="9")
    ap.add_argument("--nproc", type=int, default=16)
    ap.add_argument("--avecyl", type=int, default=2)
    ap.add_argument("--convl", type=float, default=1e-3)
    ap.add_argument("--out", default=OUT_DIR)
    ap.add_argument("--xyhalf", type=float, default=None,
                    help="crop to |x|,|y| <= xyhalf (non-periodic); default full periodic domain")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for t in [int(s) for s in a.times.split(",")]:
        t0 = time.perf_counter()
        g, d, tphys = load(t, xyhalf=a.xyhalf)
        periodic = a.xyhalf is None
        print(f"t{t:04d} (t = {tphys:.2f}) loaded in {time.perf_counter() - t0:.0f} s; "
              f"p min {float(d['pr'].min()):.3e}", flush=True)
        sh = shockid(g["x"], g["y"], g["z"], d["ro"], d["vx"], d["vy"], d["vz"],
                     d["bx"], d["by"], d["bz"], d["pr"], ndim=3, smthfac=0, nproc=a.nproc,
                     convl=a.convl, avecyl=a.avecyl, dbproject=True, periodic=periodic)
        # store locations as [z, y, x] indices of the full 868 x 496 x 496 interior grid
        for k in ["fast", "slow", "int1", "int2", "int3", "int4"]:
            if len(sh[k]):
                sh[k] = sh[k] + np.array([0, g["iy0"], g["ix0"]])
        fn = os.path.join(a.out, f"Kink_{RUN}_t{t:04d}_shocks_a{a.avecyl}_db.h5")
        with h5py.File(fn, "w") as hf:
            for k, v in sh.items():
                hf.create_dataset(k, data=v)
            hf.attrs.update(time=tphys, avecyl=a.avecyl, convl=a.convl, dbproject=True,
                            periodic=periodic, margin=MARGIN,
                            xyhalf=-1.0 if a.xyhalf is None else a.xyhalf)
        n = {k: len(sh[k]) for k in ["fast", "slow", "int1", "int2", "int3", "int4"]}
        print(f"t{t:04d}: {n}  total {time.perf_counter() - t0:.0f} s -> {fn}", flush=True)

#!/usr/bin/env python3
"""
Per-detection diagnostics for the kink-instability shocks (output of run_kink_shockid.py).

For every detected cell, written to <shockfile>_diag.h5 as <type>_<quantity>:
  thBn     angle (deg) between B at the cell and the (refined) shock normal
  rhojump  rho_max/rho_min of the two samples 2 cells either side along the normal
  J        |curl B| at the cell
  Ms       sonic Mach number of the flow at the cell (lab frame)
  shocklike  thBn < THMAX and rhojump > JUMPMIN
  robust   (intermediate types only) pre-shock M_f >= 0.1 and B_t rotation > 90 deg
Most raw detections in this low-beta, sub-Alfvenic flow are quasi-perpendicular
(thBn ~ 88-90 deg) density structures with almost no normal field or normal flow; these are
the B_n ~ 0 degenerate cases also found in the Orszag-Tang vortex.

  python kink_shock_diagnostics.py --times 6,8,9,10
"""
import argparse
import os

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

import run_kink_shockid as K

TYPES = ["fast", "slow", "int1", "int2", "int3", "int4"]
THMAX = 80.0
JUMPMIN = 1.1


def current(d, g):
    bx, by, bz = d["bx"], d["by"], d["bz"]
    x, y, z = g["x"], g["y"], g["z"]
    jx = np.gradient(bz, y, axis=1) - np.gradient(by, z, axis=0)
    jy = np.gradient(bx, z, axis=0) - np.gradient(bz, x, axis=2)
    j = jx**2 + jy**2
    del jx, jy
    jz = np.gradient(by, x, axis=2) - np.gradient(bx, y, axis=1)
    j += jz**2
    return np.sqrt(j)


def shockfile(t, out=K.OUT_DIR, avecyl=2):
    return os.path.join(out, f"Kink_{K.RUN}_t{t:04d}_shocks_a{avecyl}_db.h5")


def diagnose(t, out=K.OUT_DIR):
    g, d, tp = K.load(t)                       # full interior grid: indices match the files
    j = current(d, g)
    ms = np.sqrt(d["vx"]**2 + d["vy"]**2 + d["vz"]**2)/np.sqrt(K.GAMMA*d["pr"]/d["ro"])
    dx = np.array([g["x"][1] - g["x"][0], g["y"][1] - g["y"][0], g["z"][1] - g["z"][0]])
    res = {}
    with h5py.File(shockfile(t, out), "r") as f:
        for k in TYPES:
            L = np.asarray(f[k]).reshape(-1, 3)
            if not len(L):
                continue
            zz, yy, xx = L.T
            n = np.asarray(f[k + "norm"])           # physical (nx, ny, nz)
            b = np.stack([d["bx"][zz, yy, xx], d["by"][zz, yy, xx], d["bz"][zz, yy, xx]], 1)
            cth = np.abs((b*n).sum(1))/np.linalg.norm(b, axis=1)/np.linalg.norm(n, axis=1)
            th = np.degrees(np.arccos(np.clip(cth, 0, 1)))
            ni = n/dx
            ni /= np.linalg.norm(ni, axis=1)[:, None]
            smp = lambda sg: map_coordinates(d["ro"], np.array([zz + 2*sg*ni[:, 2], yy + 2*sg*ni[:, 1],
                                                                 xx + 2*sg*ni[:, 0]]), order=1, mode="wrap")
            r1, r2 = smp(-1), smp(1)
            jump = np.maximum(r1, r2)/np.minimum(r1, r2)
            res[k + "_thBn"] = th
            res[k + "_rhojump"] = jump
            res[k + "_J"] = j[zz, yy, xx]
            res[k + "_Ms"] = ms[zz, yy, xx]
            res[k + "_shocklike"] = (th < THMAX) & (jump > JUMPMIN)
            if k.startswith("int"):
                m, q = np.asarray(f[k + "mach"]), np.asarray(f[k + "qual"])
                res[k + "_robust"] = (m[:, 2] >= 0.1) & (q[:, 2] > 90)
    fn = shockfile(t, out).replace(".h5", "_diag.h5")
    with h5py.File(fn, "w") as hf:
        for k, v in res.items():
            hf.create_dataset(k, data=v)
        hf.attrs.update(time=tp, thmax=THMAX, jumpmin=JUMPMIN)
    summ = {k: (int(len(res[k + "_thBn"])), int(res[k + "_shocklike"].sum()),
                int(res[k + "_robust"].sum()) if k + "_robust" in res else None)
            for k in TYPES if k + "_thBn" in res}
    print(f"t = {tp:.1f}: (detections, shock-like, robust) {summ}", flush=True)
    return summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="9")
    a = ap.parse_args()
    for t in [int(s) for s in a.times.split(",")]:
        diagnose(t)

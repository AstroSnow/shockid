#!/usr/bin/env python3
"""
Statistics of the slow shocks found in a kink-instability run (run_kink_shockid.py +
kink_shock_diagnostics.py), for the paper.

For every slow detection the fields are sampled 2 cells either side along the (refined)
normal; the denser side is downstream. Reported for the shock-like slow detections
(theta_Bn < 80 deg and rho_2/rho_1 > 1.1) and for all slow detections:
  theta_Bn; rho, p and entropy (p/rho^gamma) jumps; fraction with |B_t| decreasing;
  pre/post slow Mach numbers and pre-shock Alfven and fast Mach numbers (shockid output);
  fraction within NEAR cells of a current sheet |J| > JSHEET, against the volume fraction.

  KINK_RUN=MHD_1 python kink_slow_stats.py --times 23,24,25 --jsheet 8
"""
import argparse
import json
import os

import h5py
import numpy as np
from scipy.ndimage import map_coordinates, binary_dilation

import run_kink_shockid as K
import kink_shock_diagnostics as D

NEAR = 6


def pct(a, q=(25, 50, 75)):
    return [round(float(v), 3) for v in np.percentile(a, q)] if len(a) else None


def stats(t, jsheet):
    g, d, tp = K.load(t)
    dx = np.array([g["x"][1] - g["x"][0], g["y"][1] - g["y"][0], g["z"][1] - g["z"][0]])
    j = D.current(d, g)
    near = binary_dilation(j > jsheet, iterations=NEAR)
    del j
    with h5py.File(D.shockfile(t), "r") as f, h5py.File(D.shockfile(t).replace(".h5", "_diag.h5"), "r") as dg:
        L = np.asarray(f["slow"]).reshape(-1, 3)
        n = np.asarray(f["slownorm"])
        mach = np.asarray(f["slowmach"])
        sl = np.asarray(dg["slow_shocklike"])
        th = np.asarray(dg["slow_thBn"])
        counts = {k: int(len(f[k])) for k in D.TYPES}
        robust_int = int(sum(np.sum(dg[k + "_robust"]) for k in ("int1", "int2", "int3", "int4") if k + "_robust" in dg))
    zz, yy, xx = L.T
    ni = n/dx
    ni /= np.linalg.norm(ni, axis=1)[:, None]

    def samp(var, sg):
        c = np.array([zz + 2*sg*ni[:, 2], yy + 2*sg*ni[:, 1], xx + 2*sg*ni[:, 0]])
        return map_coordinates(var, c, order=1, mode="nearest")
    side = {}
    for sg in (-1, 1):
        s = {v: samp(d[v], sg) for v in ("ro", "pr", "bx", "by", "bz")}
        b = np.stack([s["bx"], s["by"], s["bz"]], 1)
        nhat = n/np.linalg.norm(n, axis=1)[:, None]
        s["bt"] = np.linalg.norm(b - (b*nhat).sum(1)[:, None]*nhat, axis=1)
        side[sg] = s
    post = side[1]["ro"] > side[-1]["ro"]
    up = {k: np.where(post, side[-1][k], side[1][k]) for k in side[1]}
    dn = {k: np.where(post, side[1][k], side[-1][k]) for k in side[1]}
    rj, pj = dn["ro"]/up["ro"], dn["pr"]/up["pr"]
    sj = pj/rj**K.GAMMA
    btdrop = dn["bt"] < up["bt"]
    nr = near[zz, yy, xx]
    out = {"time": tp, "counts": counts, "robust_intermediate": robust_int,
           "volume_fraction_near_sheets": round(float(near.mean()), 4)}
    for lab, m in (("shocklike", sl), ("all_slow", np.ones(len(L), bool))):
        out[lab] = {"n": int(m.sum()), "thBn": pct(th[m]), "rho_jump": pct(rj[m]), "p_jump": pct(pj[m]),
                    "entropy_jump": pct(sj[m]), "frac_Bt_decrease": round(float(btdrop[m].mean()), 3),
                    "Msl_pre": pct(mach[m, 0]), "Msl_post": pct(mach[m, 3]), "MA_pre": pct(mach[m, 1]),
                    "Mf_pre": pct(mach[m, 2]), "frac_near_sheet": round(float(nr[m].mean()), 3),
                    "frac_thBn_gt_85": round(float(np.mean(th[m] > 85)), 3)}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="23,24,25")
    ap.add_argument("--jsheet", type=float, default=8.0)
    a = ap.parse_args()
    res = [stats(int(t), a.jsheet) for t in a.times.split(",")]
    fn = os.path.join(K.OUT_DIR, f"Kink_{K.RUN}_slow_stats.json")
    with open(fn, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))

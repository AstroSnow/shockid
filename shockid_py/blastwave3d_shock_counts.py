#!/usr/bin/env python3
"""
Shock counts through time for the SAMS 3D MHD blast wave (shockid() output written by
SAMS_blastwave_tests_time.py), and a figure for the paper.

Intermediate shocks are also counted after removing detections with pre-shock fast Mach
number below 0.1 (no real flow through the front; the B_n ~ 0 artefact identified in the
Orszag-Tang analysis). The B_t-rotation test cannot be applied: these files store only
[mach_margin, bn_jump] in <type>qual.

Snapshot n is at t = DT*n (SAMS BlastWave3D: t_end = 1.5, 50 outputs).

  python blastwave3d_shock_counts.py --times 1-17 --out <dir>
"""
import argparse
import json
import os

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SHOCK_DIR = "/home/snow/Documents/shockid_dev/shockid_py"
TYPES = ["fast", "slow", "int1", "int2", "int3", "int4"]
COL = {"fast": (0.20, 0.45, 0.85), "slow": (0.85, 0.20, 0.20), "int1": (0.95, 0.75, 0.10),
       "int2": (0.60, 0.30, 0.75), "int3": (0.15, 0.70, 0.35), "int4": (1.00, 0.50, 0.05)}
LAB = {"fast": "fast", "slow": "slow", "int1": r"int1 ($1\to3$)", "int2": r"int2 ($1\to4$)",
       "int3": r"int3 ($2\to3$)", "int4": r"int4 ($2\to4$)"}
DT = 0.03
MFMIN = 0.1


def stats(t, shock_dir):
    fn = os.path.join(shock_dir, f"BlastWave3D_MHD_t_{t:05d}_shocks_full_dbproject.h5")
    out = {"snapshot": t, "time": round(DT*t, 4)}
    with h5py.File(fn, "r") as f:
        for k in TYPES:
            m = np.asarray(f[k + "mach"]).reshape(-1, 6)
            out[k] = int(len(m))
            out[k + "_flow"] = int(np.sum(m[:, 2] >= MFMIN))       # pre-shock M_f >= 0.1
            out[k + "_Mf_med"] = float(np.median(m[:, 2])) if len(m) else None
    return out


def parse_times(s):
    r = []
    for part in s.split(","):
        a, _, b = part.partition("-")
        r += list(range(int(a), int(b or a) + 1))
    return r


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="1-17")
    ap.add_argument("--shock-dir", default=SHOCK_DIR)
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    rows = [stats(t, a.shock_dir) for t in parse_times(a.times)]
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "blastwave3d_shock_counts.json"), "w") as f:
        json.dump(rows, f, indent=1)

    hdr = "snap  t     " + " ".join(f"{k:>8s}" for k in TYPES) + "   " + \
          " ".join(f"{k + '_f':>8s}" for k in TYPES[2:]) + "   Mf_fast"
    print(hdr)
    for r in rows:
        print(f"{r['snapshot']:4d}  {r['time']:.2f}  " + " ".join(f"{r[k]:8d}" for k in TYPES) + "   " +
              " ".join(f"{r[k + '_flow']:8d}" for k in TYPES[2:]) + f"   {r['fast_Mf_med']:.2f}")

    t = np.array([r["time"] for r in rows])
    fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.4), sharex=True)
    for k in TYPES:
        n = np.array([r[k] for r in rows], float)
        axs[0].plot(t, np.where(n > 0, n, np.nan), "-o", ms=3, color=COL[k], label=LAB[k])
    for k in TYPES[2:]:
        n = np.array([r[k + "_flow"] for r in rows], float)
        axs[1].plot(t, np.where(n > 0, n, np.nan), "-o", ms=3, color=COL[k], label=LAB[k])
    axs[0].set_title("all detections", fontsize=10)
    axs[1].set_title(r"intermediate, pre-shock $M_\mathrm{f}\geq 0.1$", fontsize=10)
    for ax in axs:
        ax.set_yscale("log")
        ax.set_xlabel("$t$")
        ax.grid(alpha=0.3, which="both", lw=0.5)
    axs[0].set_ylabel("detected cells")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=6, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(os.path.join(a.out, "blastwave3d_counts.pdf"))
    fig.savefig(os.path.join(a.out, "blastwave3d_counts.png"), dpi=200)

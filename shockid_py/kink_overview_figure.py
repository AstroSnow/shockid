#!/usr/bin/env python3
"""
Combine the kink 3D renders (render_kink_shocks.py) into one figure. Each run is a column;
for each time there are two rows: all detections, and shock-like detections only, with the
|J| = 5 current sheets.

  python kink_overview_figure.py --runs MHD_0:6,8,9,10 MHD_1:23,24,25
"""
import argparse
import json
import os

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from render_blastwave3d_shocks import STYLE
from render_kink_shocks import JISO

TYPES = ["fast", "slow", "int1", "int2", "int3", "int4"]
FIGDIR = "/home/snow/Documents/shockid_dev/shock_figures"
SHOCKDIR = "/home/snow/Documents/shockid_dev"


def render_path(run, view, t, suffix=""):
    return os.path.join(FIGDIR, f"kink_{run}", f"kink3d_{view}{suffix}_{t:04d}.png")


def diag_path(run, t):
    return os.path.join(SHOCKDIR, f"kink_{run}_shocks", f"Kink_{run}_t{t:04d}_shocks_a2_db_diag.h5")


def crop(im, pad=6):
    m = np.any(im[..., :3] < 0.97, axis=-1)
    r, c = np.where(m)
    return (max(r.min() - pad, 0), r.max() + pad, max(c.min() - pad, 0), c.max() + pad)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", default=["MHD_0:6,8,9,10"],
                    help="run:times[:jiso] entries, one column per run (jiso: |J| level of the renders)")
    ap.add_argument("--out", default=None, help="output png (default: in the figure folder)")
    ap.add_argument("--types", default=None, help="comma-separated types, matching render_kink_shocks.py --types")
    a = ap.parse_args()
    spec = [r.split(":") for r in a.runs]
    runs = [(p[0], [int(s) for s in p[1].split(",")]) for p in spec]
    jiso = {p[0]: float(p[2]) if len(p) > 2 else JISO for p in spec}
    types = TYPES if a.types is None else a.types.split(",")
    suffix = "" if a.types is None else "_" + "_".join(types)
    imgs = {(run, v, t): plt.imread(render_path(run, v, t, suffix))
            for run, times in runs for t in times for v in ("all", "shocklike")}
    boxes = np.array([crop(i) for i in imgs.values()])
    r0, r1, c0, c1 = boxes[:, 0].min(), boxes[:, 1].max(), boxes[:, 2].min(), boxes[:, 3].max()
    h, w = r1 - r0, c1 - c0
    nrow = 2*max(len(times) for _, times in runs)
    ncol = len(runs)
    fig, axs = plt.subplots(nrow, ncol, figsize=(9*ncol, 9*h/w*nrow + 1.2), squeeze=False)
    for ax in axs.ravel():
        ax.axis("off")
    counts = {}
    for c, (run, times) in enumerate(runs):
        axs[0, c].set_title(run.replace("_", " "), fontsize=12, pad=14)
        counts[run] = {}
        for i, t in enumerate(times):
            with h5py.File(diag_path(run, t), "r") as dg:
                tp = float(dg.attrs["time"])
                n = {k: (int(len(dg[k + "_thBn"])), int(np.sum(dg[k + "_shocklike"])))
                     for k in types if k + "_thBn" in dg}
            counts[run][f"{tp:.0f}"] = n
            tot = sum(v[0] for v in n.values())
            sl = sum(v[1] for v in n.values())
            for j, v in enumerate(("all", "shocklike")):
                ax = axs[2*i + j, c]
                ax.imshow(imgs[(run, v, t)][r0:r1, c0:c1])
                what = "detections" if a.types is None else " + ".join(types) + " detections"
                lab = f"all {tot:,} {what}" if v == "all" else f"{sl:,} shock-like {what}"
                ax.text(0.0, 1.0, f"t = {tp:.0f}: {lab}", transform=ax.transAxes, fontsize=9, va="bottom")
    jl = ", ".join(f"{jiso[r]:g} ({r.replace('_', ' ')})" for r, _ in runs) if len(set(jiso.values())) > 1 else f"{list(jiso.values())[0]:g}"
    hnd = [Patch(color=(0.95, 0.6, 0.2), alpha=0.5, label=rf"$|\mathbf{{J}}| = $ {jl}")]
    hnd += [Line2D([], [], ls="", marker="o", ms=6, color=STYLE[k][1], label=f"{k} (shock-like)")
            for k in (("slow", "int3") if a.types is None else types)]
    other = "other detections" if a.types is None else "other " + " + ".join(types) + " detections"
    hnd += [Line2D([], [], ls="", marker=".", color="0.7", label=other + r" ($\theta_{Bn}\approx 90^\circ$)")]
    fig.legend(handles=hnd, loc="lower center", ncol=4, frameon=False, fontsize=10)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    name = "_".join(r for r, _ in runs) + suffix
    out = a.out or os.path.join(FIGDIR, f"kink3d_overview_{name}.png")
    fig.savefig(out, dpi=200)
    with open(out.replace(".png", "_counts.json"), "w") as f:
        json.dump(counts, f, indent=1)
    print(json.dumps(counts))
    print("written", out)

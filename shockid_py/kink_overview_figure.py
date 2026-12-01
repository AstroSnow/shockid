#!/usr/bin/env python3
"""
Combine the kink 3D renders (render_kink_shocks.py) into one figure: for each time, all
detections (top) and shock-like detections only (bottom), with the |J| = 5 current sheets.

  python kink_overview_figure.py --times 6,8,9,10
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

import kink_shock_diagnostics as D
from render_blastwave3d_shocks import STYLE
from render_kink_shocks import OUT, JISO


def crop(im, pad=6):
    m = np.any(im[..., :3] < 0.97, axis=-1)
    r, c = np.where(m)
    return (max(r.min() - pad, 0), r.max() + pad, max(c.min() - pad, 0), c.max() + pad)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="6,8,9,10")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    times = [int(s) for s in a.times.split(",")]
    imgs = {(v, t): plt.imread(os.path.join(a.out, f"kink3d_{v}_{t:04d}.png"))
            for v in ("all", "shocklike") for t in times}
    boxes = np.array([crop(i) for i in imgs.values()])
    r0, r1, c0, c1 = boxes[:, 0].min(), boxes[:, 1].max(), boxes[:, 2].min(), boxes[:, 3].max()
    rows = [(t, v) for t in times for v in ("all", "shocklike")]
    h, w = r1 - r0, c1 - c0
    fig, axs = plt.subplots(len(rows), 1, figsize=(10, 10*h/w*len(rows) + 0.8))
    counts = {}
    for ax, (t, v) in zip(np.atleast_1d(axs), rows):
        ax.imshow(imgs[(v, t)][r0:r1, c0:c1])
        ax.axis("off")
        with h5py.File(D.shockfile(t).replace(".h5", "_diag.h5"), "r") as dg:
            tp = dg.attrs["time"]
            n = {k: (int(len(dg[k + "_thBn"])), int(np.sum(dg[k + "_shocklike"]))) for k in D.TYPES if k + "_thBn" in dg}
        counts[f"{tp:.0f}"] = n
        tot = sum(c[0] for c in n.values())
        sl = sum(c[1] for c in n.values())
        lab = (f"all {tot:,} detections" if v == "all" else f"{sl:,} shock-like detections")
        ax.text(0.0, 1.0, f"t = {tp:.0f}: {lab}", transform=ax.transAxes, fontsize=9, va="bottom")
    hnd = [Patch(color=(0.95, 0.6, 0.2), alpha=0.5, label=rf"$|\mathbf{{J}}| = {JISO:g}$")]
    hnd += [Line2D([], [], ls="", marker="o", ms=6, color=STYLE[k][1], label=f"{k} (shock-like)") for k in ("slow", "int3")]
    hnd += [Line2D([], [], ls="", marker=".", color="0.7", label=r"other detections ($\theta_{Bn}\approx 90^\circ$)")]
    fig.legend(handles=hnd, loc="lower center", ncol=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(a.out, "kink3d_overview.png"), dpi=200)
    with open(os.path.join(a.out, "kink_counts.json"), "w") as f:
        json.dump(counts, f, indent=1)
    print(json.dumps(counts))

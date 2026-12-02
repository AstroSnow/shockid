#!/usr/bin/env python3
"""
Paper figure for the 3D MHD blast wave: rows = views (all shocks, cutaway, fast-shock Mach
number), columns = snapshots. Composes the PNGs written by render_blastwave3d_shocks.py.

  python blastwave3d_paper_figure.py --snaps 2,5,9,15 --out ../ShockID3D/Figures/blastwave3D
"""
import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import render_blastwave3d_shocks as R

ROWS = [("all", "all shocks"), ("cutaway", r"cutaway, $\log_{10}\rho$"), ("fastmach", r"fast shocks, $M_\mathrm{f}$")]
DT = 0.03


def common_crop(imgs, pad=12):
    """Bounding box of non-background pixels over all images."""
    mask = np.zeros(imgs[0].shape[:2], bool)
    for im in imgs:
        mask |= np.any(im[..., :3] < 0.97, axis=-1)
    rows, cols = np.where(mask)
    return (max(rows.min() - pad, 0), rows.max() + pad, max(cols.min() - pad, 0), cols.max() + pad)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", default="2,5,9,15")
    ap.add_argument("--render-dir", default=R.OUT_DIR)
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    snaps = [int(s) for s in a.snaps.split(",")]
    imgs = {(v, t): plt.imread(os.path.join(a.render_dir, f"shocks3d_{v}_{t:05d}.png"))
            for v, _ in ROWS for t in snaps}
    r0, r1, c0, c1 = common_crop(list(imgs.values()))
    h, w = r1 - r0, c1 - c0

    ncol, nrow = len(snaps), len(ROWS)
    pw = 1.75                                   # panel width, inches
    fig = plt.figure(figsize=(pw*ncol + 1.35, pw*h/w*nrow + 0.75))
    gs = fig.add_gridspec(nrow, ncol + 1, width_ratios=[1]*ncol + [0.62], wspace=0.0, hspace=0.04,
                          left=0.04, right=0.99, top=0.95, bottom=0.02)
    letters = iter("abcdefghijklmnopqrstuvwxyz")
    for i, (v, lab) in enumerate(ROWS):
        for j, t in enumerate(snaps):
            ax = fig.add_subplot(gs[i, j])
            ax.imshow(imgs[(v, t)][r0:r1, c0:c1], interpolation="lanczos")
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            ax.text(0.98, 0.98, f"({next(letters)})", transform=ax.transAxes, fontsize=8, va="top", ha="right")
            if i == 0:
                ax.set_title(rf"$t = {DT*t:.2f}$", fontsize=9)
            if j == 0:
                ax.set_ylabel(lab, fontsize=9)
    # legend (rows 0-1) with the projected B0 direction below it, and Mach colour bar (row 2)
    lax = fig.add_subplot(gs[0:2, ncol])
    lax.axis("off")
    hnd = [Line2D([], [], ls="", marker="o", ms=5, color=rgb, label=l) for l, rgb in R.STYLE.values()]
    lax.legend(handles=hnd, loc="center left", frameon=False, fontsize=7.5, handletextpad=0.3)
    # B0 direction in a square inset, so that its angle on the page matches the renders
    fw, fh = fig.get_size_inches()
    lb = lax.get_position()
    side = 0.55                                   # inches
    bax = fig.add_axes([lb.x0 + 0.1*lb.width, lb.y0 + 0.02, side/fw, side/fh])
    bax.axis("off")
    R.draw_b0(bax, x0=0.75, y0=0.15, L=0.6, fs=8)
    bax.text(0.5, -0.05, "(projected)", transform=bax.transAxes, fontsize=6.5,
             ha="center", va="top")
    cax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    bb = fig.add_subplot(gs[2, ncol]).get_position()
    fig.axes[-1].remove()
    cax.set_position([bb.x0 + 0.01, bb.y0 + 0.02, 0.012, bb.height - 0.04])
    cb = R.mach_colorbar(fig, cax=cax)
    cb.set_label(r"pre-shock $M_\mathrm{f}$", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    os.makedirs(a.out, exist_ok=True)
    fig.savefig(os.path.join(a.out, "blastwave3d_shocks.png"), dpi=300)
    fig.savefig(os.path.join(a.out, "blastwave3d_shocks.pdf"), dpi=300)
    print("cropped panel", h, "x", w, "px; written to", a.out)

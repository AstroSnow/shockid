#!/usr/bin/env python3
"""
Zoom on a reconnection site in the MHD kink-instability simulation, with the shocks found
there by shockid (run_kink_shockid.py + kink_shock_diagnostics.py).

  (a) 3D close-up: |J| = JISO current sheet, M_s = MSISO surface bounding the supersonic outflow,
      field lines threading the sheet, detections in the box (shock-like as coloured spheres,
      the remaining B_n ~ 0 detections as grey dots)
  (b) slice z = zc: density, in-plane field lines, detections within +-1 cell of the slice
  (c) the same slice: |J|
  (d) the same slice: sonic Mach number and in-plane velocity
  (e) normal profiles across the shock-like detections in the slice

  python kink_zoom_figure.py --t 6 --centre 0.07 0.0 0.62 --half 0.6 0.6 1.5
"""
import argparse
import os

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import vtk
from vtkmodules.util.numpy_support import numpy_to_vtk

import run_kink_shockid as K
import kink_shock_diagnostics as D
from render_blastwave3d_shocks import points_actor, outline_actor, STYLE
from render_kink_shocks import image_actor_iso, render, OUT, JISO
from shockid import shockLine

NPROF = 3          # number of normal profiles shown in (e), (f)
MSISO = 1.2        # sonic Mach number of the surface drawn around the outflow jet


def load_box(t, centre, half):
    """Primitive variables on the box centre +- half (physical units), full-grid index offsets."""
    with h5py.File(os.path.join(K.DATA_DIR, f"t{t:04d}.h5"), "r") as f:
        g = {a: np.asarray(f[a + "grid"][K.MARGIN:-K.MARGIN], dtype=np.float64) for a in "xyz"}
        idx = {a: np.where(np.abs(g[a] - c) <= h)[0] for a, c, h in zip("xyz", centre, half)}
        s = tuple(slice(K.MARGIN + idx[a][0], K.MARGIN + idx[a][-1] + 1) for a in "zyx")
        ro = np.asarray(f["ro_p"][s], dtype=np.float64)
        d = {"ro": ro}
        for c in "xyz":
            d["v" + c] = np.asarray(f["m" + c + "_p"][s], dtype=np.float64)/ro
            d["b" + c] = np.asarray(f["b" + c][s], dtype=np.float64)
        ke = 0.5*ro*(d["vx"]**2 + d["vy"]**2 + d["vz"]**2)
        b2 = d["bx"]**2 + d["by"]**2 + d["bz"]**2
        d["pr"] = (K.GAMMA - 1.0)*(np.asarray(f["en_p"][s], dtype=np.float64) - ke - 0.5*b2)
    gb = {a: g[a][idx[a]] for a in "xyz"}
    off = np.array([idx["z"][0], idx["y"][0], idx["x"][0]])
    return gb, d, off


def detections_in_box(t, off, shape):
    """Detections inside the box, as box indices, with their shock-like / robust flags."""
    out = {}
    with h5py.File(D.shockfile(t), "r") as f, h5py.File(D.shockfile(t).replace(".h5", "_diag.h5"), "r") as dg:
        for k in D.TYPES:
            L = np.asarray(f[k]).reshape(-1, 3) - off
            inb = np.all((L >= 0) & (L < np.array(shape)), axis=1)
            sl = np.asarray(dg[k + "_shocklike"])[inb] if k + "_shocklike" in dg else np.zeros(inb.sum(), bool)
            rb = np.asarray(dg[k + "_robust"])[inb] if k + "_robust" in dg else np.zeros(inb.sum(), bool)
            th = np.asarray(dg[k + "_thBn"])[inb] if k + "_thBn" in dg else np.zeros(inb.sum())
            out[k] = (L[inb], sl, rb, th)
    return out


def vtk_vectors(g, d, names):
    img = vtk.vtkImageData()
    nz, ny, nx = d[names[0]].shape
    img.SetDimensions(nx, ny, nz)
    img.SetOrigin(g["x"][0], g["y"][0], g["z"][0])
    img.SetSpacing(g["x"][1] - g["x"][0], g["y"][1] - g["y"][0], g["z"][1] - g["z"][0])
    vec = np.stack([d[n].ravel() for n in names], 1)
    arr = numpy_to_vtk(np.ascontiguousarray(vec, dtype=np.float32), deep=True)
    arr.SetName("B")
    img.GetPointData().SetVectors(arr)
    return img


def fieldline_actor(g, d, seeds):
    img = vtk_vectors(g, d, ("bx", "by", "bz"))
    pts = vtk.vtkPoints()
    for p in seeds:
        pts.InsertNextPoint(*p)
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    st = vtk.vtkStreamTracer()
    st.SetInputData(img)
    st.SetSourceData(pd)
    st.SetIntegrationDirectionToBoth()
    st.SetMaximumPropagation(10.0)
    st.SetIntegratorTypeToRungeKutta45()
    tube = vtk.vtkTubeFilter()
    tube.SetInputConnection(st.GetOutputPort())
    tube.SetRadius(0.004)
    tube.SetNumberOfSides(8)
    m = vtk.vtkPolyDataMapper()
    m.SetInputConnection(tube.GetOutputPort())
    m.ScalarVisibilityOff()
    a = vtk.vtkActor()
    a.SetMapper(m)
    a.GetProperty().SetColor(0.25, 0.25, 0.3)
    a.GetProperty().SetOpacity(0.8)
    return a


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--t", type=int, default=6)
    ap.add_argument("--centre", type=float, nargs=3, default=[0.1, 0.2, 0.62])
    ap.add_argument("--half", type=float, nargs=3, default=[0.45, 0.45, 0.6])
    ap.add_argument("--zslice", type=float, default=None, help="z of the 2D slice (default: centre)")
    ap.add_argument("--msiso", type=float, default=MSISO, help="sonic Mach number of the 3D outflow surface")
    ap.add_argument("--jiso", type=float, default=JISO, help="|J| of the 3D current-sheet surface")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--types", default=None, help="comma-separated shock types to show, e.g. slow")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t = a.t
    g, d, off = load_box(t, a.centre, a.half)
    x, y, z = g["x"], g["y"], g["z"]
    with h5py.File(os.path.join(K.DATA_DIR, "time.h5"), "r") as f:
        tp = float(np.asarray(f["time"])[t])
    j = D.current(d, g)
    cs = np.sqrt(K.GAMMA*d["pr"]/d["ro"])
    ms = np.sqrt(d["vx"]**2 + d["vy"]**2 + d["vz"]**2)/cs
    det = detections_in_box(t, off, d["ro"].shape)
    tag = f"t{t:04d}_x{a.centre[0]:+.2f}_y{a.centre[1]:+.2f}_z{a.centre[2]:+.2f}"
    shown = ["slow", "int3", "int4"]
    if a.types is not None:
        shown = a.types.split(",")
        det = {k: v for k, v in det.items() if k in shown}
        tag += "_" + "_".join(shown)

    # ---------------- (a) 3D close-up
    bounds = (x[0], x[-1], y[0], y[-1], z[0], z[-1])
    spacing = (x[1] - x[0], y[1] - y[0], z[1] - z[0])
    acts = [outline_actor(bounds),
            image_actor_iso(j, (x[0], y[0], z[0]), spacing, a.jiso, (0.95, 0.6, 0.2), 0.45),
            image_actor_iso(ms, (x[0], y[0], z[0]), spacing, a.msiso, (0.3, 0.55, 0.95), 0.3)]
    # field lines seeded on a line across the strongest part of the sheet at the slice
    zc = a.centre[2] if a.zslice is None else a.zslice
    kz = int(np.argmin(np.abs(z - zc)))
    jy, jx = np.unravel_index(np.argmax(j[kz]), j[kz].shape)
    seeds = [(x[jx] + s, y[jy] + s*0.3, z[kz]) for s in np.linspace(-0.25, 0.25, 9)]
    acts.append(fieldline_actor(g, d, seeds))
    for k, (L, sl, rb, th) in det.items():
        if not len(L):
            continue
        xyz = np.c_[x[L[:, 2]], y[L[:, 1]], z[L[:, 0]]]
        if (~sl & ~rb).any():
            acts.append(points_actor(xyz[~sl & ~rb], (0.75, 0.75, 0.75), size=2, spheres=False))
        if sl.any():
            acts.append(points_actor(xyz[sl], STYLE[k][1], size=16))
        if rb.any():
            acts.append(points_actor(xyz[rb], (0.95, 0.75, 0.10), size=15))
    cen = np.array([(bounds[2*i] + bounds[2*i + 1])/2 for i in range(3)])
    f3d = os.path.join(a.out, f"zoom3d_{tag}.png")
    # parallel view mostly down the rope axis, so the reconnection plane faces the viewer
    render(acts, f3d, cen, cen + np.array([1.6, 1.3, 4.0]), (0, 1, 0), size=(1400, 1400),
           parallel=1.0, fit=0.85, axes=bounds, fontsize=60)

    # ---------------- (b)-(d) slice, (e) profiles
    fig = plt.figure(figsize=(15, 10.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.25, wspace=0.28)
    ax3 = fig.add_subplot(gs[0, 0])
    im3 = plt.imread(f3d)
    m = np.any(im3[..., :3] < 0.97, axis=-1)
    r_, c_ = np.where(m)
    ax3.imshow(im3[max(r_.min() - 10, 0):r_.max() + 10, max(c_.min() - 10, 0):c_.max() + 10])
    ax3.axis("off")
    ax3.set_title(f"(a) 3D close-up, t = {tp:.0f}", fontsize=10)
    xs, ys = np.linspace(x[0], x[-1], len(x)), np.linspace(y[0], y[-1], len(y))
    bx, by = d["bx"][kz], d["by"][kz]
    panels = [("(b) density", d["ro"][kz], "gray", None),
              (r"(c) $|\mathbf{J}|$", j[kz], "inferno", (0, 9)),
              (r"(d) sonic Mach number, $\mathbf{v}_\perp$", ms[kz], "viridis", (0, 1.5))]
    slice_pts = []
    for i, (title, img, cmap, lim) in enumerate(panels):
        ax = fig.add_subplot(gs[0, i + 1] if i < 2 else gs[1, 0])
        pm = ax.pcolormesh(x, y, img, cmap=cmap, shading="auto",
                           vmin=None if lim is None else lim[0], vmax=None if lim is None else lim[1])
        plt.colorbar(pm, ax=ax, shrink=0.85)
        ax.streamplot(xs, ys, bx, by, color="w" if i else "k", density=1.3, linewidth=0.5, arrowsize=0.5)
        if i == 2:
            q = 6
            ax.quiver(x[::q], y[::q], d["vx"][kz][::q, ::q], d["vy"][kz][::q, ::q], color="w", scale=8, width=0.003)
        for k, (L, sl, rb, th) in det.items():
            near = np.abs(L[:, 0] - kz) <= 1
            if not near.any():
                continue
            o = near & ~sl & ~rb
            ax.plot(x[L[o, 2]], y[L[o, 1]], ".", ms=2.5, color="0.6" if i else "0.85")
            s_ = near & sl
            ax.plot(x[L[s_, 2]], y[L[s_, 1]], "o", ms=5, mfc=STYLE[k][1], mec="k", mew=0.5)
            if i == 0:
                slice_pts += [(k, l) for l in L[s_]]
        ax.set_aspect("equal")
        ax.set_xlabel("x"); ax.set_ylabel("y")
        ax.set_title(f"{title}, z = {z[kz]:.2f}", fontsize=10)
    hnd = [Line2D([], [], ls="", marker="o", ms=6, mfc=STYLE[k][1], mec="k", label=f"{k} (shock-like)") for k in shown]
    other = "other detections" if len(shown) > 1 else f"other {shown[0]} detections"
    hnd.append(Line2D([], [], ls="", marker=".", color="0.6", label=other + r" ($B_n\approx 0$)"))
    fig.legend(handles=hnd, loc="upper center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.955))

    # (e) profiles across up to 4 shock-like detections in the slice
    axp = [fig.add_subplot(gs[1, c]) for c in (1, 2)]
    ds = dict(d, xgrid=x, ygrid=y, zgrid=z)
    # profiles of the NPROF shock-like detections in the slice with the largest density jump
    lines = [(k, l, shockLine(l, ds, avecyl=6, ndim=3)) for k, l in slice_pts]
    jump = lambda ld: max(ld["normarr"]["ro"][0], ld["normarr"]["ro"][-1])/min(ld["normarr"]["ro"][0], ld["normarr"]["ro"][-1])
    lines.sort(key=lambda e: -jump(e[2]))
    for n_, (k, l, ld) in enumerate(lines[:NPROF]):
        na, s = ld["normarr"], np.arange(-6, 7)
        c = plt.cm.tab10(n_)
        axp[0].plot(s, na["ro"]/na["ro"][0], "-", color=c, label=f"{k} ({x[l[2]]:.2f}, {y[l[1]]:.2f})")
        axp[0].plot(s, na["pr"]/na["pr"][0], "--", color=c)
        axp[1].plot(s, np.abs(na["bperp"]), ":", color=c)
        axp[1].plot(s, np.sqrt(np.asarray(na["bx"])**2 + np.asarray(na["by"])**2 + np.asarray(na["bz"])**2
                               - np.asarray(na["bperp"])**2), "-", color=c)
    axp[0].set_title(r"(e) along the normal: $\rho/\rho_0$ (solid), $p/p_0$ (dashed)", fontsize=10)
    axp[1].set_title(r"(f) $|B_t|$ (solid), $|B_n|$ (dotted)", fontsize=10)
    for ax in axp:
        ax.set_xlabel("cells along normal")
        ax.axvline(0, color="0.7", lw=0.5)
    if slice_pts:
        axp[0].legend(fontsize=7)
    fz = os.path.join(a.out, f"zoom_{tag}.png")
    fig.savefig(fz, dpi=150, bbox_inches="tight")
    summ = {k: (len(v[0]), int(v[1].sum()), int(v[2].sum())) for k, v in det.items()}
    print(f"t = {tp:.0f}, box {bounds}: (detections, shock-like, robust) {summ}; slice z = {z[kz]:.2f}, "
          f"{len(slice_pts)} shock-like in slice; Ms max in box {ms.max():.2f}, |J| max {j.max():.1f}")
    print("written", f3d, fz)

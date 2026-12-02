#!/usr/bin/env python3
"""
3D renders of the shocks detected in the MHD kink-instability simulation (run_kink_shockid.py
+ kink_shock_diagnostics.py), with the current sheets (|J| = JISO isosurface) for context.

Per snapshot (in --out):
  kink3d_all_NNNN.png        every detection: shock-like ones as spheres coloured by type,
                             the remaining (quasi-perpendicular, B_n ~ 0) ones as faint grey dots
  kink3d_shocklike_NNNN.png  shock-like detections and robust intermediate shocks only
The view looks across the flux rope with its axis (z) horizontal; only |x|, |y| <= XY of the
4 x 4 x 20 domain is shown (the plasma outside the rope is at rest).

  python render_kink_shocks.py --times 6,8,9,10
"""
import argparse
import os

import h5py
import numpy as np
import vtk
from vtkmodules.util.numpy_support import numpy_to_vtk

import run_kink_shockid as K
import kink_shock_diagnostics as D
from render_blastwave3d_shocks import points_actor, outline_actor, STYLE, add_axes

OUT = f"/home/snow/Documents/shockid_dev/shock_figures/kink_{K.RUN}"
XY = 1.3
JISO = 5.0
SIZE = (2400, 760)


def image_actor_iso(vol, origin, spacing, level, rgb, opacity):
    img = vtk.vtkImageData()
    img.SetDimensions(vol.shape[2], vol.shape[1], vol.shape[0])
    img.SetOrigin(*origin)
    img.SetSpacing(*spacing)
    img.GetPointData().SetScalars(numpy_to_vtk(np.ascontiguousarray(vol, dtype=np.float32).ravel(), deep=True))
    fe = vtk.vtkFlyingEdges3D()
    fe.SetInputData(img)
    fe.SetValue(0, level)
    fe.ComputeNormalsOn()
    m = vtk.vtkPolyDataMapper()
    m.SetInputConnection(fe.GetOutputPort())
    m.ScalarVisibilityOff()
    a = vtk.vtkActor()
    a.SetMapper(m)
    p = a.GetProperty()
    p.SetColor(*rgb)
    p.SetOpacity(opacity)
    p.SetSpecular(0.1)
    return a


def render(actors, fname, focal, campos, viewup=(0, 1, 0), size=SIZE, angle=20, parallel=None,
           fit=None, axes=None, fontsize=26):
    """fit: if a zoom factor is given, frame all actors (ResetCamera) and apply that zoom.
    axes: box bounds to label with minimal x, y, z axes (see add_axes)."""
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for a in actors:
        ren.AddActor(a)
    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.SetSize(*size)
    win.SetMultiSamples(0)
    win.SetAlphaBitPlanes(1)
    win.AddRenderer(ren)
    ren.SetUseDepthPeeling(1)
    ren.SetMaximumNumberOfPeels(40)
    ren.SetOcclusionRatio(0.0)
    cam = ren.GetActiveCamera()
    cam.SetFocalPoint(*focal)
    cam.SetPosition(*campos)
    cam.SetViewUp(*viewup)
    cam.SetViewAngle(angle)
    if parallel is not None:
        cam.ParallelProjectionOn()
        cam.SetParallelScale(parallel)
    if fit is not None:
        ren.ResetCamera()
        cam.Zoom(fit)
    ren.ResetCameraClippingRange()
    win.Render()
    if axes is not None:
        add_axes(ren, win, axes, fontsize=fontsize)
        win.Render()
    w2i = vtk.vtkWindowToImageFilter()
    w2i.SetInput(win)
    w2i.ReadFrontBufferOff()
    w2i.Update()
    wr = vtk.vtkPNGWriter()
    wr.SetFileName(fname)
    wr.SetInputConnection(w2i.GetOutputPort())
    wr.Write()
    win.Finalize()


def load_points(t):
    """Physical coordinates of the detections and their diagnostic flags."""
    with h5py.File(os.path.join(K.DATA_DIR, f"t{t:04d}.h5"), "r") as f:
        g = {a: np.asarray(f[a + "grid"][K.MARGIN:-K.MARGIN], dtype=np.float64) for a in "xyz"}
    pts = {}
    with h5py.File(D.shockfile(t), "r") as f, \
            h5py.File(D.shockfile(t).replace(".h5", "_diag.h5"), "r") as dg:
        for k in D.TYPES:
            L = np.asarray(f[k]).reshape(-1, 3)
            xyz = np.c_[g["x"][L[:, 2]], g["y"][L[:, 1]], g["z"][L[:, 0]]]
            sl = np.asarray(dg[k + "_shocklike"]) if k + "_shocklike" in dg else np.zeros(len(L), bool)
            rb = np.asarray(dg[k + "_robust"]) if k + "_robust" in dg else np.zeros(len(L), bool)
            pts[k] = (xyz, sl, rb)
    return g, pts


def current_volume(t, step=2):
    """|J| on |x|,|y| <= XY, subsampled by `step` for the isosurface."""
    g, d, tp = K.load(t, xyhalf=XY)
    j = D.current(d, g)
    # max-pool rather than subsample: the sheets are only 1-2 cells thick
    nz, ny, nx = (np.array(j.shape)//step)*step
    j = j[:nz, :ny, :nx].reshape(nz//step, step, ny//step, step, nx//step, step).max(axis=(1, 3, 5))
    origin = tuple(a[0] + 0.5*(step - 1)*(a[1] - a[0]) for a in (g["x"], g["y"], g["z"]))
    spacing = tuple(step*(a[1] - a[0]) for a in (g["x"], g["y"], g["z"]))
    return j, origin, spacing, tp


def render_snapshot(t, out, jiso=JISO, types=None):
    """types: shock types to draw (default all); a subset adds e.g. _slow to the file names."""
    types = list(D.TYPES) if types is None else types
    suffix = "" if set(types) == set(D.TYPES) else "_" + "_".join(types)
    g, pts = load_points(t)
    j, origin, spacing, tp = current_volume(t)
    dzc = g["z"][1] - g["z"][0]
    zlo, zhi = g["z"][0] - dzc/2, g["z"][-1] + dzc/2       # cell edges: the domain is -10 <= z <= 10
    bounds = (-XY, XY, -XY, XY, zlo, zhi)
    focal = (0.0, 0.0, 0.0)
    campos = (16.0, 30.0, 4.0)                  # mostly along +y, rope axis (z) horizontal
    viewup = (1.0, 0.0, 0.0)
    sheets = lambda: image_actor_iso(j, origin, spacing, jiso, (0.95, 0.6, 0.2), 0.35)
    counts = {}
    for view in ("all", "shocklike"):
        acts = [outline_actor(bounds), sheets()]
        for k in types:
            xyz, sl, rb = pts[k]
            counts[k] = (len(xyz), int(sl.sum()), int(rb.sum()))
            if not len(xyz):
                continue
            if view == "all" and (~sl & ~rb).any():
                a = points_actor(xyz[~sl & ~rb], (0.72, 0.72, 0.72), size=1.5, spheres=False)
                acts.append(a)
            if sl.any():
                acts.append(points_actor(xyz[sl], STYLE[k][1], size=9))
            if rb.any():
                acts.append(points_actor(xyz[rb], (0.95, 0.75, 0.10), size=12))
        render(acts, os.path.join(out, f"kink3d_{view}{suffix}_{t:04d}.png"), focal, campos, viewup,
               parallel=3.75, axes=bounds, fontsize=36)
    return tp, counts


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--times", default="9")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--jiso", type=float, default=JISO,
                    help="|J| of the current-sheet isosurface (MHD_1: 8, as |J| = 5 also outlines the rope)")
    ap.add_argument("--types", default=None, help="comma-separated shock types to draw, e.g. slow")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for t in [int(s) for s in a.times.split(",")]:
        tp, c = render_snapshot(t, a.out, a.jiso, None if a.types is None else a.types.split(","))
        print(f"t = {tp:.1f}: (detections, shock-like, robust) {c}", flush=True)

#!/usr/bin/env python3
"""
3D renders of the shocks detected by shockid() in the SAMS 3D MHD blast-wave run.

Input
  diagnostics_NNNNN.h5                       : simulation output (only the cell-centre mesh
                                               and two density slices are read)
  BlastWave3D_MHD_t_NNNNN_shocks_full_dbproject.h5
                                             : shockid() output, shock locations as [z,y,x]
                                               cell indices + Mach numbers, as written by
                                               SAMS_blastwave_tests_time.py

Output (per snapshot, in --out)
  shocks3d_all_NNNNN.png       all shocks coloured by type
  shocks3d_cutaway_NNNNN.png   octant (x>0, z>0) removed, density on the cut planes
  shocks3d_nonfast_NNNNN.png   slow + intermediate shocks only
  shocks3d_fastmach_NNNNN.png  fast shocks coloured by upstream fast Mach number
  panel_NNNNN.png              the four views combined with legend / colour bar
plus montage_<view>.png and anim_<view>.mp4 over all snapshots.

Rendering is off-screen VTK (no pyvista needed); annotation is matplotlib.

Example
  python render_blastwave3d_shocks.py --times 1-17 --nproc 6
"""
import argparse
import os
import subprocess
from multiprocessing import Pool

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.lines import Line2D
import vtk
from vtkmodules.util.numpy_support import numpy_to_vtk

DATA_DIR = "/home/snow/Documents/SAMS/SAMS_testdata/BlastWave3D_MHD"
SHOCK_DIR = "/home/snow/Documents/shockid_dev/shockid_py"
OUT_DIR = "/home/snow/Documents/shockid_dev/shock_figures/blastwave3d_renders"

# shock type -> (label, RGB). fast blue / slow red as in the 2D plots; the
# intermediate shocks get distinct colours so the classification is visible.
STYLE = {
    "fast": ("fast",            (0.20, 0.45, 0.85)),
    "slow": ("slow",            (0.85, 0.20, 0.20)),
    "int1": ("int1 (1-3)",      (0.95, 0.75, 0.10)),
    "int2": ("int2 (1-4)",      (0.60, 0.30, 0.75)),
    "int3": ("int3 (2-3)",      (0.15, 0.70, 0.35)),
    "int4": ("int4 (2-4)",      (1.00, 0.50, 0.05)),
}
NONFAST = ["slow", "int1", "int2", "int3", "int4"]
VIEWS = ["all", "cutaway", "nonfast", "fastmach"]
MACH_RANGE = (1.03, 3.5)          # fast Mach colour range; coloured by log10(M-1)
LOGM = (np.log10(MACH_RANGE[0] - 1), np.log10(MACH_RANGE[1] - 1))
MACH_CMAP = "plasma"
AXES_FONT = 46          # px; the renders are reduced ~4x in the paper figure
B0 = np.array([1.0, 1.0, 1.0])/np.sqrt(3.0)
# camera offset from the domain centre; the cutaway removes the octant facing it
CAM = np.array([3.1, 1.35, -1.75])
SX, SZ = np.sign(CAM[0]), np.sign(CAM[2])
CUTOFF = 2.5                       # cut planes sit this many cells inside the kept material
SLAB = 2.0                         # cutaway keeps shocks this many cells in front of the planes


###############################################################################
def load_mesh(t, data_dir):
    with h5py.File(os.path.join(data_dir, f"diagnostics_{t:05d}.h5"), "r") as f:
        return [np.asarray(f["MeshCC/" + a]) for a in "xyz"]


def load_shocks(t, shock_dir, x, y, z):
    """Shock positions in physical coordinates (N,3 as x,y,z) per type, + fast Mach."""
    fn = os.path.join(shock_dir, f"BlastWave3D_MHD_t_{t:05d}_shocks_full_dbproject.h5")
    out = {}
    with h5py.File(fn, "r") as f:
        for k in STYLE:
            loc = np.asarray(f[k]).reshape(-1, 3)          # [z, y, x] indices
            out[k] = np.c_[x[loc[:, 2]], y[loc[:, 1]], z[loc[:, 0]]]
        # mach columns: (slow, Alfven, fast) upstream then downstream
        out["fastmach"] = np.asarray(f["fastmach"]).reshape(-1, 6)[:, 2]
    return out


def cut_indices(nx, nz):
    """Cell indices of the two cut planes: CUTOFF cells from the centre into the kept
    material (i.e. away from the camera side)."""
    off = int(CUTOFF)
    ix = nx//2 - 1 - off if SX > 0 else nx//2 + off
    iz = nz//2 - 1 - off if SZ > 0 else nz//2 + off
    return ix, iz


def load_density_slices(t, data_dir):
    """rho on the two cut planes. The h5 arrays are ordered [x, y, z]."""
    with h5py.File(os.path.join(data_dir, f"diagnostics_{t:05d}.h5"), "r") as f:
        r = f["rho"]
        nx, ny, nz = r.shape
        ix, iz = cut_indices(nx, nz)
        sx = r[ix, :, :]                                   # (ny, nz)
        sz = r[:, :, iz]                                   # (nx, ny)
    return sx, sz, ix, iz


###############################################################################
# VTK helpers
def points_actor(xyz, rgb=None, scalars=None, lut=None, size=3.0, opacity=1.0, spheres=True):
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(xyz, dtype=np.float32), deep=True))
    pd = vtk.vtkPolyData()
    pd.SetPoints(pts)
    verts = vtk.vtkCellArray()
    n = len(xyz)
    conn = np.c_[np.ones(n, dtype=np.int64), np.arange(n, dtype=np.int64)].ravel()
    ids = vtk.vtkIdTypeArray()
    ids.DeepCopy(numpy_to_vtk(conn, deep=True, array_type=vtk.VTK_ID_TYPE))
    verts.SetCells(n, ids)
    pd.SetVerts(verts)
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(pd)
    if scalars is not None:
        pd.GetPointData().SetScalars(numpy_to_vtk(np.ascontiguousarray(scalars, dtype=np.float32), deep=True))
        mapper.SetLookupTable(lut)
        mapper.SetScalarRange(*lut.GetRange())
        mapper.ScalarVisibilityOn()
    else:
        mapper.ScalarVisibilityOff()
    a = vtk.vtkActor()
    a.SetMapper(mapper)
    p = a.GetProperty()
    if rgb is not None:
        p.SetColor(*rgb)
    p.SetPointSize(size)
    # VTK 9.2 sphere impostors get the depth wrong against polygons (they vanish behind
    # the cutaway planes), so points that sit just in front of a plane use flat sprites
    p.SetRenderPointsAsSpheres(spheres)
    p.SetOpacity(opacity)
    p.SetAmbient(0.25)
    p.SetDiffuse(0.75)
    p.SetSpecular(0.2)
    return a


def mpl_lut(name, n=256, rng=LOGM, lo=0.0, hi=1.0):
    lut = vtk.vtkLookupTable()
    lut.SetNumberOfTableValues(n)
    lut.SetRange(*rng)
    cmap = plt.get_cmap(name, n)
    for i in range(n):
        lut.SetTableValue(i, *cmap(lo + (hi - lo)*i/(n - 1)))
    lut.SetBelowRangeColor(*cmap(lo))
    lut.SetAboveRangeColor(*cmap(hi))
    lut.UseBelowRangeColorOn()
    lut.UseAboveRangeColorOn()
    lut.Build()
    return lut


def outline_actor(bounds):
    src = vtk.vtkOutlineSource()
    src.SetBounds(*bounds)
    m = vtk.vtkPolyDataMapper()
    m.SetInputConnection(src.GetOutputPort())
    a = vtk.vtkActor()
    a.SetMapper(m)
    a.GetProperty().SetColor(0.35, 0.35, 0.35)
    a.GetProperty().SetLineWidth(1.5)
    return a



def slice_actor(img2d, plane, pos, coords_u, coords_v, zcut, lut):
    """Density slice at a cut plane, only over the half that bounds the removed octant.
    plane='x' : img2d is (ny, nz) at x=pos, drawn where SZ*z > zcut.
    plane='z' : img2d is (nx, ny) at z=pos, drawn where SX*x > zcut."""
    if plane == "x":
        keep = SZ*coords_v > zcut
        data = img2d[:, keep]                     # (ny, nzk)
        u, v = coords_u, coords_v[keep]           # y, z
        img = vtk.vtkImageData()
        img.SetDimensions(1, len(u), len(v))
        img.SetSpacing(1, u[1] - u[0], v[1] - v[0])
        img.SetOrigin(pos, u[0], v[0])
    else:
        keep = SX*coords_u > zcut
        data = img2d[keep, :]                     # (nxk, ny)
        u, v = coords_u[keep], coords_v           # x, y
        img = vtk.vtkImageData()
        img.SetDimensions(len(u), len(v), 1)
        img.SetSpacing(u[1] - u[0], v[1] - v[0], 1)
        img.SetOrigin(u[0], v[0], pos)
    flat = data.ravel(order="F")                  # first image axis fastest
    img.GetPointData().SetScalars(numpy_to_vtk(np.ascontiguousarray(np.log10(flat), dtype=np.float32), deep=True))
    geo = vtk.vtkImageDataGeometryFilter()
    geo.SetInputData(img)
    m = vtk.vtkPolyDataMapper()
    m.SetInputConnection(geo.GetOutputPort())
    m.SetLookupTable(lut)
    m.SetScalarRange(*lut.GetRange())
    m.SetInterpolateScalarsBeforeMapping(True)
    a = vtk.vtkActor()
    a.SetMapper(m)
    a.GetProperty().LightingOff()
    return a


def _ticklabel(v, span):
    if abs(v) < 1e-6*span:
        return "0"
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def _to_display(ren, p):
    ren.SetWorldPoint(p[0], p[1], p[2], 1.0)
    ren.WorldToDisplay()
    return np.array(ren.GetDisplayPoint()[:2])


def add_axes(ren, win, bounds, nlab=3, fontsize=26, ticklen=None, titles=("x", "y", "z"),
             skip=()):
    """Minimal axes on the bounding box, placed after the camera is set (call after a first
    win.Render()). For each axis the box edge that is lowest on screen is used (the left-most
    one for an axis that runs vertically on screen); these are always visible silhouette
    edges. nlab evenly spaced tick labels (the two extents and, for nlab = 3, the midpoint)
    and the axis title are offset perpendicular to the edge on screen, away from the box, so
    labels of edges that meet at a corner do not overlap. Axes in `skip` are not drawn."""
    ticklen = 0.45*fontsize if ticklen is None else ticklen
    b = np.asarray(bounds, float).reshape(3, 2)
    ctr = _to_display(ren, b.mean(1))
    pts2d = vtk.vtkPoints()
    lines = vtk.vtkCellArray()
    # candidate edges of every axis, and which axis runs closest to vertical on screen
    cands, steep = {}, {}
    for i in range(3):
        j, k = [a for a in range(3) if a != i]
        cand = []
        for bj in b[j]:
            for bk in b[k]:
                p0 = np.empty(3); p0[i], p0[j], p0[k] = b[i, 0], bj, bk
                p1 = p0.copy(); p1[i] = b[i, 1]
                cand.append((p0, p1, _to_display(ren, p0), _to_display(ren, p1)))
        cands[i] = cand
        e = cand[0][3] - cand[0][2]
        steep[i] = abs(e[1])/(np.linalg.norm(e) + 1e-12)
    vert = max(steep, key=steep.get)
    placed = []                                   # display positions of labels so far
    for i in range(3):
        if i in skip:
            continue
        key = (lambda c: c[2][0] + c[3][0]) if i == vert else (lambda c: c[2][1] + c[3][1])
        p0, p1, d0, d1 = min(cands[i], key=key)
        e = d1 - d0
        ln = np.linalg.norm(e)
        if ln < 1e-6:
            continue
        nl = nlab if ln > 5*fontsize else 2       # short on screen: label the extents only
        nrm = np.array([-e[1], e[0]])/ln
        if np.dot(nrm, 0.5*(d0 + d1) - ctr) < 0:
            nrm = -nrm
        for f, v in zip(np.linspace(0, 1, nl), np.linspace(b[i, 0], b[i, 1], nl)):
            ds = d0 + f*e
            a_ = pts2d.InsertNextPoint(ds[0], ds[1], 0)
            b_ = pts2d.InsertNextPoint(ds[0] + ticklen*nrm[0], ds[1] + ticklen*nrm[1], 0)
            lines.InsertNextCell(2); lines.InsertCellPoint(a_); lines.InsertCellPoint(b_)
            txt = _ticklabel(v, b[i, 1] - b[i, 0])
            off = nrm*(ticklen + 0.9*fontsize)
            hw = 0.3*fontsize*len(txt)            # approximate half-width of the text box
            for _ in range(4):                    # push away from labels already placed
                c = ds + off
                if all(abs(c[0] - q[0]) > hw + qh + 0.2*fontsize or abs(c[1] - q[1]) > 1.1*fontsize
                       for q, qh in placed):
                    break
                off = off + nrm*0.8*fontsize
            placed.append((ds + off, hw))
            ren.AddActor(_billboard(p0 + f*(p1 - p0), txt, off, fontsize, False))
        # title beyond the middle label, nudged along the edge so it does not sit on it
        off = nrm*(ticklen + 2.2*fontsize) + 0.12*e
        ren.AddActor(_billboard(0.5*(p0 + p1), titles[i], off, int(fontsize*1.15), True))
    pd = vtk.vtkPolyData(); pd.SetPoints(pts2d); pd.SetLines(lines)
    m = vtk.vtkPolyDataMapper2D(); m.SetInputData(pd)
    a = vtk.vtkActor2D(); a.SetMapper(m)
    a.GetProperty().SetColor(0.3, 0.3, 0.3); a.GetProperty().SetLineWidth(1.5)
    ren.AddActor2D(a)


def _billboard(pos, text, offset, fontsize, italic):
    t = vtk.vtkBillboardTextActor3D()
    t.SetInput(text)
    t.SetPosition(*pos)
    t.SetDisplayOffset(int(round(offset[0])), int(round(offset[1])))
    tp = t.GetTextProperty()
    tp.SetFontSize(fontsize)
    tp.SetColor(0.1, 0.1, 0.1)
    tp.SetJustificationToCentered()
    tp.SetVerticalJustificationToCentered()
    tp.SetItalic(italic)
    tp.SetFontFamilyToArial()
    t.ForceOpaqueOn()
    return t


def render(actors, fname, bounds, size=(1200, 1200), axes=True, fontsize=None):
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    for a in actors:
        ren.AddActor(a)
    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.SetSize(*size)
    win.SetMultiSamples(8)
    win.SetAlphaBitPlanes(1)
    win.AddRenderer(ren)
    ren.SetUseDepthPeeling(1)
    ren.SetMaximumNumberOfPeels(50)
    ren.SetOcclusionRatio(0.0)
    # fixed camera for every snapshot so the expansion is comparable
    cx, cy, cz = [(bounds[2*i] + bounds[2*i + 1])/2 for i in range(3)]
    if axes:
        cy -= 0.06          # aim slightly below the centre: room for the axis labels at the bottom
    cam = ren.GetActiveCamera()
    cam.SetFocalPoint(cx, cy, cz)
    cam.SetPosition(cx + CAM[0], cy + CAM[1], cz + CAM[2])
    cam.SetViewUp(0, 1, 0)
    cam.SetViewAngle(36 if axes else 30)
    ren.ResetCameraClippingRange()
    light = vtk.vtkLight()
    light.SetLightTypeToCameraLight()
    light.SetPosition(0.4, 1, 1)
    ren.AddLight(light)
    win.Render()
    if axes:
        add_axes(ren, win, bounds, fontsize=AXES_FONT if fontsize is None else fontsize)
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


###############################################################################
def render_snapshot(t, data_dir, shock_dir, out):
    x, y, z = load_mesh(t, data_dir)
    dx, dy, dz = x[1] - x[0], y[1] - y[0], z[1] - z[0]
    bounds = (x[0] - dx/2, x[-1] + dx/2, y[0] - dy/2, y[-1] + dy/2, z[0] - dz/2, z[-1] + dz/2)
    sh = load_shocks(t, shock_dir, x, y, z)
    counts = {k: len(sh[k]) for k in STYLE}
    frame = lambda: [outline_actor(bounds)]
    psize = 4.0

    # 1. all shocks: only the far half of the fast shock (behind the plane through the
    #    domain centre normal to the view) so the slow/intermediate shocks stay visible
    acts = frame()
    for k in NONFAST:
        if counts[k]:
            acts.append(points_actor(sh[k], STYLE[k][1], size=psize + (2 if k.startswith("int") else 0)))
    if counts["fast"]:
        ctr = np.array([(bounds[2*i] + bounds[2*i + 1])/2 for i in range(3)])
        back = (sh["fast"] - ctr) @ CAM < 0
        acts.append(points_actor(sh["fast"][back], STYLE["fast"][1], size=psize))
    render(acts, os.path.join(out, f"shocks3d_all_{t:05d}.png"), bounds)

    # 2. cutaway: remove the octant facing the camera, density on the cut planes
    sx, sz, ix, iz = load_density_slices(t, data_dir)
    # low density dark grey -> high density white, leaves room for the shock colours
    dlut = mpl_lut("Greys_r", rng=(np.log10(0.03), np.log10(4.5)), lo=0.15, hi=0.9)
    xc, zc = x[ix], z[iz]                         # cut plane positions
    acts = frame() + [slice_actor(sx, "x", xc, y, z, SZ*zc - dz, dlut),
                      slice_actor(sz, "z", zc, x, y, SX*xc - dx, dlut)]
    for k in STYLE:
        if counts[k]:
            p = sh[k]
            # remove points in the octant facing the camera, except a slab SLAB cells
            # thick in front of each cut plane: these trace the shocks on the cut faces
            inx, inz = SX*p[:, 0] > SX*xc, SZ*p[:, 2] > SZ*zc
            keep = ~((SX*p[:, 0] > SX*xc + SLAB*dx) & (SZ*p[:, 2] > SZ*zc + SLAB*dz))
            slab = keep & inx & inz                 # inside the cut octant = in front of a plane
            ps = psize + (2 if k.startswith("int") else 0)
            if (keep & ~slab).any():
                acts.append(points_actor(p[keep & ~slab], STYLE[k][1], size=ps))
            if slab.any():
                acts.append(points_actor(p[slab], STYLE[k][1], size=ps, spheres=False))
    render(acts, os.path.join(out, f"shocks3d_cutaway_{t:05d}.png"), bounds)

    # 3. non-fast shocks only
    acts = frame()
    for k in NONFAST:
        if counts[k]:
            acts.append(points_actor(sh[k], STYLE[k][1], size=psize + (2 if k.startswith("int") else 0)))
    render(acts, os.path.join(out, f"shocks3d_nonfast_{t:05d}.png"), bounds)

    # 4. fast shocks coloured by upstream fast Mach number
    acts = frame()
    if counts["fast"]:
        lm = np.log10(np.clip(sh["fastmach"] - 1.0, 1e-6, None))
        acts.append(points_actor(sh["fast"], scalars=lm, lut=mpl_lut(MACH_CMAP), size=psize))
    render(acts, os.path.join(out, f"shocks3d_fastmach_{t:05d}.png"), bounds)

    make_panel(t, out, counts, sh["fastmach"])
    return t, counts


###############################################################################
# matplotlib annotation
def b0_screen_dir():
    """Direction of B0 on screen (right, up) for the fixed camera (ignores perspective)."""
    f = -CAM/np.linalg.norm(CAM)
    r = np.cross(f, [0.0, 1.0, 0.0])
    r /= np.linalg.norm(r)
    u = np.cross(r, f)
    d = np.array([B0 @ r, B0 @ u])
    return d/np.linalg.norm(d)


def draw_b0(ax, x0=0.1, y0=0.08, L=0.13, fs=11):
    d = b0_screen_dir()
    ax.annotate("", xy=(x0 + L*d[0], y0 + L*d[1]), xytext=(x0, y0), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", lw=2, color="k", mutation_scale=15))
    ax.text(x0 + 1.15*L*d[0], y0 + 1.15*L*d[1] + 0.02, r"$\mathbf{B}_0$", transform=ax.transAxes,
            fontsize=fs, ha="center", va="bottom")


def type_legend(ax, counts=None):
    h = []
    for k, (lab, rgb) in STYLE.items():
        txt = lab if counts is None else f"{lab}: {counts[k]:,}"
        h.append(Line2D([], [], ls="", marker="o", ms=8, color=rgb, label=txt))
    h.append(Line2D([], [], color="k", lw=2, label=r"$\mathbf{B}_0 \parallel (1,1,1)$"))
    return ax.legend(handles=h, loc="center", frameon=False, fontsize=11)


def mach_colorbar(fig, **kw):
    """Colour bar for log10(M-1) with ticks labelled in M."""
    cb = fig.colorbar(cm.ScalarMappable(colors.Normalize(*LOGM), MACH_CMAP), extend="both", **kw)
    ticks = np.array([1.05, 1.1, 1.2, 1.5, 2.0, 3.0])
    cb.set_ticks(np.log10(ticks - 1))
    cb.set_ticklabels([f"{m:g}" for m in ticks])
    cb.set_label(r"upstream fast Mach $M_f$ (log $M_f-1$ scale)", fontsize=11)
    return cb


def make_panel(t, out, counts, fastmach):
    oct_ = rf"$x{'>' if SX > 0 else '<'}0,\ z{'>' if SZ > 0 else '<'}0$"
    titles = {"all": "All shocks (far half of fast shock only)",
              "cutaway": rf"Cutaway ({oct_} removed), $\log_{{10}}\rho$ on cut planes",
              "nonfast": "Slow + intermediate shocks",
              "fastmach": "Fast shocks: upstream fast Mach number"}
    fig = plt.figure(figsize=(14, 12.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.32], wspace=0.02, hspace=0.06)
    for i, v in enumerate(VIEWS):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        ax.imshow(plt.imread(os.path.join(out, f"shocks3d_{v}_{t:05d}.png")))
        ax.set_title(titles[v], fontsize=12)
        ax.axis("off")
        draw_b0(ax, x0=0.2)
    lax = fig.add_subplot(gs[0, 2])
    lax.axis("off")
    type_legend(lax, counts)
    cax = fig.add_axes([0.80, 0.14, 0.018, 0.3])
    mach_colorbar(fig, cax=cax)
    if len(fastmach):
        cax.text(0.5, -0.1, f"median {np.nanmedian(fastmach):.2f}", transform=cax.transAxes,
                 ha="center", va="top", fontsize=10)
    fig.suptitle(f"3D MHD blast wave: detected shocks, snapshot {t}", fontsize=15, y=0.93)
    fig.savefig(os.path.join(out, f"panel_{t:05d}.png"), dpi=110, bbox_inches="tight")
    plt.close(fig)


def make_montage(times, out, view, ncol=6):
    nrow = int(np.ceil(len(times)/ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.6*ncol, 2.6*nrow + 0.9), squeeze=False)
    for ax in axs.ravel():
        ax.axis("off")
    for ax, t in zip(axs.ravel(), times):
        ax.imshow(plt.imread(os.path.join(out, f"shocks3d_{view}_{t:05d}.png")))
        ax.set_title(f"snapshot {t}", fontsize=10)
        draw_b0(ax, x0=0.2, L=0.15, fs=8)
    h = [Line2D([], [], ls="", marker="o", ms=7, color=rgb, label=lab) for lab, rgb in STYLE.values()]
    if view == "fastmach":
        mach_colorbar(fig, ax=axs, orientation="horizontal", fraction=0.03, pad=0.02)
    else:
        fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, fontsize=10)
    fig.suptitle(f"3D MHD blast wave: detected shocks ({view})", fontsize=13)
    fig.savefig(os.path.join(out, f"montage_{view}.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def make_movie(times, out, stem, fps=3):
    lst = os.path.join(out, f"_{stem}_frames.txt")
    with open(lst, "w") as f:
        for t in times:
            f.write(f"file '{stem}_{t:05d}.png'\nduration {1/fps}\n")
        f.write(f"file '{stem}_{times[-1]:05d}.png'\n")
    dest = os.path.join(out, f"anim_{stem}.mp4")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
                    "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-pix_fmt", "yuv420p",
                    "-c:v", "libx264", "-crf", "18", dest], check=True)
    os.remove(lst)


def parse_times(s):
    out = []
    for part in s.split(","):
        if "-" in part:
            a, b = map(int, part.split("-"))
            out += list(range(a, b + 1))
        else:
            out.append(int(part))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--times", default="1-17", help="e.g. 1-17 or 5,10,15")
    ap.add_argument("--data-dir", default=DATA_DIR)
    ap.add_argument("--shock-dir", default=SHOCK_DIR)
    ap.add_argument("--out", default=OUT_DIR)
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--no-movie", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    times = [t for t in parse_times(args.times)
             if os.path.exists(os.path.join(args.shock_dir, f"BlastWave3D_MHD_t_{t:05d}_shocks_full_dbproject.h5"))]
    jobs = [(t, args.data_dir, args.shock_dir, args.out) for t in times]
    with Pool(min(args.nproc, len(jobs))) as pool:
        for t, c in pool.starmap(render_snapshot, jobs):
            print(f"snapshot {t:3d}: " + ", ".join(f"{k} {v}" for k, v in c.items()), flush=True)
    if len(times) > 1:
        for v in VIEWS:
            make_montage(times, args.out, v)
        if not args.no_movie:
            make_movie(times, args.out, "panel")
            make_movie(times, args.out, "shocks3d_cutaway")
    print("written to", args.out)

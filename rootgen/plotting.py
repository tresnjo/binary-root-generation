"""Matplotlib figures, usable both as pop-ups (CLI) and embedded in the GUI.

Every function draws into a given Figure so the GUI can reuse its canvas.
"""
from __future__ import annotations

import numpy as np


ROOT = "#1f3b5c"
POINTS = "#d1495b"


def _root_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("root", ["#ffffff", "#6b8cae", "#0d1b2a"])


def _aspect(ax, cfg):
    ds = cfg.domain_size
    ax.set_box_aspect((1, ds[1] / ds[0], ds[2] / ds[0]))


def _no_minor(ax):
    """3D axes: no minor ticks/grid (too dense in perspective)."""
    from matplotlib.ticker import NullLocator
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.set_minor_locator(NullLocator())


def mark_lod(full, lite):
    """Register a detailed artist and a light stand-in that is drawn while the mouse drags."""
    full._rootgen_lod = "full"
    lite._rootgen_lod = "lite"
    lite.set_visible(False)


def set_drag_mode(fig, dragging: bool) -> None:
    """Swap detailed artists for their light versions (and hide axis decorations) during a drag."""
    for ax in fig.axes:
        for art in list(ax.collections) + list(ax.lines):
            lod = getattr(art, "_rootgen_lod", None)
            if lod:
                art.set_visible((lod == "lite") == dragging)
        if getattr(ax, "_rootgen_keep_axis", False):
            continue
        if dragging:
            ax._rootgen_axis_was_on = getattr(ax, "_axis3don", ax.axison)
            ax.set_axis_off()
        elif getattr(ax, "_rootgen_axis_was_on", False):
            ax.set_axis_on()


def plot_points(fig, points, cfg, title="Attraction points"):
    fig.clear()
    ax = fig.add_subplot(projection="3d")
    _no_minor(ax)
    if len(points):
        ax.scatter(points[:, 0], points[:, 1], points[:, 2], s=12, c=POINTS, edgecolors="none")
    ax.set_title(title)
    ax.set_xlabel("$x$ [mm]"); ax.set_ylabel("$y$ [mm]"); ax.set_zlabel("depth $z$ [mm]")
    ax.invert_zaxis()
    _aspect(ax, cfg)
    return ax


def plot_skeleton(fig, skel, cfg, points=None, max_lw=3.0):
    """Root skeleton as 3D line segments, line width ~ pipe-model branch width."""
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    fig.clear()
    ax = fig.add_subplot(projection="3d")
    _no_minor(ax)
    child = np.arange(1, skel.n_nodes)
    if len(child):
        w = skel.branch_widths(cfg.min_branch_thickness)[child]
        segs = np.stack([skel.nodes[skel.parent[child]], skel.nodes[child]], axis=1)
        lw = 0.4 + max_lw * w / w.max()
        full = Line3DCollection(segs, linewidths=lw, colors=ROOT)
        ax.add_collection3d(full)
        if len(segs) > 1500:  # while dragging, draw only the thickest ~1500 segments
            keep = np.argsort(-w, kind="stable")[:1500]
            lite = Line3DCollection(segs[keep], linewidths=lw[keep], colors=ROOT)
            ax.add_collection3d(lite)
            mark_lod(full, lite)
        lo, hi = skel.nodes.min(0), skel.nodes.max(0)
        if points is not None and len(points):
            lo, hi = np.minimum(lo, points.min(0)), np.maximum(hi, points.max(0))
        pad = 0.05 * (hi - lo + 1e-9)
        ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
        ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
        ax.set_zlim(lo[2] - pad[2], hi[2] + pad[2])
    if points is not None and len(points):
        ax.scatter(points[:, 0], points[:, 1], points[:, 2], s=6, c=POINTS, alpha=0.7, edgecolors="none")
    ax.invert_zaxis()
    ax.set_title(f"Skeleton: {skel.n_nodes} nodes")
    ax.set_xlabel("$x$ [mm]"); ax.set_ylabel("$y$ [mm]"); ax.set_zlabel("depth $z$ [mm]")
    return ax


def plot_projections(fig, matrix, cfg):
    """Maximum-intensity projections of the saved matrix (fast even for huge domains).

    z is the saved z index; the matrix is stored flipped, so the root top is at high z.
    """
    fig.clear()
    axes = fig.subplots(1, 3, gridspec_kw={"width_ratios": [1, 1, 1]})
    names = ("x", "y") if not cfg.legacy_axis_order else ("y", "x")
    views = [(matrix.any(axis=1).T, f"{names[0]}-z (side)", names[0], "z"),
             (matrix.any(axis=0).T, f"{names[1]}-z (side)", names[1], "z"),
             (matrix.any(axis=2).T, f"{names[0]}-{names[1]} (top)", names[0], names[1])]
    for ax, (img, title, xl, yl) in zip(axes, views):
        ax.imshow(img, cmap=_root_cmap(), origin="lower", aspect="equal", interpolation="nearest")
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(f"${xl}$ [vox]"); ax.set_ylabel(f"${yl}$ [vox]")
    fig.tight_layout()
    return axes


def plot_voxels(fig, matrix, cfg, max_points=15_000):
    """3D scatter of (a sample of) the surface voxels, coloured by height.

    A real voxel plot of the domain would be far too slow; ~15k points keeps
    mouse rotation responsive.
    """

    from .analysis import _OFF6, _neighbour_counts

    fig.clear()
    ax = fig.add_subplot(projection="3d")
    _no_minor(ax)
    flat = np.flatnonzero(matrix.reshape(-1))
    if flat.size:
        n6 = _neighbour_counts(matrix, _OFF6)
        flat = flat[n6 < 6]  # surface voxels only
        if flat.size > max_points:
            flat = np.sort(np.random.default_rng(0).choice(flat, max_points, replace=False))
        pts = np.stack(np.unravel_index(flat, matrix.shape), axis=1)
        import matplotlib
        cmap = matplotlib.colormaps["viridis"]
        vmin, vmax = pts[:, 2].min(), max(pts[:, 2].max(), pts[:, 2].min() + 1)
        full = ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2], s=4, c=pts[:, 2], cmap=cmap, marker="o",
                          edgecolors="none", alpha=0.9, depthshade=False, vmin=vmin, vmax=vmax)
        # light version shown only while dragging (see mark_lod / set_drag_mode)
        lite_pts = pts[:: max(1, len(pts) // 2500)]
        lite = ax.scatter(lite_pts[:, 0], lite_pts[:, 1], lite_pts[:, 2], s=9, c=lite_pts[:, 2], cmap=cmap,
                          marker="s", edgecolors="none", depthshade=False, vmin=vmin, vmax=vmax)
        mark_lod(full, lite)
        # zoom to the root itself, keeping true proportions
        lo, hi = pts.min(0) - 3, pts.max(0) + 3
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
        ax.set_box_aspect(tuple((hi - lo) / (hi - lo).max()), zoom=1.1)
        ax.set_xlabel("$i$ [vox]"); ax.set_ylabel("$j$ [vox]"); ax.set_zlabel("$k$ [vox]")
    ax.set_title(f"Voxel surface ({min(flat.size, max_points):,} points shown)" if flat.size else "Voxel surface")
    return ax


def plot_angles(fig, phis, thetas):
    fig.clear()
    axs = fig.subplots(1, 2, subplot_kw={"projection": "polar"})
    for ax, data, title in ((axs[0], phis, r"Azimuth $\psi$"), (axs[1], thetas, r"Polar $\theta$")):
        if len(data):
            ax.hist(np.radians(data), bins=30, color=ROOT, alpha=0.55, edgecolor="white", linewidth=0.5, density=True)
        ax.set_title(title)
    fig.suptitle("Branching angle distribution")
    return axs


def plot_branching(fig, branching):
    fig.clear()
    ax = fig.add_subplot()
    if branching is not None and len(branching):
        labels = {0: "endpoint-endpoint", 1: "junction-endpoint", 2: "junction-junction", 3: "cycle"}
        for t, g in branching.groupby("branch-type"):
            ax.hist(g["branch-distance"], bins=50, alpha=0.7, label=labels.get(int(t), str(t)))
        ax.legend()
    else:
        ax.text(0.5, 0.5, "Branch summary not available\n(skan could not be loaded)", ha="center",
                va="center", transform=ax.transAxes, color="#8a8178")
    ax.set_xlabel("branch length $\\ell$ [mm]"); ax.set_ylabel("count")
    ax.set_title("Skeleton branch lengths")
    return ax


def _voxel_surface_points(matrix, max_points):
    from .analysis import _OFF6, _neighbour_counts

    flat = np.flatnonzero(matrix.reshape(-1))
    if not flat.size:
        return np.zeros((0, 3), int)
    flat = flat[_neighbour_counts(matrix, _OFF6) < 6]
    if flat.size > max_points:
        flat = np.sort(np.random.default_rng(0).choice(flat, max_points, replace=False))
    return np.stack(np.unravel_index(flat, matrix.shape), axis=1)


def write_interactive_html(path, res, max_voxels=120_000) -> str:
    """Write a stand-alone HTML page with a WebGL (plotly.js) 3D view of the result.

    Rotating/zooming happens in the browser's GPU renderer, so it stays smooth
    even for large roots. Uses the plotly package's bundled plotly.js when it is
    installed (works offline), otherwise loads plotly.js from a CDN.
    """
    import json
    from pathlib import Path

    cfg, skel = res.cfg, res.skeleton
    traces = []

    # skeleton: one trace per width class (plotly lines have one width per trace)
    child = np.arange(1, skel.n_nodes)
    if len(child):
        w = skel.branch_widths(cfg.min_branch_thickness)[child]
        cls = np.minimum((w / w.max() * 5).astype(int), 4)
        for k in range(5):
            sel = child[cls == k]
            if not len(sel):
                continue
            a, b = skel.nodes[skel.parent[sel]], skel.nodes[sel]
            seg = np.full((len(sel) * 3, 3), np.nan)
            seg[0::3], seg[1::3] = a, b
            traces.append({"type": "scatter3d", "mode": "lines", "name": "skeleton", "legendgroup": "skeleton",
                           "showlegend": k == int(cls.max()), "hoverinfo": "skip",
                           "x": _js(seg[:, 0]), "y": _js(seg[:, 1]), "z": _js(seg[:, 2]),
                           "line": {"color": ROOT, "width": 2 + 2.5 * k}})

    # voxel surface, converted back to domain units (same frame as the skeleton)
    pts = _voxel_surface_points(res.matrix, max_voxels).astype(float)
    if len(pts):
        if cfg.legacy_axis_order:
            pts = pts[:, [1, 0, 2]]
        px = np.asarray(cfg.domain_pixels, float)
        vox = np.asarray(cfg.domain_size, float) / px
        total_z = res.matrix.shape[2]
        x = (pts[:, 0] - px[0] // 2) * vox[0]
        y = (pts[:, 1] - px[1] // 2) * vox[1]
        z = (total_z - 1 - pts[:, 2] - cfg.buffer_layer) * vox[2]
        traces.append({"type": "scatter3d", "mode": "markers", "name": f"voxel surface ({len(pts):,} pts)",
                       "visible": "legendonly" if len(pts) > 60_000 else True, "hoverinfo": "skip",
                       "x": _js(x), "y": _js(y), "z": _js(z),
                       "marker": {"size": 1.6, "color": _js(z), "colorscale": "Viridis", "reversescale": True,
                                  "opacity": 0.85}})
    if len(res.points):
        p = res.points
        traces.append({"type": "scatter3d", "mode": "markers", "name": "attraction points",
                       "x": _js(p[:, 0]), "y": _js(p[:, 1]), "z": _js(p[:, 2]),
                       "marker": {"size": 3, "color": POINTS, "opacity": 0.8}})

    ds = np.asarray(cfg.domain_size, float)
    axis = {"backgroundcolor": "#fbfbfc", "gridcolor": "#d9dde2", "zerolinecolor": "#aab1bb",
            "showline": True, "linecolor": "#1b1b1b", "ticks": "inside", "mirror": True}
    layout = {
        "title": {"text": f"Root: {skel.n_nodes:,} nodes, {res.stats['VOL_PIXELS']:,} voxels", "x": 0.02},
        "font": {"family": "Palatino Linotype, Palatino, 'Book Antiqua', 'TeX Gyre Pagella', serif",
                 "color": "#17202b"},
        "paper_bgcolor": "#ffffff", "margin": {"l": 0, "r": 0, "t": 50, "b": 0},
        "legend": {"x": 0.01, "y": 0.95},
        "scene": {"xaxis": {**axis, "title": "x"}, "yaxis": {**axis, "title": "y"},
                  "zaxis": {**axis, "title": "depth", "autorange": "reversed"},
                  "camera": {"eye": {"x": 2.0, "y": 2.0, "z": 0.8}, "center": {"x": 0, "y": 0, "z": -0.1}},
                  "aspectmode": "manual",
                  "aspectratio": {"x": 1, "y": ds[1] / ds[0], "z": min(ds[2] / ds[0], 2.0)}},
    }
    try:  # offline: inline the plotly.js shipped with the plotly package
        from plotly.offline import get_plotlyjs
        script = f"<script>{get_plotlyjs()}</script>"
    except Exception:  # noqa: BLE001
        script = '<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>'
    html = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>Root generator 3D view</title>{script}
<style>html,body{{margin:0;height:100%;background:#fff}}#plot{{width:100vw;height:100vh}}</style></head>
<body><div id="plot"></div><script>
Plotly.newPlot("plot", {json.dumps(traces)}, {json.dumps(layout)}, {{responsive: true, displaylogo: false}});
</script></body></html>"""
    Path(path).write_text(html, encoding="utf-8")
    return str(path)


def _js(a):
    """Array -> JSON-safe list (NaN -> None, 4 decimals)."""
    a = np.round(np.asarray(a, float), 4)
    return [None if v != v else float(v) for v in a]


DOMAIN = "#5c6775"
OUTLINE = "#1d5fa6"
OUTSIDE = "#e08a00"
INFLUENCE = "#2a9d8f"
KILL = "#7b2cbf"
STEP = "#c1121f"


def plot_crown_preview(fig, points, cfg, max_points=6000, view=None, show_influence=False, show_kill_step=False,
                       fig2d=None):
    """Crown shape inside the domain box, before any growth.

    Left: 3D view with the domain box, the crown outline, the attraction points and the
    main root line. Right: side view (x–depth) and top view (x–y). Points outside the
    domain are drawn in orange. Returns a dict with the fit numbers.

    The growth overlays are always drawn and only hidden, so switching them on and off
    is instant (see ``set_overlay``): "influence" is the radius of influence around the
    start node (where growth begins); "kill_step" is the kill distance around every
    point (2D views) and the first growth step of length D, pointing where gravitropism
    and horizontal forcing send it. ``show_influence``/``show_kill_step`` set whether
    they start visible.

    With ``fig2d`` the side and top views go into that second figure, so rotating the
    3D view (``fig``) does not redraw them (the GUI does this).
    """
    from .colonization import growth_preview
    from .crown import crown_bounds, crown_outline, domain_bounds, outside_domain

    fig.clear()
    lo_d, hi_d = domain_bounds(cfg)
    lines, note = crown_outline(cfg)
    lo_c, hi_c = crown_bounds(cfg)
    out = outside_domain(points, cfg)
    n_out = int(out.sum())
    shown = points
    if len(points) > max_points:  # thin out for drawing only; the counts use every point
        idx = np.random.RandomState(0).choice(len(points), max_points, replace=False)
        shown, out_shown = points[idx], out[idx]
    else:
        out_shown = out
    box = [np.array([[a[0], a[1], a[2]], [b[0], b[1], b[2]]]) for a, b in _box_edges(lo_d, hi_d)]
    root = np.array([cfg.root_start, cfg.root_end], float)

    # limits: the domain, widened if the crown or points stick out
    lo, hi = np.minimum(lo_d, lo_c), np.maximum(hi_d, hi_c)
    if len(points):
        lo, hi = np.minimum(lo, points.min(0)), np.maximum(hi, points.max(0))
    lo, hi = np.minimum(lo, root.min(0)), np.maximum(hi, root.max(0))
    pad = 0.04 * (hi - lo + 1e-9)
    lo, hi = lo - pad, hi + pad
    gp = growth_preview(cfg, points)
    R, start = float(cfg.radius_of_influence), gp["start"]
    # does the influence sphere cover the whole view? (then its outline is off-screen)
    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
    covers_view = bool((np.linalg.norm(corners - start, axis=1) <= R).all())
    step_seg = None
    if gp["first_dir"] is not None:
        step_seg = np.array([start, start + gp["first_dir"] * cfg.step_size])
    groups = {"influence": [], "kill_step": []}
    leg = {"influence": [], "kill_step": []}

    # fixed layout (room for the legend is always kept, so toggling never moves the plots)
    if fig2d is None:
        gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], wspace=0.25, hspace=0.45,
                              top=0.88, bottom=0.08, left=0.02, right=0.97)
        ax = fig.add_subplot(gs[:, 0], projection="3d")
        slots = [(fig, gs[0, 1]), (fig, gs[1, 1])]
        leg_x = (0.01, 0.36)
    else:
        fig2d.clear()
        ax = fig.add_subplot(projection="3d")
        fig.subplots_adjust(left=0.0, right=0.96, top=0.88, bottom=0.03)
        gs2 = fig2d.add_gridspec(2, 1, hspace=0.42, top=0.94, bottom=0.08, left=0.2, right=0.96)
        slots = [(fig2d, gs2[0, 0]), (fig2d, gs2[1, 0])]
        leg_x = (0.01, 0.52)
    _no_minor(ax)
    for seg in box:
        ax.plot(*seg.T, color=DOMAIN, lw=1.0, ls="--")
    for l in lines:
        ax.plot(*l.T, color=OUTLINE, lw=0.8, alpha=0.75)
    ax.plot(*root.T, color=ROOT, lw=3, solid_capstyle="round")
    from matplotlib.lines import Line2D
    from .crown import _ellipsoid_lines
    for l in _ellipsoid_lines(start, [R] * 3, 64, n_lat=3, n_lon=4):
        l[((l < lo) | (l > hi)).any(axis=1)] = np.nan  # 3D lines are not clipped by matplotlib
        groups["influence"] += ax.plot(*l.T, color=INFLUENCE, lw=1.0, alpha=0.8)
    groups["influence"].append(ax.scatter(*start, s=30, c=INFLUENCE, edgecolors="white", linewidths=0.5,
                                          depthshade=False))
    lab = f"radius of influence {R:g} mm" + ("  (covers the whole view)" if covers_view else "")
    leg["influence"] = [Line2D([], [], color=INFLUENCE, lw=1.5, label=lab),
                        Line2D([], [], ls="", marker="o", color=INFLUENCE, ms=5,
                               label=f"{gp['n_in_range']} of {gp['n_points']} points in range of the start")]
    if step_seg is not None:
        groups["kill_step"] += ax.plot(*step_seg.T, color=STEP, lw=2.5, solid_capstyle="butt")
    leg["kill_step"] = [Line2D([], [], color=STEP, lw=2.5, label=f"first step, D = {cfg.step_size:g} mm"),
                        Line2D([], [], ls="", marker="o", mfc="none", mec=KILL, ms=6,
                               label=f"kill distance {cfg.kill_distance:g} mm (2D views)")]
    if len(shown):
        ins = ~out_shown
        ax.scatter(*shown[ins].T, s=7, c=POINTS, edgecolors="none", alpha=0.8)
        if out_shown.any():
            ax.scatter(*shown[out_shown].T, s=12, c=OUTSIDE, edgecolors="none")
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
    ax.invert_zaxis()
    ax.set_box_aspect(tuple((hi - lo) / (hi[0] - lo[0])))
    from matplotlib.ticker import MaxNLocator
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.set_major_locator(MaxNLocator(5))
    if view:
        ax.view_init(elev=view[0], azim=view[1])
    # one legend per overlay, above the 3D view, outside the axes so it never covers the plot
    for key, x in zip(("influence", "kill_step"), leg_x):
        groups[key].append(fig.legend(handles=leg[key], loc="upper left", bbox_to_anchor=(x, 0.995),
                                      fontsize=7, frameon=False, handlelength=1.6))
    ax.set_xlabel("$x$ [mm]"); ax.set_ylabel("$y$ [mm]"); ax.set_zlabel("depth $z$ [mm]")

    # 2D views share the same drawing code: (axis a, axis b) of the 3D coordinates
    for row, (i, j, name) in enumerate([(0, 2, "side view (x – depth)"), (0, 1, "top view (x – y)")]):
        f2, spec = slots[row]
        a2 = f2.add_subplot(spec)
        a2._rootgen_keep_axis = True  # cheap 2D view: keep its axes while the 3D view is dragged
        a2.add_patch(_rect(lo_d[[i, j]], hi_d[[i, j]]))
        for l in lines:
            a2.plot(l[:, i], l[:, j], color=OUTLINE, lw=0.7, alpha=0.6)
        if len(shown):
            a2.scatter(shown[~out_shown, i], shown[~out_shown, j], s=4, c=POINTS, edgecolors="none", alpha=0.8)
            if out_shown.any():
                a2.scatter(shown[out_shown, i], shown[out_shown, j], s=8, c=OUTSIDE, edgecolors="none")
        a2.plot(root[:, i], root[:, j], color=ROOT, lw=2.5, solid_capstyle="round")
        from matplotlib.patches import Circle
        groups["influence"].append(a2.add_patch(Circle(start[[i, j]], R, fc=INFLUENCE, alpha=0.07, ec="none")))
        groups["influence"].append(a2.add_patch(Circle(start[[i, j]], R, fill=False, ec=INFLUENCE, lw=1.0)))
        if 0 < len(shown) <= 3000:
            from matplotlib.collections import EllipseCollection
            dk = 2 * cfg.kill_distance
            groups["kill_step"].append(a2.add_collection(EllipseCollection(
                np.full(len(shown), dk), np.full(len(shown), dk), 0, units="xy",
                offsets=shown[:, [i, j]], offset_transform=a2.transData,
                facecolors="none", edgecolors=KILL, linewidths=0.6, alpha=0.7), autolim=False))
        if step_seg is not None:
            groups["kill_step"] += a2.plot(step_seg[:, i], step_seg[:, j], color=STEP, lw=2.5, solid_capstyle="butt")
        if j == 1:
            a2.plot(root[0, i], root[0, j], "o", color=ROOT, ms=4)
        a2.set_xlim(lo[i], hi[i]); a2.set_ylim(lo[j], hi[j])
        if j == 2:
            a2.invert_yaxis()
        a2.set_aspect("equal", adjustable="box")
        a2.set_title(name, fontsize=9)
        a2.set_xlabel("$x$ [mm]", fontsize=8); a2.set_ylabel(("$y$" if j == 1 else "depth $z$") + " [mm]", fontsize=8)
        a2.tick_params(labelsize=7)

    # how much of the domain does the crown take, and does it stick out?
    d_ext, c_ext = hi_d - lo_d, hi_c - lo_c
    sticks = [ax_n for k, ax_n in enumerate("xyz") if lo_c[k] < lo_d[k] - 1e-9 or hi_c[k] > hi_d[k] + 1e-9]
    frac = c_ext / np.where(d_ext > 0, d_ext, 1)
    from .config import CROWN_TYPES
    title = f"{CROWN_TYPES[cfg.crown_type]}: {len(points)} points"
    if len(points):
        title += f", {n_out} outside domain ({100 * n_out / len(points):.0f}%)" if n_out else ", all inside domain"
    sub = (f"crown spans {c_ext[0]:.3g} × {c_ext[1]:.3g} × {c_ext[2]:.3g} mm  "
           f"= {100 * frac[0]:.0f}% × {100 * frac[1]:.0f}% × {100 * frac[2]:.0f}% of the domain")
    if sticks:
        sub += f"   ·   outline sticks out in {', '.join(sticks)}"
    # no text on the figure itself; the GUI shows these lines in the status bar / console
    sub += f"   ·   {gp['n_in_range']}/{gp['n_points']} points within the influence radius of the start"
    info = {"overlays": groups, "growth": gp, "covers_view": covers_view, "title": title, "summary": sub, "note": note,
            "n_points": len(points), "n_outside": n_out, "sticks_out": sticks,
            "crown_extent": c_ext, "domain_extent": d_ext, "ax3d": ax}
    set_overlay(info, "influence", show_influence)
    set_overlay(info, "kill_step", show_kill_step)
    return info


def set_overlay(info, name, visible):
    """Show or hide one overlay group of ``plot_crown_preview`` (no replot, just visibility)."""
    for art in info["overlays"][name]:
        art.set_visible(bool(visible))


def _box_edges(lo, hi):
    from .crown import _box_lines
    return [(l[0], l[1]) for l in _box_lines(lo, hi)]


def _rect(lo, hi):
    from matplotlib.patches import Rectangle
    return Rectangle(lo, hi[0] - lo[0], hi[1] - lo[1], fill=False, ec=DOMAIN, lw=1.0, ls="--")

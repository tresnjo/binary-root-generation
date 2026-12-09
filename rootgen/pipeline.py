"""End-to-end run: crown points -> skeleton growth -> voxelization -> metrics -> files."""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import analysis, outputs
from .colonization import Skeleton, grow
from .config import CROWN_TYPES, RootConfig
from .crown import sample_crown
from .voxelize import draw_line


@dataclass
class RunResult:
    cfg: RootConfig
    points: np.ndarray
    skeleton: Skeleton
    matrix: np.ndarray            # final uint8 matrix as saved (buffer added, z flipped)
    branching: object             # pandas DataFrame from skan
    stats: dict
    files: list = field(default_factory=list)
    timings: dict = field(default_factory=dict)


def _log(msg, log):
    (log or print)(msg)


def taproot_path(cfg: RootConfig, rng: np.random.RandomState, anchored=False):
    """The taproot's random polyline in voxel coordinates: (a, b) segment end points, (n-1, 3) each.

    Same random draws and geometry as the original (each segment starts at the previous
    division's offset and ends at the next one's). ``anchored`` starts it exactly at the
    root start instead of a random offset from it, so the branches' origin lies on it.
    """
    px = np.asarray(cfg.domain_pixels, int)
    voxel = np.asarray(cfg.domain_size, float) / px
    centre = np.array([px[0] // 2, px[1] // 2, 0])
    start = np.asarray(cfg.root_start, float) / voxel + centre
    end = np.asarray(cfg.root_end, float) / voxel + centre
    nd = cfg.taproot_divisions
    z = np.linspace(start[2], end[2], nd)
    xs = rng.uniform(-cfg.taproot_max_dev[0], cfg.taproot_max_dev[0], nd)
    ys = rng.uniform(-cfg.taproot_max_dev[1], cfg.taproot_max_dev[1], nd)
    if anchored:
        xs[0] = ys[0] = 0.0
    a = np.column_stack([start[0] + xs[:-1], start[1] + ys[:-1], z[:-1]])
    b = np.column_stack([end[0] + xs[1:], end[1] + ys[1:], z[1:]])
    return a, b


def taproot_trunk(cfg: RootConfig, path) -> np.ndarray:
    """Points along the taproot every ~step D, in domain units, starting at the origin
    (where the skeleton starts) and following the drawn taproot."""
    px = np.asarray(cfg.domain_pixels, int)
    voxel = np.asarray(cfg.domain_size, float) / px
    centre = np.array([px[0] // 2, px[1] // 2, 0])
    a, b = path
    pts = [np.zeros(3)]
    for p, q in zip((a - centre) * voxel, (b - centre) * voxel):
        n = max(1, int(np.ceil(np.linalg.norm(q - p) / cfg.step_size)))
        for t in np.linspace(0, 1, n + 1)[0 if not pts or np.linalg.norm(pts[-1] - p) > 1e-9 else 1:]:
            pts.append(p + t * (q - p))
    out = [pts[0]]
    for p in pts[1:]:  # drop repeats (segment joints, origin == root start)
        if np.linalg.norm(p - out[-1]) > 1e-9:
            out.append(p)
    return np.array(out)


def voxelize(cfg: RootConfig, skel: Skeleton, rng: np.random.RandomState, log=None, tick=None, path=None):
    """Draw the main root and every branch. Returns (matrix, skeleton_matrix, filled, threshold_hit).

    ``path`` is a taproot polyline from ``taproot_path`` that was already drawn from ``rng``
    (when the branches grew from it); otherwise it is drawn here, as in the original."""
    px = np.asarray(cfg.domain_pixels, int)
    voxel = np.asarray(cfg.domain_size, float) / px
    centre = np.array([px[0] // 2, px[1] // 2, 0])

    def to_vox(p):
        return np.asarray(p, float) / voxel + centre

    matrix = np.zeros(px, np.uint8)
    skel_matrix = np.zeros(px, np.uint8)
    filled = 0
    hit = False
    oob = cfg.allow_out_of_bounds

    if cfg.taproot_style:
        a_t, b_t = path if path is not None else taproot_path(cfg, rng)
        for p, q in zip(a_t, b_t):
            if filled >= cfg.volume_threshold:
                hit = True
                break
            th = int(cfg.root_thickness - cfg.taproot_slope * p[2])
            filled += draw_line(matrix, tuple(p), tuple(q), th, oob)
    # else: like the original, no main root is drawn when taproot style is off
    # (its line ran from z_start to z=0, i.e. had zero length).

    widths = skel.branch_widths(cfg.min_branch_thickness)
    child = np.arange(1, skel.n_nodes)
    if len(child) and not hit:
        max_w = widths[child].max()
        th = (cfg.min_branch_thickness
              + (cfg.max_branch_thickness - cfg.min_branch_thickness) * widths[child] / max_w).astype(int)
        a = to_vox(skel.nodes[skel.parent[child]])
        b = to_vox(skel.nodes[child])
        every = max(1, len(child) // 20)
        for k in range(len(child)):
            if tick and k % every == 0:
                tick(k / len(child))
            if filled >= cfg.volume_threshold:
                hit = True
                break
            filled += draw_line(matrix, a[k], b[k], th[k], oob)
            draw_line(skel_matrix, a[k], b[k], 1, oob)
    if hit:
        _log("Volume threshold reached: remaining segments were not drawn.", log)
    return matrix, skel_matrix, filled, hit


def finalize_matrix(cfg: RootConfig, matrix: np.ndarray) -> np.ndarray:
    """Add the z buffer on both ends, flip z (root grows downward) and apply the axis order."""
    out = np.pad(matrix, ((0, 0), (0, 0), (cfg.buffer_layer, cfg.buffer_layer)))[:, :, ::-1]
    if cfg.legacy_axis_order:
        out = out.transpose(1, 0, 2)
    return np.ascontiguousarray(out)


def run(cfg: RootConfig, progress=None, log=None, save=True, stage=None) -> RunResult:
    """Generate one root.

    Optional callbacks: ``progress(it, n_it, n_nodes, n_points)`` during growth,
    ``log(str)`` for messages, and ``stage(name, fraction, payload)`` after each
    step (name in grown/voxelize/metrics/skeleton-analysis/matrix/save/done;
    fraction is the overall progress 0..1; payload is (skeleton, points) for "grown"
    and the final matrix for "matrix").
    """
    stage = stage or (lambda *a: None)
    cfg.validate()
    t = {}
    t0 = time.perf_counter()
    rng = np.random.RandomState(cfg.seed)  # same stream as np.random.seed(seed) in the original

    points = sample_crown(cfg, rng)
    _log(f"{len(points)} attraction points ({CROWN_TYPES[cfg.crown_type]})", log)

    path = trunk = None
    if cfg.taproot_style:  # branches sprout from the drawn taproot, so there is one main root
        path = taproot_path(cfg, rng, anchored=True)  # drawn now so the branches can grow from it
        trunk = taproot_trunk(cfg, path)
    skel = grow(cfg, points, rng, progress, trunk=trunk)
    t["growth"] = time.perf_counter() - t0
    _log(f"Growth: {skel.iterations} iterations, {skel.n_nodes} nodes, "
         f"{skel.remaining_points} attraction points left ({t['growth']:.2f} s)", log)

    stage("grown", 0.40, (skel, points))
    t1 = time.perf_counter()
    matrix, skel_matrix, filled, hit = voxelize(cfg, skel, rng, log, path=path,
                                                tick=lambda f: stage("voxelize", 0.40 + 0.25 * f, None))
    t["voxelize"] = time.perf_counter() - t1

    t1 = time.perf_counter()
    voxel = np.asarray(cfg.domain_size, float) / np.asarray(cfg.domain_pixels, float)
    stage("metrics", 0.66, None)
    surf = analysis.surface_voxels(matrix)
    iso = analysis.isolated_voxels(matrix)
    stage("skeleton-analysis", 0.72, None)
    if cfg.legacy_axis_order:  # skan's branch split depends on axis order; match the saved layout
        branching = analysis.branching_summary(skel_matrix.transpose(1, 0, 2), voxel[[1, 0, 2]])
    else:
        branching = analysis.branching_summary(skel_matrix, voxel)
    t["analysis"] = time.perf_counter() - t1
    if branching is None:
        _log("Branching summary skipped: " + analysis.skan_status()[1], log)

    total = int(np.prod(cfg.domain_pixels))
    stats = {
        "VOL_PIXELS": filled,
        "SURF_VOL_PIXELS": surf,
        "POROSITY": filled / total,
        "SURF_TO_VOL_RATIO": surf / filled if filled else float("nan"),
        "NO_OF_BRANCHES": int(branching.shape[0]) if branching is not None else "n/a (skan unavailable)",
        "NO_OF_ISOLATED_PIXELS": iso,
        "NO_OF_NODES": skel.n_nodes,
        "VOLUME_THRESHOLD_HIT": hit,
    }
    _log(f"Volume {filled} voxels, surface {surf}, skeleton branches: {stats['NO_OF_BRANCHES']}", log)

    final = finalize_matrix(cfg, matrix)
    stage("matrix", 0.85, final)
    res = RunResult(cfg, points, skel, final, branching, stats, timings=t)

    if save:
        stage("save", 0.87, None)
        t1 = time.perf_counter()
        res.files = save_result(res, log)
        t["save"] = time.perf_counter() - t1
    t["total"] = time.perf_counter() - t0
    stage("done", 1.0, None)
    _log("Timings: " + ", ".join(f"{k} {v:.2f}s" for k, v in t.items()), log)
    return res


def save_result(res: RunResult, log=None, folder=None, h5=None, txt=None, config=None) -> list:
    """Write the chosen outputs. Without arguments the ``save_*`` settings of the run decide;
    the GUI's "Save results…" passes its own folder and choices."""
    cfg = res.cfg
    h5 = cfg.save_h5 if h5 is None else h5
    txt = cfg.save_txt if txt is None else txt
    config = cfg.save_config_txt if config is None else config
    if not (h5 or txt or config):
        _log("Nothing saved (all save options are off). Use 'Save results…' to export this root.", log)
        return []
    folder = Path(folder or cfg.output_dir).expanduser()
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    voxel = np.asarray(cfg.domain_size, float) / np.asarray(cfg.domain_pixels, float)
    if cfg.legacy_axis_order:
        voxel = voxel[[1, 0, 2]]
    if txt:
        p = outputs.unique_path(folder, cfg.file_name, "txt")
        outputs.write_txt(p, res.matrix)
        files.append(p)
    if config:
        p = outputs.unique_path(folder, cfg.config_file_name, "txt")
        outputs.write_config_txt(p, cfg, res.stats)
        files.append(p)
        cfg.save_json(p.with_suffix(".json"))  # reloadable in the GUI / CLI
        files.append(p.with_suffix(".json"))
    if h5:
        p = outputs.unique_path(folder, cfg.file_name, "h5")
        outputs.write_h5(p, res.matrix, res.branching, res.skeleton.phis, res.skeleton.thetas,
                         voxel, cfg.h5_dtype, cfg.h5_compress)
        files.append(p)
    for f in files:
        _log(f"Saved {f}", log)
    return files

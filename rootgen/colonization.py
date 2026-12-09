"""Space-colonization growth of the root skeleton (array based).

Same algorithm as the original ``Simulation`` class, but nodes and attraction
points live in NumPy arrays instead of Python objects/dicts:

* distance updates for a new node are one vectorized operation over all
  attraction points (instead of a Python loop with ``np.linalg.norm`` per point);
* each iteration only visits nodes that actually own attraction points
  (instead of scanning every point for every node);
* the parent/child relation is an index array, so branch thickness is a single
  reverse pass (instead of O(n) list scans per query).

The sequential semantics are kept: a node created during an iteration
immediately "steals" attraction points from nodes processed later in the same
iteration, exactly as before.

Anti-fan guard (``cfg.anti_fan``, on by default): when the kill distance is small
compared with the step D, a tip can step past its attraction point without coming
within the kill distance. The point then survives, the same parent node grows another
child towards it every iteration, and the random horizontal forcing spreads those
children into a fan (thousands of extra nodes over many iterations). With the guard,
(1) a point is also removed when the new segment passes within the kill distance of
it, not only the new node, and (2) a node does not grow a child that nearly duplicates
one it already has (closer than D/2); the points that pulled it are retired, since
that branch already went to them. The random numbers are drawn in the same order
either way, so ``anti_fan = False`` reproduces the original roots exactly.

One deliberate change: attraction points are processed in creation order. The
original iterated a ``set`` of objects, whose order depends on memory
addresses, so two runs with the same seed gave different roots.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .config import RootConfig


@dataclass
class Skeleton:
    nodes: np.ndarray            # (N, 3) node positions, node 0 is the root (origin)
    parent: np.ndarray           # (N,) parent index, -1 for the root
    phis: list = field(default_factory=list)    # azimuth of every growth step (deg)
    thetas: list = field(default_factory=list)  # polar angle of every growth step (deg)
    iterations: int = 0
    remaining_points: int = 0
    n_trunk: int = 0             # nodes 0..n_trunk-1 are a given main-root path (taproot), not grown

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    def branch_widths(self, min_width: float) -> np.ndarray:
        """Pipe-model width: leaves get ``min_width``, parents sqrt(sum of children^2)."""
        n = self.n_nodes
        acc = np.zeros(n)
        has_child = np.zeros(n, bool)
        width = np.empty(n)
        # children always have a larger index than their parent -> one reverse pass
        for i in range(n - 1, -1, -1):
            width[i] = np.sqrt(acc[i]) if has_child[i] else min_width
            p = self.parent[i]
            if p >= 0:
                acc[p] += width[i] ** 2
                has_child[p] = True
        return width


def grow(cfg: RootConfig, points: np.ndarray, rng: np.random.RandomState, progress=None,
         trunk=None) -> Skeleton:
    """Run the space-colonization algorithm.

    ``trunk`` (optional, (k, 3) in domain units) is a main-root path, e.g. the taproot.
    Its points become the first nodes, chained parent to child, so branches sprout
    from it instead of growing a separate trunk from the origin.

    ``progress(iteration, n_iterations, n_nodes, n_points_left)`` is called after
    every iteration if given.
    """
    pts = np.asarray(points, float).reshape(-1, 3)
    m = len(pts)
    alive = np.ones(m, bool)
    closest = np.full(m, -1, np.int64)
    closest_d = np.full(m, np.inf)

    trunk = None if trunk is None else np.asarray(trunk, float).reshape(-1, 3)
    n_trunk = 0 if trunk is None else len(trunk)
    cap = max(1024, 2 * n_trunk)
    nodes = np.zeros((cap, 3))
    parent = np.full(cap, -1, np.int64)
    n_nodes = 1  # root at the origin, as in the original
    if n_trunk:
        nodes[:n_trunk] = trunk
        parent[1:n_trunk] = np.arange(n_trunk - 1)
        n_nodes = n_trunk

    d_i, d_k, step = cfg.radius_of_influence, cfg.kill_distance, cfg.step_size
    z_scale = cfg.root_end[2]
    grav = np.array([0.0, 0.0, cfg.grav_alpha])

    anti_fan = getattr(cfg, "anti_fan", False)
    children: dict[int, list[int]] = {}

    def update_closest(idx, seg_start=None):
        d = np.linalg.norm(pts - nodes[idx], axis=1)
        kill = alive & (d < d_k)
        if seg_start is not None:
            # also remove points the new segment passed by within the kill distance
            seg = nodes[idx] - seg_start
            t = np.clip((pts - seg_start) @ seg / max(seg @ seg, 1e-30), 0.0, 1.0)
            d_seg = np.linalg.norm(pts - (seg_start + t[:, None] * seg), axis=1)
            kill |= alive & (d_seg < d_k)
        upd = alive & ~kill & (d < d_i) & (d < closest_d)
        closest[upd] = idx
        closest_d[upd] = d[upd]
        alive[kill] = False

    for i in range(max(n_nodes, 1)):
        update_closest(i)
    if anti_fan:
        for i in range(1, n_trunk):
            children.setdefault(i - 1, []).append(i)

    phis, thetas = [], []
    it = 0
    for it in range(1, cfg.n_iterations + 1):
        n_existing = n_nodes
        # Only nodes that currently own points can grow this iteration. New nodes
        # can only take points away, never give them to older nodes, so this
        # candidate list is complete; ownership is re-checked per node below.
        candidates = np.unique(closest[alive & (closest >= 0)])
        for v in candidates:
            if v >= n_existing:
                continue
            owned = np.flatnonzero(alive & (closest == v))
            if owned.size == 0:
                continue
            p = pts[owned]
            vpos = nodes[v]
            diff = p - vpos
            n_c = diff / np.linalg.norm(diff, axis=1)[:, None]
            depth = p[:, 2] / z_scale
            r = rng.random_sample((owned.size, 2))  # same draw order as the original
            horiz = np.zeros_like(p)
            horiz[:, 0] = np.sign(p[:, 0]) * r[:, 0]
            horiz[:, 1] = np.sign(p[:, 1]) * r[:, 1]
            contrib = (n_c
                       + grav * np.exp(cfg.k_grav * depth)[:, None]
                       + cfg.horizontal_forcing * horiz * np.exp(-cfg.k_horizontal * depth)[:, None])
            n = contrib.sum(axis=0)
            n /= np.linalg.norm(n)

            phis.append(np.degrees(np.arctan2(n[1], n[0])))
            thetas.append(np.degrees(np.arccos(n[2])))

            new_pos = vpos + n * step
            if anti_fan:
                sib = children.get(v)
                if sib and (np.linalg.norm(nodes[sib] - new_pos, axis=1) < 0.5 * step).any():
                    # it would nearly duplicate a branch this node already has: the points
                    # pulling it there were already served by that branch, so retire them
                    alive[owned] = False
                    continue

            if n_nodes == cap:
                cap *= 2
                nodes = np.resize(nodes, (cap, 3))
                parent = np.resize(parent, cap)
            nodes[n_nodes] = new_pos
            parent[n_nodes] = v
            if anti_fan:
                children.setdefault(v, []).append(n_nodes)
            n_nodes += 1
            update_closest(n_nodes - 1, vpos if anti_fan else None)

        left = int(alive.sum())
        if progress:
            progress(it, cfg.n_iterations, n_nodes, left)
        if left == 0:
            break

    return Skeleton(nodes=nodes[:n_nodes].copy(), parent=parent[:n_nodes].copy(),
                    phis=phis, thetas=thetas, iterations=it, remaining_points=int(alive.sum()),
                    n_trunk=n_trunk)


def growth_preview(cfg: RootConfig, points: np.ndarray) -> dict:
    """What the growth parameters mean for these attraction points, before growing.

    Growth starts from a single node at the origin. Only points closer than the
    radius of influence to a node attract it; a point closer than the kill
    distance is removed. Returns the start node, how many points are in range of
    it, the expected direction of the first step (random horizontal term replaced
    by its mean) and plain-language warnings.
    """
    pts = np.asarray(points, float).reshape(-1, 3)
    start = np.zeros(3)
    d = np.linalg.norm(pts - start, axis=1) if len(pts) else np.zeros(0)
    in_range = (d < cfg.radius_of_influence) & (d >= cfg.kill_distance)
    first_dir = None
    if in_range.any():
        p = pts[in_range]
        n_c = (p - start) / d[in_range, None]
        depth = p[:, 2] / cfg.root_end[2]
        horiz = np.zeros_like(p)
        horiz[:, :2] = np.sign(p[:, :2]) * 0.5  # mean of the uniform(0, 1) draw
        contrib = (n_c + np.array([0, 0, cfg.grav_alpha]) * np.exp(cfg.k_grav * depth)[:, None]
                   + cfg.horizontal_forcing * horiz * np.exp(-cfg.k_horizontal * depth)[:, None])
        n = contrib.sum(axis=0)
        if np.linalg.norm(n) > 0:
            first_dir = n / np.linalg.norm(n)
    warnings = []
    if len(pts) and not in_range.any():
        warnings.append("no attraction point is within the radius of influence of the start node, so nothing will grow")
    if cfg.kill_distance < cfg.step_size / 2 and not getattr(cfg, "anti_fan", False):
        warnings.append("kill distance < D/2 with the anti-fan guard off: tips that step past a point "
                        "grow fans of near-identical branches")
    # how far down a sideways pull is tilted by gravitropism alone (at the surface)
    tilt = float(np.degrees(np.arctan(cfg.grav_alpha)))
    return {"start": start, "n_in_range": int(in_range.sum()), "n_points": len(pts),
            "first_dir": first_dir, "gravity_tilt_deg": tilt, "warnings": warnings}

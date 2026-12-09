"""Attraction-point ("crown") distributions.

Each sampler draws from the given RandomState in exactly the same order as the
original ``run_cuboid`` / ``run_ellipsoid`` / ``run_cylindrical`` functions.
"""
from __future__ import annotations

import numpy as np

from .config import RootConfig


def sample_cylinder(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    n = cfg.n_points
    r = rng.uniform(cfg.cyl_r_inner, cfg.cyl_r_outer, n)
    theta = rng.uniform(0, 2 * np.pi, n)
    z = rng.uniform(cfg.cyl_z_range[0], cfg.cyl_z_range[1], n)
    return np.column_stack([r * np.cos(theta), r * np.sin(theta), z])


def sample_ellipsoid(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    mean = np.asarray(cfg.ell_mean, float)
    pts = rng.multivariate_normal(mean, cfg.ell_cov, cfg.n_points)
    t = np.asarray(cfg.ell_t, float)
    inside = (t * (pts - mean) ** 2).sum(axis=1) <= cfg.ell_r ** 2
    return pts[inside]


def sample_cuboid(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    n = cfg.n_points
    x = rng.uniform(*cfg.cub_x_range, n)
    y = rng.uniform(*cfg.cub_y_range, n)
    z = rng.uniform(*cfg.cub_z_range, n)
    return np.column_stack([x, y, z])


def _uniform_disc(rng, n, radius):
    """Uniform points in discs of the given radius (array or scalar)."""
    r = np.asarray(radius) * np.sqrt(rng.uniform(0, 1, n))
    phi = rng.uniform(0, 2 * np.pi, n)
    return r * np.cos(phi), r * np.sin(phi)


def sample_cone(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    """Uniform in a (truncated) cone whose radius changes linearly with depth."""
    n = cfg.n_points
    z0, z1 = cfg.cone_z_range
    r0, r1 = cfg.cone_r_top, cfg.cone_r_bottom
    # depth density proportional to the cross-section area, so the volume is filled evenly
    zs = np.linspace(0, 1, 513)
    area = (r0 + (r1 - r0) * zs) ** 2
    cdf = np.concatenate([[0], np.cumsum((area[1:] + area[:-1]) / 2)])
    t = np.interp(rng.uniform(0, cdf[-1], n), cdf, zs) if cdf[-1] > 0 else rng.uniform(0, 1, n)
    x, y = _uniform_disc(rng, n, r0 + (r1 - r0) * t)
    return np.column_stack([x, y, z0 + (z1 - z0) * t])


def sample_sphere(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    """Uniform in a ball or a hollow spherical shell."""
    n = cfg.n_points
    ri, ro = cfg.sph_r_inner, cfg.sph_r_outer
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    r = np.cbrt(rng.uniform(ri ** 3, ro ** 3, n))
    return np.asarray(cfg.sph_center, float) + d * r[:, None]


def sample_layer(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    """Wide, shallow disc: uniform laterally, normally distributed in depth (kept >= 0)."""
    n = cfg.n_points
    x, y = _uniform_disc(rng, n, cfg.lay_radius)
    z = np.abs(rng.normal(cfg.lay_depth, cfg.lay_sd, n))
    return np.column_stack([x, y, z])


SAMPLERS = {"CY": sample_cylinder, "E": sample_ellipsoid, "C": sample_cuboid,
            "CO": sample_cone, "S": sample_sphere, "L": sample_layer}


def sample_crown(cfg: RootConfig, rng: np.random.RandomState) -> np.ndarray:
    """Return an (N, 3) array of attraction points for ``cfg.crown_type``."""
    return SAMPLERS[cfg.crown_type](cfg, rng)


# ---------------------------------------------------------------- geometry for previews
# The root sits at x = y = 0 in the middle of the domain, z = 0 at the top, z grows downward.

def domain_bounds(cfg: RootConfig):
    """(lo, hi) corners of the domain in domain units."""
    dx, dy, dz = (float(v) for v in cfg.domain_size)
    return np.array([-dx / 2, -dy / 2, 0.0]), np.array([dx / 2, dy / 2, dz])


def outside_domain(points: np.ndarray, cfg: RootConfig) -> np.ndarray:
    """Boolean mask of the points that lie outside the domain box."""
    lo, hi = domain_bounds(cfg)
    if not len(points):
        return np.zeros(0, bool)
    return ((points < lo) | (points > hi)).any(axis=1)


def _circle(cx, cy, z, r, n):
    a = np.linspace(0, 2 * np.pi, n + 1)
    return np.column_stack([cx + r * np.cos(a), cy + r * np.sin(a), np.full(n + 1, float(z))])


def _cylinder_lines(r_top, r_bottom, z0, z1, n, spokes=8):
    lines = [_circle(0, 0, z0, r_top, n), _circle(0, 0, z1, r_bottom, n)]
    for a in np.linspace(0, 2 * np.pi, spokes, endpoint=False):
        c, s = np.cos(a), np.sin(a)
        lines.append(np.array([[r_top * c, r_top * s, z0], [r_bottom * c, r_bottom * s, z1]], float))
    return [l for l in lines if np.ptp(l, axis=0).any()]


def _ellipsoid_lines(centre, axes, n, n_lat=5, n_lon=6):
    cx, cy, cz = (float(v) for v in centre)
    a, b, c = (float(v) for v in axes)
    lines = []
    for lat in np.linspace(-np.pi / 2, np.pi / 2, n_lat + 2)[1:-1]:   # horizontal rings
        ring = _circle(0, 0, 0, 1, n)
        ring[:, 0] *= a * np.cos(lat); ring[:, 1] *= b * np.cos(lat)
        ring[:, 2] = c * np.sin(lat)
        lines.append(ring + [cx, cy, cz])
    t = np.linspace(0, 2 * np.pi, n + 1)
    for lon in np.linspace(0, np.pi, n_lon, endpoint=False):         # vertical meridians
        x = a * np.cos(t) * np.cos(lon); y = b * np.cos(t) * np.sin(lon); z = c * np.sin(t)
        lines.append(np.column_stack([x + cx, y + cy, z + cz]))
    return lines


def _box_lines(lo, hi):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    c = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], float)
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
    return [c[[i, j]] for i, j in edges]


def crown_outline(cfg: RootConfig, n: int = 64):
    """Wireframe of the region the attraction points are drawn from.

    Returns ``(lines, note)``: a list of (k, 3) polylines and a short description
    (e.g. for shapes whose outline is only indicative).
    """
    ct = cfg.crown_type
    if ct == "CY":
        z0, z1 = cfg.cyl_z_range
        lines = _cylinder_lines(cfg.cyl_r_outer, cfg.cyl_r_outer, z0, z1, n)
        if cfg.cyl_r_inner > 0:
            lines += _cylinder_lines(cfg.cyl_r_inner, cfg.cyl_r_inner, z0, z1, n, spokes=4)
        return lines, "cylindrical shell"
    if ct == "C":
        lo = [cfg.cub_x_range[0], cfg.cub_y_range[0], cfg.cub_z_range[0]]
        hi = [cfg.cub_x_range[1], cfg.cub_y_range[1], cfg.cub_z_range[1]]
        return _box_lines(lo, hi), "cuboid"
    if ct == "CO":
        z0, z1 = cfg.cone_z_range
        return _cylinder_lines(cfg.cone_r_top, cfg.cone_r_bottom, z0, z1, n), "cone"
    if ct == "S":
        lines = _ellipsoid_lines(cfg.sph_center, [cfg.sph_r_outer] * 3, n)
        if cfg.sph_r_inner > 0:
            lines += _ellipsoid_lines(cfg.sph_center, [cfg.sph_r_inner] * 3, n, n_lat=3, n_lon=3)
        return lines, "sphere" if cfg.sph_r_inner <= 0 else "spherical shell"
    if ct == "E":
        axes = _ellipsoid_axes(cfg)
        return _ellipsoid_lines(cfg.ell_mean, axes, n), "cut-off ellipsoid (points are Gaussian inside it)"
    if ct == "L":
        z0, z1 = _layer_z(cfg)
        return _cylinder_lines(cfg.lay_radius, cfg.lay_radius, z0, z1, n), "layer, depth ± 2 sd"
    raise ValueError(ct)


def _ellipsoid_axes(cfg):
    t = np.maximum(np.asarray(cfg.ell_t, float), 1e-12)
    return float(cfg.ell_r) / np.sqrt(t)


def _layer_z(cfg):
    return max(0.0, cfg.lay_depth - 2 * cfg.lay_sd), cfg.lay_depth + 2 * cfg.lay_sd


def crown_bounds(cfg: RootConfig):
    """(lo, hi) bounding box of the crown shape (from its outline, not from samples)."""
    lines, _ = crown_outline(cfg)
    pts = np.concatenate(lines)
    return pts.min(0), pts.max(0)

"""3D Bresenham line drawing with a disk-shaped brush, compiled with numba.

The matrix is indexed ``[x, y, z]`` (shape = domain_pixels). The original code
wrote ``matrix[y][x][z]``, which only worked for square x/y domains; use
``RootConfig.legacy_axis_order`` if you need that layout in the saved file.

Differences from the original pure-Python version:
* ~100x faster (numba, with a NumPy fallback if numba cannot load);
* the brush is clipped voxel by voxel at the domain edge. The original dropped
  a whole brush row as soon as one voxel of it fell below index 0;
* the returned count is the number of *newly* filled voxels. The original
  counted every write, so overlapping branches were counted several times and
  VOL_PIXELS / porosity were overestimated.
"""
from __future__ import annotations

import os
from functools import lru_cache

import numpy as np

# numba is optional. On some Windows machines security policies (Smart App
# Control / WDAC) block llvmlite.dll, which raises OSError rather than
# ImportError, so catch everything and fall back to a NumPy implementation.
HAVE_NUMBA = False
NUMBA_ERROR = ""
if not os.environ.get("ROOTGEN_NO_NUMBA"):
    try:
        from numba import njit
        HAVE_NUMBA = True
    except Exception as e:  # noqa: BLE001
        NUMBA_ERROR = f"{type(e).__name__}: {e}".splitlines()[0]
if not HAVE_NUMBA:
    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

OUT_OF_BOUNDS = -1


@njit(cache=True)
def _set(m, x, y, z):
    if 0 <= x < m.shape[0] and 0 <= y < m.shape[1] and 0 <= z < m.shape[2]:
        if m[x, y, z] == 0:
            m[x, y, z] = 1
            return 1
    return 0


@njit(cache=True)
def _stamp(m, x, y, z, th, axis):
    """Disk of radius ``th`` centred on (x, y, z), perpendicular-ish to ``axis``."""
    if th == 1:
        return _set(m, x, y, z)
    count = 0
    for a in range(-th, th + 1):
        h = int(np.sqrt(th * th - a * a))
        for b in range(-h, h + 1):
            if axis == 0:
                count += _set(m, x, y + a, z + b)
            elif axis == 1:
                count += _set(m, x + a, y, z + b)
            else:
                count += _set(m, x + a, y + b, z)
    return count


@njit(cache=True)
def _line(m, x1, x2, y1, y2, z1, z2, th):
    """Integer 3D Bresenham from (x1,y1,z1) up to, not including, the end point.

    Stops at the first centre voxel outside the domain; returns OUT_OF_BOUNDS in
    the second slot when that happened.
    """
    nx, ny, nz = m.shape
    dx, dy, dz = abs(x2 - x1), abs(y2 - y1), abs(z2 - z1)
    xs = 1 if x2 > x1 else -1
    ys = 1 if y2 > y1 else -1
    zs = 1 if z2 > z1 else -1
    count = 0
    if dx >= dy and dx >= dz:
        p1, p2 = 2 * dy - dx, 2 * dz - dx
        while x1 != x2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                return count, OUT_OF_BOUNDS
            count += _stamp(m, x1, y1, z1, th, 0)
            if p1 >= 0:
                y1 += ys
                p1 -= 2 * dx
            if p2 >= 0:
                z1 += zs
                p2 -= 2 * dx
            p1 += 2 * dy
            p2 += 2 * dz
            x1 += xs
    elif dy >= dx and dy >= dz:
        p1, p2 = 2 * dx - dy, 2 * dz - dy
        while y1 != y2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                return count, OUT_OF_BOUNDS
            count += _stamp(m, x1, y1, z1, th, 1)
            if p1 >= 0:
                x1 += xs
                p1 -= 2 * dy
            if p2 >= 0:
                z1 += zs
                p2 -= 2 * dy
            p1 += 2 * dx
            p2 += 2 * dz
            y1 += ys
    else:
        p1, p2 = 2 * dy - dz, 2 * dx - dz
        while z1 != z2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                return count, OUT_OF_BOUNDS
            count += _stamp(m, x1, y1, z1, th, 2)
            if p1 >= 0:
                y1 += ys
                p1 -= 2 * dz
            if p2 >= 0:
                x1 += xs
                p2 -= 2 * dz
            p1 += 2 * dy
            p2 += 2 * dx
            z1 += zs
    return count, 0


def draw_line(matrix: np.ndarray, start, end, thickness: int, allow_out_of_bounds: bool = True) -> int:
    """Draw a thick voxel line into ``matrix`` (uint8, [x,y,z]) in place.

    ``start``/``end`` are voxel coordinates (floats are rounded like Python's
    ``round``). Returns the number of newly filled voxels.
    """
    x1, y1, z1 = (int(round(float(c))) for c in start)
    x2, y2, z2 = (int(round(float(c))) for c in end)
    if HAVE_NUMBA:
        count, status = _line(matrix, x1, x2, y1, y2, z1, z2, int(thickness))
    else:
        count, status = _line_numpy(matrix, x1, x2, y1, y2, z1, z2, int(thickness))
    if status == OUT_OF_BOUNDS and not allow_out_of_bounds:
        raise ValueError("Coordinate out of bounds (enable 'allow_out_of_bounds' to clip instead).")
    return int(count)


# --------------------------------------------------------------------------
# NumPy fallback (used when numba cannot be loaded). Same result: the centre
# line is walked in Python (a few hundred steps at most), then all brush
# voxels of the segment are set in one vectorized operation.

def _centre_line(nx, ny, nz, x1, x2, y1, y2, z1, z2):
    dx, dy, dz = abs(x2 - x1), abs(y2 - y1), abs(z2 - z1)
    xs = 1 if x2 > x1 else -1
    ys = 1 if y2 > y1 else -1
    zs = 1 if z2 > z1 else -1
    pts = []
    oob = False
    if dx >= dy and dx >= dz:
        axis, p1, p2 = 0, 2 * dy - dx, 2 * dz - dx
        while x1 != x2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                oob = True
                break
            pts.append((x1, y1, z1))
            if p1 >= 0:
                y1 += ys; p1 -= 2 * dx
            if p2 >= 0:
                z1 += zs; p2 -= 2 * dx
            p1 += 2 * dy; p2 += 2 * dz; x1 += xs
    elif dy >= dx and dy >= dz:
        axis, p1, p2 = 1, 2 * dx - dy, 2 * dz - dy
        while y1 != y2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                oob = True
                break
            pts.append((x1, y1, z1))
            if p1 >= 0:
                x1 += xs; p1 -= 2 * dy
            if p2 >= 0:
                z1 += zs; p2 -= 2 * dy
            p1 += 2 * dx; p2 += 2 * dz; y1 += ys
    else:
        axis, p1, p2 = 2, 2 * dy - dz, 2 * dx - dz
        while z1 != z2:
            if not (0 <= x1 < nx and 0 <= y1 < ny and 0 <= z1 < nz):
                oob = True
                break
            pts.append((x1, y1, z1))
            if p1 >= 0:
                y1 += ys; p1 -= 2 * dz
            if p2 >= 0:
                x1 += xs; p2 -= 2 * dz
            p1 += 2 * dy; p2 += 2 * dx; z1 += zs
    return pts, axis, oob


@lru_cache(maxsize=None)
def _brush_offsets(th, axis):
    if th == 1:
        return np.zeros((1, 3), np.int64)
    offs = []
    for a in range(-th, th + 1):
        h = int(np.sqrt(th * th - a * a))
        for b in range(-h, h + 1):
            offs.append((0, a, b) if axis == 0 else (a, 0, b) if axis == 1 else (a, b, 0))
    return np.array(offs, np.int64).reshape(-1, 3)


def _line_numpy(m, x1, x2, y1, y2, z1, z2, th):
    pts, axis, oob = _centre_line(*m.shape, x1, x2, y1, y2, z1, z2)
    status = OUT_OF_BOUNDS if oob else 0
    offs = _brush_offsets(th, axis)
    if not pts or len(offs) == 0:
        return 0, status
    vox = (np.array(pts, np.int64)[:, None, :] + offs[None, :, :]).reshape(-1, 3)
    shape = np.array(m.shape)
    vox = vox[((vox >= 0) & (vox < shape)).all(axis=1)]
    flat = np.unique(np.ravel_multi_index(vox.T, m.shape))
    mv = m.reshape(-1)  # view (matrix is C-contiguous)
    new = flat[mv[flat] == 0]
    mv[new] = 1
    return len(new), status

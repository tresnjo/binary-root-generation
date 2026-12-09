"""Morphology metrics on the voxel matrix.

Neighbour counts are computed only at the filled voxels (O(root volume), not
O(domain)), with exact integers instead of an FFT convolution on float64.
Results are identical to the original definitions, minus FFT round-off. skan
runs on the bounding box of the skeleton only.
"""
from __future__ import annotations

import inspect

import numpy as np

def bbox_slices(matrix: np.ndarray, margin: int = 1):
    """Slices of the non-zero bounding box grown by ``margin`` (clipped), or None if empty."""
    nz = [np.flatnonzero(matrix.any(axis=tuple(a for a in range(3) if a != ax))) for ax in range(3)]
    if any(len(i) == 0 for i in nz):
        return None
    return tuple(slice(max(i[0] - margin, 0), min(i[-1] + margin + 1, s)) for i, s in zip(nz, matrix.shape))


def _neighbour_counts(matrix: np.ndarray, offsets: np.ndarray):
    """For every filled voxel, the number of filled voxels at the given offsets.

    Works on the filled voxels only (O(volume), not O(domain)); voxels outside
    the domain count as empty, like the zero padding of the original convolution.
    """
    flat = np.flatnonzero(matrix.reshape(-1))
    if flat.size == 0:
        return np.zeros(0, np.int64)
    coords = np.stack(np.unravel_index(flat, matrix.shape), axis=1)
    shape = np.array(matrix.shape)
    counts = np.zeros(len(flat), np.int64)
    mv = matrix.reshape(-1)
    for off in offsets:
        nb = coords + off
        inside = ((nb >= 0) & (nb < shape)).all(axis=1)
        idx = np.ravel_multi_index(nb[inside].T, matrix.shape)
        counts[inside] += mv[idx] != 0
    return counts


_OFF6 = np.array([[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]])
_OFF26 = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)])


def surface_voxels(matrix: np.ndarray) -> int:
    """Filled voxels with 1-5 filled face neighbours (same definition as the original)."""
    n6 = _neighbour_counts(np.ascontiguousarray(matrix), _OFF6)
    return int(np.count_nonzero((n6 > 0) & (n6 < 6)))


def isolated_voxels(matrix: np.ndarray) -> int:
    """Filled voxels with no filled neighbour among the 26 surrounding ones."""
    n26 = _neighbour_counts(np.ascontiguousarray(matrix), _OFF26)
    return int(np.count_nonzero(n26 == 0))


_SKAN = None  # (Skeleton, summarize) or the error message, probed once per process


def skan_status():
    """Import skan once. Returns (available, message). skan needs numba, which some
    Windows security policies block; then the branch summary is skipped."""
    global _SKAN
    if _SKAN is None:
        import os
        if os.environ.get("ROOTGEN_NO_NUMBA"):
            _SKAN = "disabled by ROOTGEN_NO_NUMBA"
        else:
            try:
                from skan import Skeleton, summarize
                _SKAN = (Skeleton, summarize)
            except Exception as e:  # noqa: BLE001 - OSError when llvmlite.dll is blocked
                _SKAN = f"{type(e).__name__}: {e}".splitlines()[0]
    if isinstance(_SKAN, tuple):
        return True, "skan available"
    return False, f"skan unavailable ({_SKAN})"


def branching_summary(skeleton_matrix: np.ndarray, spacing):
    """skan branch table of the 1-voxel skeleton, with coordinates in the full domain.

    branch-type: 0 endpoint-endpoint, 1 junction-endpoint, 2 junction-junction, 3 cycle.
    Returns None if skan cannot be loaded.
    """
    import pandas as pd

    ok, _ = skan_status()
    if not ok:
        return None
    Skeleton, summarize = _SKAN
    sl = bbox_slices(skeleton_matrix)
    if sl is None:
        return pd.DataFrame()
    offset = np.array([s.start for s in sl])
    kw = {"separator": "-"} if "separator" in inspect.signature(summarize).parameters else {}
    df = summarize(Skeleton(skeleton_matrix[sl].astype(float), spacing=spacing), **kw)
    for ax in range(3):
        for end in ("src", "dst"):
            col = f"image-coord-{end}-{ax}"
            if col in df:
                df[col] += offset[ax]
            col = f"coord-{end}-{ax}"
            if col in df:
                df[col] += offset[ax] * spacing[ax]
    return df

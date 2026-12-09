"""3D space-colonization root generator (voxelized roots for h5/txt export)."""
from .config import RootConfig

__all__ = ["RootConfig", "RunResult", "run"]
__version__ = "1.0.0"


def __getattr__(name):
    # Imported lazily so the GUI window opens before NumPy/SciPy/numba load.
    if name in ("run", "RunResult"):
        from . import pipeline
        return getattr(pipeline, name)
    raise AttributeError(name)

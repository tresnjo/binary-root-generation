"""All tunable parameters of the root generator, in one dataclass.

Defaults reproduce the original ``config.py``. A config can be saved to / loaded
from JSON, or imported from an old-style ``config.py`` (UPPER_CASE globals).
"""
from __future__ import annotations

import json
import runpy
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

CROWN_TYPES = {
    "CY": "Cylindrical shell",
    "E": "Ellipsoid (Gaussian)",
    "C": "Cuboid",
    "CO": "Cone",
    "S": "Sphere / spherical shell",
    "L": "Shallow lateral layer",
}
CROWN_CODES = {name.lower(): code for code, name in CROWN_TYPES.items()}


# settings that existed in earlier versions and are now always on; ignored when loading
REMOVED_KEYS = {"taproot_anchors_growth"}


def _f(default, label, group, help="", **kw):
    """dataclass field carrying GUI metadata (label, group, help text)."""
    meta = {"label": label, "group": group, "help": help, **kw}
    if isinstance(default, (list, dict)):
        return field(default_factory=lambda d=default: json.loads(json.dumps(d)), metadata=meta)
    return field(default=default, metadata=meta)


@dataclass
class RootConfig:
    # ---- Geometry -------------------------------------------------------
    n_iterations: int = _f(50, "Iterations", "Geometry", "Number of space-colonization iterations")
    root_start: list = _f([0, 0, 0], "Root start [x,y,z]", "Geometry", "Origin of the main root (domain units)")
    root_end: list = _f([0, 0, 30], "Root end [x,y,z]", "Geometry", "End of the main root (domain units)")
    root_thickness: float = _f(6, "Main root thickness", "Geometry", "Radius of the main root in voxels")
    min_branch_thickness: float = _f(1, "Min branch thickness", "Geometry", "Radius of the thinnest branches (voxels)")
    max_branch_thickness: float = _f(3, "Max branch thickness", "Geometry", "Radius of the thickest branches (voxels)")
    domain_size: list = _f([20, 20, 60], "Domain size [x,y,z]", "Geometry", "Real dimensions of the domain")
    domain_pixels: list = _f([256, 256, 768], "Domain voxels [x,y,z]", "Geometry", "Number of voxels along each axis")
    buffer_layer: int = _f(0, "Buffer layer (voxels)", "Geometry", "Empty layer added at both z ends")

    # ---- Space colonization ---------------------------------------------
    radius_of_influence: float = _f(100, "Radius of influence", "Colonization")
    kill_distance: float = _f(1, "Kill distance", "Colonization")
    step_size: float = _f(2, "Step size (D)", "Colonization", "Length of each new segment")
    grav_alpha: float = _f(0.4, "Gravitropism", "Colonization", "Higher = branches go more downwards")
    horizontal_forcing: float = _f(0.4, "Horizontal forcing", "Colonization", "Higher = branches spread more laterally")
    k_grav: float = _f(0, "Gravitropism decay k", "Colonization", "Exponential decay of gravitropism with depth")
    k_horizontal: float = _f(0, "Horizontal decay k", "Colonization", "Exponential decay of horizontal forcing with depth")
    anti_fan: bool = _f(True, "Anti-fan guard", "Colonization",
                        "Stops the fans of near-identical branches at tips that keep missing a point "
                        "(happens when kill distance < step D / 2). Off = original behaviour")

    # ---- Crown (attraction point distribution) --------------------------
    crown_type: str = _f("CY", "Crown shape", "Crown", "Shape of the region the attraction points are drawn from",
                         choices=list(CROWN_TYPES))
    n_points: int = _f(40, "Number of points", "Crown", "Attraction points to sample")
    # cylinder
    cyl_z_range: list = _f([0, 30], "Cylinder z [min,max]", "Crown", crown="CY")
    cyl_r_inner: float = _f(5, "Cylinder inner radius", "Crown", crown="CY")
    cyl_r_outer: float = _f(10, "Cylinder outer radius", "Crown", crown="CY")
    # ellipsoid
    ell_mean: list = _f([0, 0, 30], "Ellipsoid mean [x,y,z]", "Crown", crown="E")
    ell_cov: list = _f([[400, 0, 0], [0, 400, 0], [0, 0, 3600]], "Ellipsoid covariance 3x3", "Crown", crown="E")
    ell_t: list = _f([20, 20, 1], "Ellipsoid weights [tx,ty,tz]", "Crown", crown="E")
    ell_r: float = _f(20, "Ellipsoid r", "Crown", crown="E")
    # cuboid
    cub_x_range: list = _f([-8, 8], "Cuboid x [min,max]", "Crown", crown="C")
    cub_y_range: list = _f([-8, 8], "Cuboid y [min,max]", "Crown", crown="C")
    cub_z_range: list = _f([0, 30], "Cuboid z [min,max]", "Crown", crown="C")
    # cone (narrow at the top, wide at the bottom by default; swap radii for an inverted cone)
    cone_z_range: list = _f([0, 30], "Cone depth [top,bottom]", "Crown", "Depth range of the cone", crown="CO")
    cone_r_top: float = _f(2, "Cone radius at top", "Crown", crown="CO")
    cone_r_bottom: float = _f(10, "Cone radius at bottom", "Crown", crown="CO")
    # sphere / spherical shell
    sph_center: list = _f([0, 0, 15], "Sphere centre [x,y,z]", "Crown", crown="S")
    sph_r_inner: float = _f(0, "Sphere inner radius", "Crown", "0 = full ball, >0 = hollow shell", crown="S")
    sph_r_outer: float = _f(12, "Sphere outer radius", "Crown", crown="S")
    # shallow lateral layer (fibrous / surface-spreading roots)
    lay_radius: float = _f(10, "Layer radius", "Crown", "Lateral extent of the layer", crown="L")
    lay_depth: float = _f(4, "Layer mean depth", "Crown", crown="L")
    lay_sd: float = _f(1.5, "Layer depth spread (sd)", "Crown", "Standard deviation of the depth", crown="L")

    # ---- Taproot --------------------------------------------------------
    taproot_style: bool = _f(True, "Taproot style", "Taproot", "Wiggly, tapering main root")
    taproot_max_dev: list = _f([15, 15], "Max deviation [x,y] (voxels)", "Taproot")
    taproot_divisions: int = _f(15, "Number of divisions", "Taproot")
    taproot_slope: float = _f(0.08, "Thickness slope", "Taproot", "Thickness loss per voxel of depth")

    # ---- Output ---------------------------------------------------------
    output_dir: str = _f("output", "Output folder", "Output")
    file_name: str = _f("test", "File name", "Output")
    config_file_name: str = _f("test_config", "Config file name", "Output")
    save_txt: bool = _f(False, "Save .txt matrix", "Output", "Write the matrix as text after every run")
    save_h5: bool = _f(False, "Save .h5 matrix", "Output", "Write the matrix as .h5 after every run "
                        "(off by default: use Save results… after a run instead)")
    save_config_txt: bool = _f(False, "Save config .txt", "Output", "Write the settings and results (.txt + .json) after every run")
    h5_dtype: str = _f("float64", "H5 data type", "Output",
                       "float64 matches the original; uint8 is 8x smaller", choices=["float64", "uint8"])
    h5_compress: bool = _f(False, "Compress .h5 (gzip)", "Output", "Much smaller file, slightly slower to write")
    legacy_axis_order: bool = _f(False, "Legacy [y,x,z] axis order", "Output",
                                 "Store the matrix as the original code did (axes 0 and 1 swapped)")

    # ---- Other ----------------------------------------------------------
    volume_threshold: int = _f(1668356, "Volume threshold (voxels)", "Other", "Stop drawing past this many filled voxels")
    allow_out_of_bounds: bool = _f(True, "Allow out-of-bounds", "Other",
                                   "If off, a branch leaving the domain raises an error")
    seed: int = _f(581263418, "Random seed", "Other")
    show_crown: bool = _f(False, "Plot attraction points", "Other", "CLI only: pop up plots")
    show_report: bool = _f(False, "Plot node cloud", "Other", "CLI only")
    show_result: bool = _f(False, "Plot voxel result", "Other", "CLI only")
    show_angles: bool = _f(False, "Plot angle distribution", "Other", "CLI only")
    show_branching: bool = _f(False, "Plot branching summary", "Other", "CLI only")

    # ------------------------------------------------------------------
    def to_dict(self) -> dict:
        return asdict(self)

    def save_json(self, path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2))

    @classmethod
    def from_dict(cls, d: dict) -> "RootConfig":
        known = {f.name for f in fields(cls)}
        d = {k: v for k, v in d.items() if k not in REMOVED_KEYS}
        unknown = set(d) - known
        if unknown:
            raise ValueError(f"Unknown config keys: {sorted(unknown)}")
        return cls(**d)

    @classmethod
    def load_json(cls, path) -> "RootConfig":
        return cls.from_dict(json.loads(Path(path).read_text()))

    @classmethod
    def from_legacy_py(cls, path) -> "RootConfig":
        """Import an old-style config.py (the UPPER_CASE globals of the original code)."""
        g = runpy.run_path(str(path))
        cfg = cls()
        mapping = {
            "NO_OF_ITERATIONS": "n_iterations", "ROOT_START": "root_start", "ROOT_END": "root_end",
            "ROOT_THICKNESS": "root_thickness", "MIN_THICKNESS_BRANCH": "min_branch_thickness",
            "MAX_THICKNESS_BRANCH": "max_branch_thickness", "DOMAIN_DIMENSIONS": "domain_size",
            "DOMAIN_PIXELS": "domain_pixels", "BUFFER_LAYER": "buffer_layer",
            "RADIUS_OF_INFLUENCE": "radius_of_influence", "KILL_DISTANCE": "kill_distance", "D": "step_size",
            "GRAV_ALPHA": "grav_alpha", "HORIZONTAL_FORCING": "horizontal_forcing", "K_GRAV": "k_grav",
            "K_HORIZONTAL": "k_horizontal", "CROWN_TYPE": "crown_type", "TAP_ROOT_STYLE": "taproot_style",
            "no_of_points": "n_points", "r_inner": "cyl_r_inner", "r_outer": "cyl_r_outer",
            "mean": "ell_mean", "cov": "ell_cov", "r": "ell_r", "SAVE_LOCATION": "output_dir",
            "FILE_NAME": "file_name", "CONFIG_FILE_NAME": "config_file_name", "SAVE_AS_TXT": "save_txt",
            "SAVE_AS_H5": "save_h5", "SAVE_CONFIG_TXT": "save_config_txt", "VOLUME_THRESHOLD": "volume_threshold",
            "SHOWCASE_RESULT": "show_result", "SHOW_ANGULAR_DISTRIBUTION": "show_angles",
            "SHOWCASE_BRANCHING_SUMMARY": "show_branching", "COORDS_OUT_OF_BOUNDS": "allow_out_of_bounds",
            "SEED": "seed",
        }
        for old, new in mapping.items():
            if old in g:
                v = g[old]
                setattr(cfg, new, list(v) if isinstance(v, tuple) else v)
        if all(k in g for k in ("t_x", "t_y", "t_z")):
            cfg.ell_t = [g["t_x"], g["t_y"], g["t_z"]]
        # The original file defines z_min/z_max twice; the last one (cuboid section) wins for
        # both the cylinder and the cuboid, so mirror that.
        if "z_min" in g and "z_max" in g:
            cfg.cyl_z_range = cfg.cub_z_range = [g["z_min"], g["z_max"]]
        if "x_min" in g:
            cfg.cub_x_range = [g["x_min"], g["x_max"]]
        if "y_min" in g:
            cfg.cub_y_range = [g["y_min"], g["y_max"]]
        cfg.validate()
        return cfg

    def validate(self) -> None:
        if self.crown_type not in CROWN_TYPES and str(self.crown_type).lower() in CROWN_CODES:
            self.crown_type = CROWN_CODES[str(self.crown_type).lower()]
        if self.crown_type not in CROWN_TYPES:
            raise ValueError(f"crown_type must be one of {list(CROWN_TYPES)}")
        for name in ("root_start", "root_end", "domain_size", "domain_pixels"):
            if len(getattr(self, name)) != 3:
                raise ValueError(f"{name} needs 3 values")
        if any(p <= 0 for p in self.domain_pixels):
            raise ValueError("domain_pixels must be positive")
        if self.root_end[2] == 0:
            raise ValueError("root_end z must be non-zero (used to scale the depth decay)")
        if self.kill_distance <= 0:
            raise ValueError("kill_distance must be > 0")
        if self.max_branch_thickness < self.min_branch_thickness:
            raise ValueError("max_branch_thickness must be >= min_branch_thickness")

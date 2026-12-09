"""Writing results: h5, flat txt matrix and the human-readable config/results file."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .config import RootConfig


def unique_path(folder, name: str, ext: str) -> Path:
    """``folder/name.ext``, or ``name(1).ext``, ``name(2).ext``... if it already exists."""
    folder = Path(folder)
    path = folder / f"{name}.{ext}"
    i = 1
    while path.exists():
        path = folder / f"{name}({i}).{ext}"
        i += 1
    return path


def write_txt(path, matrix: np.ndarray, chunk: int = 1 << 24) -> None:
    """One value per line, C order. Byte-identical to
    ``np.savetxt(path, matrix.flatten().astype(int), fmt='%.0f')`` for a 0/1
    matrix, but ~50x faster."""
    flat = matrix.reshape(-1)
    with open(path, "wb") as fh:
        for s in range(0, flat.size, chunk):
            part = flat[s:s + chunk]
            buf = np.empty((part.size, 2), np.uint8)
            buf[:, 0] = (part != 0).astype(np.uint8) + ord("0")
            buf[:, 1] = ord("\n")
            buf.tofile(fh)


def write_h5(path, matrix, branching, phis, thetas, voxel_size, dtype="float64", compress=False) -> None:
    import h5py

    opts = {"compression": "gzip", "compression_opts": 4, "chunks": True} if compress else {}
    with h5py.File(path, "w") as hf:
        hf.create_dataset("root", data=matrix.astype(dtype, copy=False), **opts)
        hf["root"].attrs["element_size_mm"] = list(voxel_size)
        if branching is not None and len(branching):
            ds = hf.create_dataset("branching_data", data=branching.to_numpy(dtype=float))
            ds.attrs["columns"] = [str(c) for c in branching.columns]
        else:
            hf.create_dataset("branching_data", data=np.zeros((0, 0)))
        hf.create_dataset("azimuth", data=np.asarray(phis, float))
        hf.create_dataset("polar", data=np.asarray(thetas, float))


def write_config_txt(path, cfg: RootConfig, stats: dict) -> None:
    lines = ["", "#### CONFIGURATION SETTINGS #### "]
    kv = [
        ("ROOT_START", cfg.root_start), ("ROOT_END", cfg.root_end), ("ROOT_THICKNESS", cfg.root_thickness),
        ("GRAVITROPISM", cfg.grav_alpha), ("K_GRAVITY", cfg.k_grav),
        ("MIN_THICKNESS_BRANCH", cfg.min_branch_thickness), ("MAX_THICKNESS_BRANCH", cfg.max_branch_thickness),
        ("DOMAIN_DIMENSIONS", cfg.domain_size), ("DOMAIN_PIXELS", cfg.domain_pixels),
        ("BUFFER_LAYER", cfg.buffer_layer), ("SEED", cfg.seed),
        ("RADIUS_OF_INFLUENCE", cfg.radius_of_influence), ("KILL_DISTANCE", cfg.kill_distance), ("D", cfg.step_size),
        ("TAP_ROOT_STYLE", cfg.taproot_style), ("HORIZONTAL_FORCING", cfg.horizontal_forcing),
        ("K_HORIZONTAL", cfg.k_horizontal), ("VOLUME_THRESHOLD", cfg.volume_threshold),
        ("NO_OF_ITERATIONS", cfg.n_iterations), ("AXIS_ORDER", "y,x,z" if cfg.legacy_axis_order else "x,y,z"),
    ]
    lines += [f"{k} = {v}" for k, v in kv]
    lines += ["", "#### ROOT RESULTS #### "]
    lines += [f"{k} = {stats[k]}" for k in
              ("VOL_PIXELS", "SURF_VOL_PIXELS", "POROSITY", "SURF_TO_VOL_RATIO", "NO_OF_BRANCHES",
               "NO_OF_ISOLATED_PIXELS", "NO_OF_NODES", "VOLUME_THRESHOLD_HIT")]
    if cfg.taproot_style:
        lines += ["", "#### TAPROOT SETTINGS #### ",
                  f"MAX_DELTA_X = {cfg.taproot_max_dev[0]}", f"MAX_DELTA_Y = {cfg.taproot_max_dev[1]}",
                  f"NO_OF_DIVS = {cfg.taproot_divisions}", f"SLOPE = {cfg.taproot_slope}"]
    lines += ["", "#### DISTRIBUTION SETTINGS #### ", f"CROWN_TYPE = {cfg.crown_type}"]
    if cfg.crown_type == "C":
        lines += [f"x_min, x_max = {cfg.cub_x_range}", f"y_min, y_max = {cfg.cub_y_range}",
                  f"z_min, z_max = {cfg.cub_z_range}", f"no_of_points = {cfg.n_points}"]
    elif cfg.crown_type == "E":
        lines += [f"mean = {cfg.ell_mean}", f"cov = {cfg.ell_cov}", f"t_x, t_y, t_z = {cfg.ell_t}",
                  f"no_of_points = {cfg.n_points}", f"r = {cfg.ell_r}"]
    elif cfg.crown_type == "CO":
        lines += [f"no_of_points = {cfg.n_points}", f"z_top, z_bottom = {cfg.cone_z_range}",
                  f"r_top, r_bottom = {[cfg.cone_r_top, cfg.cone_r_bottom]}"]
    elif cfg.crown_type == "S":
        lines += [f"no_of_points = {cfg.n_points}", f"center = {cfg.sph_center}",
                  f"r_inner, r_outer = {[cfg.sph_r_inner, cfg.sph_r_outer]}"]
    elif cfg.crown_type == "L":
        lines += [f"no_of_points = {cfg.n_points}", f"radius = {cfg.lay_radius}",
                  f"depth, depth_sd = {[cfg.lay_depth, cfg.lay_sd]}"]
    else:
        lines += [f"no_of_points = {cfg.n_points}", f"z_min, z_max = {cfg.cyl_z_range}",
                  f"r_inner, r_outer = {[cfg.cyl_r_inner, cfg.cyl_r_outer]}"]
    Path(path).write_text("\n".join(lines) + "\n")

# Binary root generation v1.0

The project combines the well-known space colonization algorithm with Bresenham's line algorithm extended to consider thicknesses of lines in order to produce realistic roots and trees. For the ones that want to understand the algorithms in detail, I heavily recommend this fantastic article [Space Colonization Algorithm](https://ciphrd.com/2019/09/11/generating-a-3d-growing-tree-using-a-space-colonization-algorithm/) by 'ciphrd' and this Wikipedia article [Bresenham's Line Algorithm](https://en.wikipedia.org/wiki/Bresenham%27s_line_algorithm).

The roots/trees are generated over a binary 3D grid. The intent of this project is to supply researchers with a tool to generate binary voxel representations of roots/trees. These representations can be used as inputs for simulations in computational fluid dynamics, and specifically those performed using the lattice Boltzmann method (LBM).

![The RootGen interface: the crown of a taproot shown inside the domain before running](docs/gui_crown.png)

## Table of contents

* [Installation](https://github.com/tresnjo/binary-root-generation#installation)
* [Usage and tips](https://github.com/tresnjo/binary-root-generation#usage-and-tips)
* [Examples](https://github.com/tresnjo/binary-root-generation#examples)
* [Troubleshooting](https://github.com/tresnjo/binary-root-generation#troubleshooting)
* [Output files](https://github.com/tresnjo/binary-root-generation#output-files)
* [Changes from the original scripts](https://github.com/tresnjo/binary-root-generation#changes-from-the-original-scripts)

## Installation

You need Python 3.10 or newer and the following packages:

* numpy, scipy, matplotlib, h5py, pandas
* optional: numba (faster voxelization) and skan (branch statistics)
* optional: plotly (the "3D in browser" view works offline with it)

```
pip install -r requirements.txt
```

`tkinter`, which the graphical interface uses, comes with the python.org installers on Windows and macOS. On Linux, install `python3-tk`.

numba and skan are optional. If they are missing or blocked, for example by Windows Smart App Control, the generator falls back to plain NumPy. The voxel matrix is identical, just a little slower, and only the skan branch statistics are skipped. See [Troubleshooting](https://github.com/tresnjo/binary-root-generation#troubleshooting).

## Usage and tips

### The interface

```
python gui.py                      # or: python -m rootgen gui
python gui.py -c my_settings.json  # start with saved settings (an old config.py also works)
```

1. **Set the parameters** in the tabs on the left: Geometry, Colonization, Crown, Taproot, Output and Other. Every setting shows its unit, and hovering over a label explains it. You can configure the root thickness, the number of points sampled in the space colonization algorithm, the domain size in mm and in voxels, and much more. There's great variability that can be extracted from this code, so I suggest you play around with the parameters yourself. See [Examples](https://github.com/tresnjo/binary-root-generation#examples) for some of the geometries that can be generated.
2. **Check the crown before running.** The *Crown in domain* tab shows the domain box (the root starts at x = y = 0 in the middle, with depth z pointing down), the outline of the crown shape, its attraction points and the main root. Points outside the domain are orange. The status bar shows how much of the domain the crown takes up. Two switches add the growth parameters at true scale. *Influence radius* shows how far a node "sees" attraction points. *Kill distance, step D* shows the kill distance around each point and the length and direction of the first growth step. The view updates as you type.
3. **Run the simulation.** The skeleton appears as soon as growth finishes, followed by the voxel metrics in the result tiles: volume, surface, surface/volume, solid fraction, nodes and branches. The plot tabs show the 3D skeleton, projections of the voxel matrix, a 3D voxel view, the growth-angle distributions and the branch lengths. *3D in browser* opens a GPU-rendered view that stays smooth for big roots.
4. **Save what you want to keep.** Nothing is written automatically, because a default-size matrix is about 400 MB as a float64 `.h5`. After each run a *Save results* dialog asks for a folder and the files you want, and shows the estimated size of each. You can choose the matrix as `.h5`, the matrix as `.txt`, or the settings and results. Press *Don't save* to skip it, or untick *Ask after every run* and use the *Save results…* button when you need it. If you tick a save option in the Output tab, every run saves those files without asking.

*Save config… / Load config…* store and load all settings as JSON. Saving the settings also writes a `.json` next to the results, so you can recreate the exact root/tree in the future.

![The skeleton of the taproot example after a run](docs/gui_skeleton.png)

### Command line and Python

```
python main.py -c my_settings.json --save h5,config     # run a JSON config and save the .h5 and settings
python main.py --set n_points=200 crown_type=E seed=1 --save txt -o results/
python main.py --legacy-config path/to/config.py         # old config.py files still work
python main.py --write-default my_settings.json          # dump all settings to edit
python main.py --help
```

Without `--save`, a command-line run saves nothing. Use any of `h5`, `txt` and `config`.

For batch runs or parameter sweeps:

```python
from rootgen import RootConfig, run

for seed in range(10):
    res = run(RootConfig(seed=seed, n_points=100, file_name=f"root_{seed}", save_h5=True))
    print(res.stats["VOL_PIXELS"], res.files)
# res.matrix (uint8, [x, y, z]), res.skeleton.nodes, res.branching (DataFrame), res.stats
```

### Crown types

The crown types are used for sampling the attraction points that the space colonization algorithm grows towards. By choosing different crown types, you can tailor the shape of the root/tree. In JSON or on the command line, use the code.

| Crown type | Code | Settings | Good for |
|---|---|---|---|
| Cylindrical shell | `CY` | depth range, inner/outer radius | taproots, columnar roots |
| Ellipsoid (Gaussian) | `E` | mean, covariance, weights, cut-off r | the original ellipsoidal crown |
| Cuboid | `C` | x/y/z ranges | filling a box |
| Cone | `CO` | depth range, radius at top and bottom (swap them for an inverted cone) | roots widening with depth |
| Sphere / spherical shell | `S` | centre, inner radius (0 = solid ball), outer radius | bush-like roots and crowns |
| Shallow lateral layer | `L` | radius, mean depth, depth spread | fibrous roots near the surface |

New crown types can be added in `rootgen/crown.py`.

### Tips

* **Kill distance and step D.** Keep the kill distance at least D/2, and preferably about D. A smaller kill distance lets a tip step past its attraction point without removing it. The same node then sprouts a new branch every iteration, and these spread into fan-shaped artifacts. The *Anti-fan guard* (Colonization tab, on by default) prevents this. It removes points that a new segment passes close to, and it stops a node from growing a near-duplicate branch. Turn it off only to reproduce roots made with earlier versions exactly.
* **Taproot.** With *Taproot style* on, a thick, tapering, slightly wiggly main root is drawn from *Root start* to *Root end*. The branches always sprout from that main root. In the original code they grew their own trunk from the origin, separately from the drawn taproot. That gave two parallel main roots near the top.
* **Radius of influence.** The default of 100 mm is larger than the whole domain, so every point attracts the nearest node from the start. A smaller radius gives more local, patchier growth. The preview shows how many points are in range of the start node.
* **Gravitropism and horizontal forcing.** Higher gravitropism sends branches downward, and higher horizontal forcing spreads them sideways. The `k` settings make either effect decay with depth.
* **Same seed, same root.** A JSON config reproduces its root voxel for voxel.
* **File size.** Set *H5 data type* to `uint8` (8× smaller) and tick *Compress .h5* (smaller again by a large factor: the default root went from 403 MB to 0.6 MB). The `.txt` matrix takes 2 bytes per voxel.
* **Visualizing large domains.** For larger domain sizes that are strenuous to visualize with matplotlib's voxel plot, use *3D in browser*, or install [VisIt](https://visit-sphinx-github-user-manual.readthedocs.io/en/v3.2.0/gui_manual/Intro/Installing_VisIt.html) and open the `.h5`.

## Examples

This chapter shows three examples of roots generated with the provided code. Each folder under `examples/` contains the settings (`.json`, loadable in the interface with *Load config…* or with `python main.py -c …`), the binary matrix as `.txt` and the figure. Running a config reproduces its `.txt` exactly. All three use a 20 × 20 × 60 mm domain at 128 × 128 × 384 voxels, so each `.txt` is 12.6 MB, one 0/1 value per line in C order over `[x, y, z]`, with z = 0 at the top. Increase *Domain voxels* for finer roots.

| | | |
|:-:|:-:|:-:|
| ![Bush-like root](examples/bush/bush.png) | ![Fibrous root system](examples/fibrous/fibrous.png) | ![Taproot](examples/taproot/taproot.png) |
| **A bush-like structure.** Spherical crown, short main root, weak gravitropism and strong horizontal forcing. | **A fibrous root system** reminiscent of grass roots. Shallow lateral layer, no taproot, 1,500 points and a small radius of influence. | **A taproot structure with thick branches.** Cylindrical-shell crown around a thick main root reaching 52 mm deep, with branches growing from it and strong gravitropism. |

`examples/default.json` holds the default settings.

## Troubleshooting

**"An Application Control policy has blocked this file"** (for example `DLL load failed while importing _path`, or a message about `llvmlite.dll`). This comes from Windows, not from this code. **Smart App Control**, or a company App Control (WDAC) policy, blocks compiled Python libraries it doesn't trust.

* If only numba/llvmlite is blocked, nothing needs fixing. The generator falls back to NumPy automatically, and the status bar shows "numba OFF". To skip the numba load attempt altogether, set `ROOTGEN_NO_NUMBA=1`.
* If matplotlib or NumPy is blocked, nothing can plot in that environment. Try these fixes in order:
  1. Create a fresh conda-forge environment:
     ```
     conda create -n rootgen -c conda-forge python=3.12 numpy scipy matplotlib h5py pandas skan numba
     conda activate rootgen
     python gui.py
     ```
  2. Or use the official Python from python.org with a venv and `pip install -r requirements.txt`.
  3. Or turn off Smart App Control (Windows Security → App & browser control). Windows does not let you turn it back on without a reset, so decide deliberately. On a work PC, ask IT.

## Output files

* **`.h5`**: dataset `root` (the voxel matrix, `float64` or `uint8`, axes `[x, y, z]`, with `attrs['element_size_mm']`), plus `branching_data` (the skan branch table, with a `columns` attribute), `azimuth` and `polar` (growth angles in degrees).
* **`.txt` matrix**: one 0/1 value per line, C order.
* **Settings + results `.txt`**: the configuration and the results: volume and surface voxels, solid fraction (`POROSITY`), surface-to-volume ratio, branches, isolated voxels and nodes. It comes with a `.json` that reloads the exact settings.

## Changes from the original scripts

This version is a rewrite of the original `main.py`, `config.py`, `utils.py`, `space_colonization.py`, `tree.py` and `bresenham3d.py`. It is about 20× faster for default settings, uses about 4× less memory, and adds the interface. With the same settings, with *Anti-fan guard* off and *Taproot style* off, it produces the same voxel matrix as the original. That was verified voxel for voxel on 8 cases. These things changed on purpose:

1. **The same seed now gives the same root.** The original iterated a Python `set` whose order depends on memory addresses.
2. **`VOL_PIXELS` counts the real filled voxels.** Overlaps used to be counted several times. **`SURF_VOL_PIXELS` is exact.** It used to be an FFT approximation.
3. **The matrix axes are `[x, y, z]`.** The original wrote `[y, x, z]`. Tick *Legacy [y,x,z] axis order* to get the old layout.
4. **Taproot settings are real settings** (deviation, divisions, slope), and cylinder and cuboid have separate depth ranges.
5. **Branches grow from the taproot**, and **the anti-fan guard** is on by default. Together they remove the double-main-root and fan artifacts. See [Tips](https://github.com/tresnjo/binary-root-generation#tips).
6. **Nothing is saved unless you ask.**

## Files

```
main.py, gui.py    entry points (command line, interface)
rootgen/
  config.py        RootConfig: every setting with defaults, JSON and legacy config.py loading
  crown.py         attraction-point crowns and their outlines
  colonization.py  space colonization growth (with the anti-fan guard)
  voxelize.py      3D Bresenham lines with a disk brush (numba, NumPy fallback)
  analysis.py      surface and isolated voxels, skan branch summary
  pipeline.py      run(): growth -> voxelize -> metrics -> (optional) save
  outputs.py       .h5 / .txt / settings writers
  plotting.py      figures for the interface and the command line
  gui.py, theme.py, cli.py
examples/          bush, fibrous, taproot (config + .txt + figure), default.json
docs/              screenshots
```

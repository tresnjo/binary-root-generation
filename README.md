# Binary root generation

The project combines the well-known space colonization algorithm with Bresenham's line algorithm extended to consider thicknesses of lines in order to produce realistic roots and trees. For the ones that want to understand the algorithms in detail, I heavily recommend this fantastic article [Space Colonization Algorithm](https://ciphrd.com/2019/09/11/generating-a-3d-growing-tree-using-a-space-colonization-algorithm/) by 'ciphrd' and this Wikipedia article [Bresenham's Line Algorithm](https://en.wikipedia.org/wiki/Bresenham%27s_line_algorithm).

The roots/trees are generated over a binary 3D grid. The intent of this project is to supply researchers with a tool to generate binary voxel representations of roots/trees. These representations can be used as inputs for simulations in computational fluid dynamics, and specifically those performed using the lattice Boltzmann method (LBM).

![The RootGen interface](docs/gui_crown.png)

## Table of contents

* [Installation](https://github.com/tresnjo/binary-root-generation#installation)
* [Usage and tips](https://github.com/tresnjo/binary-root-generation#usage-and-tips)
* [Examples](https://github.com/tresnjo/binary-root-generation#examples)

## Installation

The code requires Python 3.10 or newer. Install the required packages with `pip install -r requirements.txt`, which installs numpy, scipy, matplotlib, h5py and pandas, together with numba and skan. Tkinter, which the graphical interface uses, comes with the python.org installers on Windows and macOS. On Linux, install `python3-tk`.

numba and skan are optional. numba speeds up the voxelization and skan computes the branch statistics. If they are missing or blocked, for example by Windows Smart App Control, the code falls back to plain NumPy and produces the identical voxel matrix, only a bit slower. If Smart App Control also blocks matplotlib or NumPy, create a fresh conda-forge environment with `conda create -n rootgen -c conda-forge python=3.12 numpy scipy matplotlib h5py pandas skan numba`.

## Usage and tips

Start the interface with `python gui.py`. All parameters are found in the tabs on the left, and hovering over a label explains the setting and its unit. You can configure the root thickness, the number of points sampled in the space colonization algorithm, the domain size, the radius of influence, the kill distance, the step size D, gravitropism and much more. Settings can be saved and loaded as JSON, and old `config.py` files can be loaded as well. There's great variability that can be extracted from this code, so I suggest you play around with the parameters yourself. See [Examples](https://github.com/tresnjo/binary-root-generation#examples) for some of the geometries that can be generated.

The crown types are used for sampling the attraction points that the space colonization algorithm grows towards. There are six of them: cylindrical shell, ellipsoid, cuboid, cone, sphere and a shallow lateral layer. By choosing different crown types, you can tailor the shape of the root/tree. The *Crown in domain* tab shows the crown inside the domain before you run, so you can see how much of the domain it takes up, and it can also show the radius of influence, the kill distance and the step D at true scale. New crown types can be added in `rootgen/crown.py`.

Keep the kill distance at least D/2, and preferably around D. A smaller kill distance lets tips step past their attraction points, which gives fan-shaped artifacts at the root tips. The anti-fan guard in the Colonization tab is on by default and prevents this. When the taproot style is on, the branches grow from the taproot itself.

Nothing is saved automatically, since the matrices can take up a lot of storage. After each run you are asked which files to save: the matrix as `.h5`, the matrix as `.txt`, and the settings with the results. The same seed and settings always give the same root, so saving the settings is enough to recreate it in the future. For larger domain sizes that are strenuous to visualize with matplotlib's voxel plot, I recommend installing [VisIt](https://visit-sphinx-github-user-manual.readthedocs.io/en/v3.2.0/gui_manual/Intro/Installing_VisIt.html) and opening the `.h5`, or using the *3D in browser* button.

The code can also be run without the interface, for example `python main.py -c examples/taproot/taproot.json --save h5,config`. Run `python main.py --help` for all options.

## Examples

This chapter shows three examples of roots generated with the provided code. Each folder in `examples/` contains the settings as `.json`. Load it in the interface and run it to reproduce the exact root shown in the figure.

| | | |
|:-:|:-:|:-:|
| ![Bush-like root](examples/bush/bush.png) | ![Fibrous root system](examples/fibrous/fibrous.png) | ![Taproot](examples/taproot/taproot.png) |
| A bush like structure. | A fibrous root system reminiscent of grass roots. | A taproot structure with thick branches. |

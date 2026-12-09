"""Command line interface.

    python -m rootgen                         # run with defaults
    python -m rootgen -c my.json              # run with a JSON config
    python -m rootgen --legacy-config config.py
    python -m rootgen -c my.json --set n_points=200 crown_type=E seed=1
    python -m rootgen --write-default my.json # dump the defaults to edit
    python -m rootgen gui                     # open the graphical interface
"""
from __future__ import annotations

import argparse
import ast
import sys
from dataclasses import fields

from .config import RootConfig


def _parse_value(text):
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError):
        return text


def build_config(args) -> RootConfig:
    if args.config:
        cfg = RootConfig.load_json(args.config)
    elif args.legacy_config:
        cfg = RootConfig.from_legacy_py(args.legacy_config)
    else:
        cfg = RootConfig()
    names = {f.name for f in fields(RootConfig)}
    for item in args.set or []:
        key, _, val = item.partition("=")
        if key not in names:
            raise SystemExit(f"Unknown setting '{key}'. Valid names: {', '.join(sorted(names))}")
        setattr(cfg, key, _parse_value(val))
    if args.output_dir:
        cfg.output_dir = args.output_dir
    return cfg


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "gui":
        from .gui import main as gui_main
        return gui_main(argv[1:])

    p = argparse.ArgumentParser(prog="rootgen", description="3D space-colonization root generator")
    src = p.add_mutually_exclusive_group()
    src.add_argument("-c", "--config", help="JSON config file")
    src.add_argument("--legacy-config", help="old-style config.py with UPPER_CASE settings")
    p.add_argument("--set", nargs="*", metavar="KEY=VALUE", help="override settings, e.g. n_points=100")
    p.add_argument("-o", "--output-dir", help="output folder (overrides the config)")
    p.add_argument("--write-default", metavar="FILE", help="write the default config as JSON and exit")
    p.add_argument("--no-save", action="store_true", help="run without writing any files")
    p.add_argument("--save", metavar="FORMATS",
                   help="comma-separated outputs to write, any of h5,txt,config (saving is off by default)")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)

    if args.write_default:
        RootConfig().save_json(args.write_default)
        print(f"Wrote {args.write_default}")
        return 0

    cfg = build_config(args)
    if args.save:
        wanted = {w.strip().lower() for w in args.save.split(",") if w.strip()}
        bad = wanted - {"h5", "txt", "config"}
        if bad:
            p.error(f"--save: unknown format(s) {sorted(bad)}; use h5, txt, config")
        cfg.save_h5, cfg.save_txt, cfg.save_config_txt = "h5" in wanted, "txt" in wanted, "config" in wanted
    log = (lambda *_: None) if args.quiet else print

    def progress(it, n, nodes, left):
        if not args.quiet:
            end = "\n" if (it == n or left == 0) else ""
            print(f"\riteration {it}/{n}  nodes {nodes}  points left {left}   ", end=end, flush=True)

    if cfg.show_crown or cfg.show_report or cfg.show_result or cfg.show_angles or cfg.show_branching:
        import matplotlib.pyplot as plt
        from . import plotting
        from .crown import sample_crown
        import numpy as np

        if cfg.show_crown:
            plotting.plot_points(plt.figure(), sample_crown(cfg, np.random.RandomState(cfg.seed)), cfg)
            plt.show()

    from .pipeline import run
    res = run(cfg, progress=progress, log=log, save=not args.no_save)

    if cfg.show_report or cfg.show_result or cfg.show_angles or cfg.show_branching:
        import matplotlib.pyplot as plt
        from . import plotting

        if cfg.show_report:
            plotting.plot_skeleton(plt.figure(), res.skeleton, cfg, res.points)
        if cfg.show_result:
            plotting.plot_projections(plt.figure(figsize=(10, 5)), res.matrix, cfg)
            plotting.plot_voxels(plt.figure(), res.matrix, cfg)
        if cfg.show_angles:
            plotting.plot_angles(plt.figure(figsize=(12, 6)), res.skeleton.phis, res.skeleton.thetas)
        if cfg.show_branching:
            plotting.plot_branching(plt.figure(), res.branching)
        plt.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())

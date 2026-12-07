#!/usr/bin/env python3
"""
Run the code cells of a Jupyter notebook as a script (no Jupyter needed), with parameters:

    cd configs/Run2
    python3 ../common/run_notebook.py TrigEff.ipynb --tags ele --set YEAR=2018 PLOT_DIR=plots WRITE_SF=0
    python3 ../common/run_notebook.py DataVsMC.ipynb --set TARGET_ERA=2017 XBB_WP=none SHOW_DATA=1

--set KEY=VALUE exports NB_KEY=VALUE, read in the notebook by nb_params.param("KEY", default) (values
already exported as NB_* in the shell work too). --tags runs only the code cells carrying one of the tags
(cell metadata "tags", e.g. TrigEff: ele / mu); without it every code cell runs. The cells run in order,
in one namespace, from the notebook's directory, with the non-interactive matplotlib backend (plt.show()
does nothing). An error names the cell (<notebook>:cell<i>). The notebook file is not modified.
"""
import argparse
import json
import os
import sys
import warnings


def code_cells(nb, tags=None):
    """[(index, source)] of the code cells, optionally only those with one of `tags`."""
    out = []
    for i, cell in enumerate(nb["cells"]):
        if cell["cell_type"] != "code":
            continue
        if tags and not set(cell.get("metadata", {}).get("tags", [])) & set(tags):
            continue
        src = cell["source"]
        out.append((i, "".join(src) if isinstance(src, list) else src))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("notebook")
    ap.add_argument("--tags", nargs="+", default=None, help="run only the code cells with one of these tags")
    ap.add_argument("--set", nargs="+", default=[], metavar="KEY=VALUE", help="notebook parameters (NB_KEY)")
    args = ap.parse_args()

    path = os.path.abspath(args.notebook)
    with open(path) as f:
        nb = json.load(f)
    for item in args.set:
        key, sep, value = item.partition("=")
        if not key or not sep:
            ap.error(f"--set {item!r}: expected KEY=VALUE")
        os.environ["NB_" + key] = value
    cells = code_cells(nb, args.tags)
    if not cells:
        sys.exit(f"{args.notebook}: no code cell" + (f" tagged {args.tags}" if args.tags else ""))
    for i, src in cells:
        magic = next((l for l in src.splitlines() if l.lstrip().startswith(("%", "!"))), None)
        if magic:
            sys.exit(f"{args.notebook} cell {i}: IPython magic / shell line not supported here: {magic.strip()}")

    os.environ.setdefault("MPLBACKEND", "Agg")
    os.chdir(os.path.dirname(path))
    sys.path.insert(0, os.path.dirname(path))          # as in Jupyter: the notebook's directory is importable
    warnings.filterwarnings("ignore", message=".*non-interactive.*")      # plt.show() with Agg
    namespace = {"__name__": "__main__"}
    name = os.path.basename(path)
    for i, src in cells:
        print(f"--- {name} cell {i}", flush=True)
        exec(compile(src, f"{name}:cell{i}", "exec"), namespace)


if __name__ == "__main__":
    main()

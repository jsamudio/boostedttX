#!/usr/bin/env python3
"""
Make the analysis-note figures from one place (registry: an_figures.py).

Every figure is made in a scratch directory (<out>/.work/<run>_<key>) by its producer scripts, run in
configs/<run>, and its files are copied to <out>/<AN path>, the same layout as the AN's figures/
directory. <out>/MANIFEST.md records, per AN file, the command, the inputs, the model, the git commit
and the date. <out>/TABLES.md has the numbers of the AN tables as LaTeX rows (an_tables.py: trigger alpha
and uncertainties, eta symmetry, bins, Xbb working points, ttX cross-section uncertainty); it is rewritten
and printed after every run, or alone with --tables.

    python3 configs/common/make_an_plots.py --list                    # status of every figure
    python3 configs/common/make_an_plots.py                           # all, except the combine stage
    python3 configs/common/make_an_plots.py --stage analysis          # scripts only (fast)
    python3 configs/common/make_an_plots.py --stage notebook --only trigger_ele datamc_2018
    python3 configs/common/make_an_plots.py --only templates nn_edges
    python3 configs/common/make_an_plots.py --stage combine           # in the combine environment
    python3 configs/common/make_an_plots.py --dry-run                 # print the commands only
    python3 configs/common/make_an_plots.py --tables                  # only rewrite and print TABLES.md
    python3 configs/common/make_an_plots.py --model Run2=noOverlap_MultiWP --out an_figures_test

Copy to the AN afterwards, e.g. rsync -av an_figures/ <AN checkout>/figures/ (--exclude .work --exclude numbers
--exclude '*.md' --exclude MANIFEST.json).

Status (--list): ok (all outputs there and newer than the inputs), stale (an input is newer),
missing (an output is not there), inputs? (an input is missing: the figure cannot be made).
The commands use the interpreter that runs this script (the producers need the analysis environment).
"""
import argparse
import datetime
import glob
import json
import os
import shlex
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from an_figures import AN_SETTINGS, CONFIGS, FIGURES, Context  # noqa: E402
import an_tables  # noqa: E402

REPO = os.path.dirname(CONFIGS)
STAGES = ["analysis", "notebook", "combine"]


run_config = an_tables.run_config


def numbers_of(fig, ctx):
    """{path under <out>/numbers/: file in ctx.work} of a figure (AN table numbers), empty if none."""
    return fig.numbers(ctx) if fig.numbers else {}


def context(fig, out, models):
    s = dict(AN_SETTINGS[fig.run])
    ay = run_config(fig.run)
    years = s["years"]
    lumi = sum(l for era, l in ay.LUMI_FB.items() if ay.ERA_TO_YEAR.get(era, era) in years)
    return Context(run=fig.run, work=os.path.join(out, ".work", f"{fig.run}_{fig.key}"),
                   model=models.get(fig.run, s["model"]), years=list(years), ttlf_cut=s["ttlf_cut"],
                   card_prefix=s["card_prefix"], era_label=s["era_label"], file_label=s["file_label"],
                   com=s["com"], lumi=lumi, pickle_dir=ay.PICKLE_DIR, python=sys.executable, settings=s)


def mtime(path):
    """Newest modification time of a file, of the files matching a glob, or of the files directly in a
    directory; None if absent."""
    if any(ch in path for ch in "*?["):
        times = [os.path.getmtime(p) for p in glob.glob(path) if os.path.isfile(p)]
        return max(times) if times else None
    if os.path.isdir(path):
        times = [os.path.getmtime(p) for p in glob.glob(os.path.join(path, "*")) if os.path.isfile(p)]
        return max(times) if times else None
    return os.path.getmtime(path) if os.path.exists(path) else None


def input_time(entry, run_dir):
    """mtime of an input entry: a path or glob, or a list of alternatives (the first that exists)."""
    for alternative in (entry if isinstance(entry, (list, tuple)) else [entry]):
        t = mtime(os.path.join(run_dir, alternative))
        if t is not None:
            return t
    return None


def describe(entry, prefix=""):
    """An input entry as text; alternatives joined by 'or', each with `prefix`."""
    alternatives = entry if isinstance(entry, (list, tuple)) else [entry]
    return " or ".join(prefix + a for a in alternatives)


def status(fig, ctx, out):
    """(status, missing inputs)."""
    inputs = fig.inputs(ctx)
    times = [input_time(e, ctx.run_dir) for e in inputs]
    missing = [describe(e, f"configs/{ctx.run}/") for e, t in zip(inputs, times) if t is None]
    outputs = [os.path.join(out, p) for p in fig.outputs(ctx)] + \
              [os.path.join(out, "numbers", p) for p in numbers_of(fig, ctx)]
    if missing:
        return "inputs?", missing
    if not all(os.path.exists(p) for p in outputs):
        return "missing", []
    newest_input = max(times) if times else 0
    return ("stale" if min(os.path.getmtime(p) for p in outputs) < newest_input else "ok"), []


def git_version():
    try:
        rev = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, check=True).stdout.strip()
        return rev + ("+dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def shell(cmd, cwd):
    return f"(cd {shlex.quote(cwd)} && {' '.join(shlex.quote(str(a)) for a in cmd)})"


def make(fig, ctx, out):
    """Run the commands of a figure and copy its outputs; returns the manifest records."""
    if os.path.isdir(ctx.work):
        shutil.rmtree(ctx.work)
    os.makedirs(ctx.work)
    commands = fig.commands(ctx)
    for cmd in commands:
        print("  $", shell(cmd, ctx.run_dir), flush=True)
        subprocess.run([str(a) for a in cmd], cwd=ctx.run_dir, check=True)
    produced = fig.outputs(ctx)
    numbers = numbers_of(fig, ctx)
    absent = [f for f in list(produced.values()) + list(numbers.values()) if not os.path.exists(ctx.w(f))]
    if absent:
        raise RuntimeError(f"the commands did not write {absent} (in {ctx.work})")
    records, version, now = {}, git_version(), datetime.datetime.now().isoformat(timespec="seconds")
    for an_path, name in produced.items():
        dest = os.path.join(out, an_path)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        shutil.copy2(ctx.w(name), dest)
        print(f"  -> {an_path}")
        records[an_path] = {"figure": fig.key, "label": fig.label, "run": fig.run, "model": ctx.model,
                            "years": ctx.years, "ttlf_cut": ctx.ttlf_cut,
                            "inputs": [describe(e) for e in fig.inputs(ctx)],
                            "commands": [shell(c, ctx.run_dir) for c in commands],
                            "git": version, "date": now}
    for path, name in numbers.items():                   # AN table numbers (TABLES.md), not AN files
        dest = os.path.join(out, "numbers", path)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        shutil.copy2(ctx.w(name), dest)
        print(f"  -> numbers/{path}")
    return records


def write_manifest(out, records):
    path = os.path.join(out, "MANIFEST.json")
    manifest = json.load(open(path)) if os.path.exists(path) else {}
    manifest.update(records)
    with open(path, "w") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)
    lines = ["# AN figures", "", "Made by configs/common/make_an_plots.py; one entry per file (latest run).", "",
             "| AN file | figure | run | model | git | date |", "|---|---|---|---|---|---|"]
    for an_path, r in sorted(manifest.items()):
        lines.append(f"| `{an_path}` | {r['label']} | {r['run']} | {r['model']} | {r['git']} | {r['date']} |")
    lines.append("")
    for an_path, r in sorted(manifest.items()):
        lines += [f"## {an_path}", f"- inputs (configs/{r['run']}): " + ", ".join(f"`{i}`" for i in r["inputs"]),
                  "- commands:", "", "```", *r["commands"], "```", ""]
    with open(os.path.join(out, "MANIFEST.md"), "w") as f:
        f.write("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true", help="status of every figure, nothing is made")
    ap.add_argument("--stage", nargs="+", choices=STAGES, default=["analysis", "notebook"])
    ap.add_argument("--only", nargs="+", default=None, help="figure keys (see --list)")
    ap.add_argument("--runs", nargs="+", default=None, help="Run2 / Run3 (default: all)")
    ap.add_argument("--model", nargs="+", default=[], metavar="RUN=MODEL", help="override the AN model of a run")
    ap.add_argument("--out", default=os.path.join(REPO, "an_figures"), help="output tree (AN figures/ layout)")
    ap.add_argument("--dry-run", action="store_true", help="print the commands, run nothing")
    ap.add_argument("--fail-fast", action="store_true", help="stop at the first failing figure")
    ap.add_argument("--tables", action="store_true", help="only rewrite and print <out>/TABLES.md")
    args = ap.parse_args()

    models = dict(m.split("=", 1) for m in args.model)
    keys = {f.key for f in FIGURES}
    unknown = set(args.only or []) - keys
    if unknown:
        ap.error(f"unknown figure(s) {sorted(unknown)}; known: {sorted(keys)}")
    out = os.path.abspath(args.out)
    if args.tables:
        print(an_tables.write(out, models))
        print(f"\nWrote {os.path.join(out, 'TABLES.md')}")
        return
    selected = [f for f in FIGURES
                if (args.list or f.stage in args.stage)
                and (args.only is None or f.key in args.only)
                and (args.runs is None or f.run in args.runs)]

    if args.list:
        print(f"{'figure':<20} {'run':<5} {'stage':<9} {'status':<8} AN files (under {out})")
        for fig in selected:
            ctx = context(fig, out, models)
            st, missing = status(fig, ctx, out)
            print(f"{fig.key:<20} {fig.run:<5} {fig.stage:<9} {st:<8} " + ", ".join(fig.outputs(ctx)))
            for m in missing:
                print(f"{'':<45}missing input: {m}")
        return

    failed, records = [], {}
    for fig in selected:
        ctx = context(fig, out, models)
        print(f"\n[{fig.run} {fig.key}] {fig.note}")
        st, missing = status(fig, ctx, out)
        if missing:
            print("  missing inputs: " + "; ".join(missing))
            if not args.dry_run:
                failed.append((fig, "missing inputs"))
                continue
        if args.dry_run:
            for cmd in fig.commands(ctx):
                print("  $", shell(cmd, ctx.run_dir))
            for an_path, name in fig.outputs(ctx).items():
                print(f"  -> {an_path}  (from {name})")
            for path, name in numbers_of(fig, ctx).items():
                print(f"  -> numbers/{path}  (from {name})")
            continue
        try:
            records.update(make(fig, ctx, out))
        except (subprocess.CalledProcessError, RuntimeError, OSError) as err:
            why = f"exit status {err.returncode}" if isinstance(err, subprocess.CalledProcessError) else str(err)
            print(f"  FAILED: {why} (output above)")
            failed.append((fig, why))
            if args.fail_fast:
                break
    if records:
        write_manifest(out, records)
        print(f"\nWrote {len(records)} AN file(s) under {out} (MANIFEST.md)")
    if not args.dry_run:
        print("\n" + an_tables.write(out, models))
        print(f"\nWrote {os.path.join(out, 'TABLES.md')}")
    if failed:
        print("\nNot made: " + ", ".join(f"{f.run}/{f.key} ({why})" for f, why in failed))
        sys.exit(1)


if __name__ == "__main__":
    main()

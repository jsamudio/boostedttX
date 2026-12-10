#!/usr/bin/env python3
"""Training and validation loss curves of a SPANet training, per epoch, from its TensorBoard log.

    python3 plot_spanet_loss.py <log_dir>/version_N --label "Run 2" -o loss_run2.pdf
    python3 plot_spanet_loss.py <run2 version dir> <2024 version dir> --label "Run 2" --label 2024 -o loss.pdf

A log directory is the version_N folder SPANet writes (TensorBoard events, options.json, best_checkpoint.json).
Run where tensorboard and matplotlib are installed (the SPANet environment). Panels per training:
  - total loss: the training objective, i.e. the mean of all loss terms (assignment, detection, KL,
    regression, classification). SPANet logs the training loss as the SUM of the terms (loss/total_loss)
    and the validation loss as their MEAN (validation_loss): the training value is divided by the number of
    terms, counted from the logged per-term tags and the loss scales in options.json.
  - classification loss: classification_loss_scale x the sum of the per-head cross entropies, as
    validation_classification_loss.
Training values are the mean over the logged steps of each epoch (every log_every_n_steps). The validation
loss runs without dropout, so it can lie below the training loss. The epoch of best_checkpoint.json (the
exported weights) is marked; without that file (training stopped early, e.g. by an assignment-loss
divergence, or older SPANet) the checkpoint the export picks from the checkpoint names. Validation losses exist only for trainings with the SPANet version that logs
them (jsamudio/SPANet 51a5109, 2026-11-19); for older trainings only the training curves are drawn.
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np


def read_scalars(log_dir):
    from tensorboard.backend.event_processing.event_accumulator import EventAccumulator
    ea = EventAccumulator(log_dir, size_guidance={"scalars": 0})
    ea.Reload()
    tags = ea.Tags().get("scalars", [])
    if not tags:
        raise SystemExit(f"{log_dir}: no TensorBoard scalars (give the version_N directory)")
    return {t: np.array([(e.step, e.value) for e in ea.Scalars(t)]) for t in tags}


def per_epoch(series, epoch_of_step):
    """{epoch: mean value} of a (step, value) series."""
    epochs = epoch_of_step(series[:, 0])
    return {int(e): float(series[epochs == e, 1].mean()) for e in np.unique(epochs)}


def load(log_dir):
    s = read_scalars(log_dir)
    options = {}
    if os.path.exists(os.path.join(log_dir, "options.json")):
        options = json.load(open(os.path.join(log_dir, "options.json")))
    if "epoch" not in s:
        raise SystemExit(f"{log_dir}: no 'epoch' scalar to map the steps to epochs")
    ep_steps, ep_values = s["epoch"][:, 0], s["epoch"][:, 1]
    order = np.argsort(ep_steps, kind="stable")
    ep_steps, ep_values = ep_steps[order], ep_values[order]

    def epoch_of_step(steps):
        i = np.clip(np.searchsorted(ep_steps, steps, side="right") - 1, 0, len(ep_steps) - 1)
        return ep_values[i].astype(int)

    scale = lambda key, default=1.0: float(options.get(key, default))
    assignments = [m.group(1) for t in s if (m := re.fullmatch(r"loss/(.+)/assignment_loss", t))]
    n_terms = (len(assignments) * (scale("assignment_loss_scale") > 0)
               + sum(1 for t in s if re.fullmatch(r"loss/.+/detection_loss", t)) * (scale("detection_loss_scale") > 0)
               + ("loss/symmetric_loss" in s) * (scale("kl_loss_scale") > 0)
               + sum(1 for t in s if t.startswith("loss/regression/")) * (scale("regression_loss_scale", 0) > 0)
               + sum(1 for t in s if t.startswith("loss/classification/")) * (scale("classification_loss_scale", 0) > 0))

    out = {"n_terms": n_terms, "tags": sorted(s)}
    if "loss/total_loss" in s and n_terms:
        total = s["loss/total_loss"].copy()
        total[:, 1] /= n_terms
        out["train_total"] = per_epoch(total, epoch_of_step)
    cls_tags = [t for t in s if t.startswith("loss/classification/")]
    if cls_tags:
        steps = s[cls_tags[0]][:, 0]
        if all(len(s[t]) == len(steps) and np.array_equal(s[t][:, 0], steps) for t in cls_tags):
            values = scale("classification_loss_scale", 0) * sum(s[t][:, 1] for t in cls_tags)
            out["train_cls"] = per_epoch(np.column_stack([steps, values]), epoch_of_step)
    if "validation_loss" in s:
        out["val_total"] = per_epoch(s["validation_loss"], epoch_of_step)
    if "validation_classification_loss" in s:
        out["val_cls"] = per_epoch(s["validation_classification_loss"], epoch_of_step)

    best = os.path.join(log_dir, "best_checkpoint.json")
    out["best_epoch"] = None
    if os.path.exists(best):
        info = json.load(open(best))
        m = re.search(r"epoch=(\d+)", json.dumps(info))
        out["best_epoch"] = int(info["epoch"]) if "epoch" in info else (int(m.group(1)) if m else None)
    else:
        # No best_checkpoint.json: the training ended before trainer.fit returned (e.g. "Assignment loss has
        # diverged!", walltime) or ran SPANet before 51a5109. The export (evaluation.best_checkpoint) then takes
        # the best metric in the checkpoint names (max for accuracies, min for losses); SPANet before 51a5109
        # took the last checkpoints/epoch* name in string order (epoch=9 after epoch=12) instead.
        ckpts = sorted(glob.glob(os.path.join(log_dir, "checkpoints", "epoch*")))
        if ckpts:
            scored = [(m.group(1), float(m.group(2)), c) for c in ckpts
                      if (m := re.search(r"-([A-Za-z_]+)=(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\.ckpt$", os.path.basename(c)))]
            new_code = "checkpoint_metric" in options
            if new_code and len(scored) == len(ckpts) and len({n for n, _, _ in scored}) == 1:
                pick = (min if "loss" in scored[0][0] else max)(scored, key=lambda x: x[1])[2]
                rule = f"best {scored[0][0]} in the names"
            elif new_code:
                pick = max(ckpts, key=lambda c: int(m.group(1)) if (m := re.search(r"epoch=(\d+)", c)) else -1)
                rule = "highest epoch"
            else:
                pick, rule = ckpts[-1], "last in string order (SPANet before 51a5109)"
            m = re.search(r"epoch=(\d+)", os.path.basename(pick))
            out["best_epoch"] = int(m.group(1)) if m else None
            last_epoch = max(per_epoch_any) if (per_epoch_any := out.get("train_total") or out.get("train_cls")) else None
            print(f"    {log_dir}: no best_checkpoint.json (training ended early, last logged epoch {last_epoch}, "
                  f"or SPANet before 51a5109); saved: " + ", ".join(os.path.basename(c) for c in ckpts)
                  + f"; the export takes {os.path.basename(pick)} ({rule})")
        else:
            print(f"    {log_dir}: no best_checkpoint.json and no checkpoints/epoch*: exported epoch not marked")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("log_dirs", nargs="+", help="SPANet version_N directories")
    ap.add_argument("--label", action="append", default=[], help="one per log dir (e.g. 'Run 2', 2024)")
    ap.add_argument("--com", action="append", default=[], help="one per log dir, e.g. '13 TeV' (top right)")
    ap.add_argument("-o", "--output", default="spanet_loss.pdf")
    ap.add_argument("--log-y", action="store_true")
    args = ap.parse_args()
    labels = args.label + [os.path.basename(os.path.normpath(d)) for d in args.log_dirs[len(args.label):]]

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    try:
        import mplhep as hep
        plt.style.use(hep.style.CMS)
    except ImportError:
        hep = None

    runs = [load(d) for d in args.log_dirs]
    fig, axes = plt.subplots(len(runs), 2, figsize=(14, 6 * len(runs)), squeeze=False)
    colors = {"train": "#1f77b4", "val": "#ff7f0e"}
    for row, (run, label) in enumerate(zip(runs, labels)):
        print(f"--- {label}: {run['n_terms']} loss terms; exported epoch {run['best_epoch']}")
        if "val_total" not in run:
            print("    no validation_loss in the log (training older than SPANet 51a5109): training curves only")
        for col, (kind, title) in enumerate([("total", "Total loss (mean of the terms)"),
                                             ("cls", "Classification loss")]):
            ax = axes[row][col]
            for split, name in (("train", "Training"), ("val", "Validation")):
                d = run.get(f"{split}_{kind}")
                if d:
                    e = sorted(d)
                    ax.plot(e, [d[i] for i in e], "-o", ms=3, lw=2, color=colors[split], label=name)
            if run["best_epoch"] is not None:
                ax.axvline(run["best_epoch"], color="gray", ls="--", lw=1.5, label="Exported checkpoint")
            ax.set_xlabel("Epoch")
            ax.set_ylabel(title)
            if args.log_y:
                ax.set_yscale("log")
            ax.legend(title=label, loc="upper right")
            if hep is not None:
                com = args.com[row] if row < len(args.com) else None
                hep.cms.label("Simulation Preliminary", data=False, ax=ax, rlabel=com or "", loc=0)
        for kind in ("total", "cls"):
            t, v = run.get(f"train_{kind}", {}), run.get(f"val_{kind}", {})
            last = max(t) if t else None
            if last is not None:
                print(f"    {kind}: last epoch {last}: train {t[last]:.4f}" + (f", val {v[last]:.4f}" if last in v else ""))
    fig.tight_layout()
    fig.savefig(args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    sys.exit(main())

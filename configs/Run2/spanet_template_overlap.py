#!/usr/bin/env python3
"""
Overlap of the SPANet training events with the datacard templates, and the template bias it causes.

The SPANet training h5 and the analysis pickles come from the same MC files with the same selection
(spanet_training.SELECTION = makeDatacard.cuts), so a template event may have been a training event.
If the model is overtrained, its training events have different score distributions than unseen events
(here: tt+bb training events get lower disc values), and the templates inherit that through the
fraction f of template events that were trained on.

The h5 stores no event IDs: events are matched on the float32 MET pT (INPUTS/Met/pt = MET_pt),
the AK4 jet count (INPUTS/Event/n_jets = n_ak4jets) and the candidate fat-jet pT (INPUTS/FatJet/pt =
ZH_pt) as a check. Each template event is then
    trained     in the training file, range [0, split)  (split = dataset_limit x train_validation_split)
    validation  in the training file, range [split, dataset_limit)
    test        in the test file (parquet_to_h5.py)
    not in h5   (other ttbar decay channels, events outside the training inputs)
Only "trained" events can carry overtraining; the other three are unbiased.
Closure: with the h5 and the pickles from the same production, nearly all h5 events of the template
classes are found in the templates (printed); if not, the keys differ and f is underestimated.

Per process and region (the analysis selection, and the SR ttlf < --ttlf-cut), weighted with the
datacard weight (getZhbbWeight):
    f              weighted fraction of the template events that were trained on
    per disc threshold t (of --model):
    r              efficiency(disc >= t) of the trained events / that of the held-out (validation + test)
                   events of the same template; < 1: training events are pushed below t
    bias           template yield(disc >= t) / unbiased yield - 1, with the unbiased yield = the
                   trained events' total weight x the held-out efficiency + the non-trained events
                   above t; roughly f x (r - 1)
The uncertainty of r and bias is statistical, from the unweighted counts of the held-out events.

The h5 must be the one the scored model (--model, the scores in the pickles) was trained on; f alone
does not depend on the model. For single models only: a k-fold model (spanet_models n_folds,
../common/spanet_folds.py) scores each event with the model that did not train on it, so f = 0 by
construction (check it per fold with overtraining_check.py on the fold's test file).

    cd configs/Run2   (analysis environment, pickles of outputToPkl.py)
    python3 spanet_template_overlap.py --train <dir>/run2_train_<N>.h5 --test <dir>/run2_test_<M>.h5 \\
        -l <SPANet run directory> --model refactor_noOverlap_MultiWP [--ttlf-cut 0.2] [--per-year] \\
        [--csv overlap.csv]
"""
import argparse
import csv
import json
import os

import h5py
import numpy as np
import pandas as pd

from analysis_years import YEARS, PICKLE_DIR
from datacard_shapes import getZhbbWeight, ttlf_frac
from makeDatacard import cuts

PROCESS_CLASS = {"ttH": 0, "ttZ": 1, "tt_B": 2, "TTBar": 3}     # spanet_training.CLASSES index
NOT_IN_H5, TRAINED, VALIDATION, TEST = -1, 0, 1, 2
STATUS_NAMES = {TRAINED: "trained", VALIDATION: "validation", TEST: "test", NOT_IN_H5: "not in h5"}


def read_h5(path, status, split=None, limit=1.0):
    """Matching keys of the events of an h5 file. With split: the training file, events [0, split) are
    trained and [split, limit) validation (SPANet's contiguous ranges), the rest unused."""
    with h5py.File(path, "r") as f:
        met = np.asarray(f["INPUTS/Met/pt"][:], dtype=np.float32).reshape(-1)
        n = len(met)
        out = pd.DataFrame({"key": met.view(np.uint32), "cls": np.asarray(f["CLASSIFICATIONS/EVENT/signal"][:])})
        if "INPUTS/Event/n_jets" in f:
            out["nj"] = np.rint(np.asarray(f["INPUTS/Event/n_jets"][:]).reshape(-1)).astype(np.int64)
        if "INPUTS/FatJet/pt" in f:
            fj = np.asarray(f["INPUTS/FatJet/pt"][:], dtype=np.float32)
            out["fj"] = fj[:, 0] if fj.ndim > 1 else fj
    out["status"] = status
    if split is not None:
        upper, top = int(round(split * n)), int(round(limit * n))
        out.loc[upper:, "status"] = VALIDATION
        out = out.iloc[:top]
    print(f"{path}: {n} events" + (f", trained [0, {int(round(split * n))}), validation up to {int(round(limit * n))}"
                                   if split is not None else ""))
    return out


def read_templates(years, processes, model):
    frames = []
    for year in years:
        for proc in processes:
            path = os.path.join(PICKLE_DIR.format(year=year), f"{proc}.pkl")
            if not os.path.exists(path):
                print(f"  [WARNING] {path} missing")
                continue
            df = pd.read_pickle(path)
            df = df[cuts(df, year)]
            disc = f"disc_{model}"
            if disc not in df:
                raise KeyError(f"{path}: no {disc} column (model not in the pickles?)")
            frames.append(pd.DataFrame({
                "year": year, "process": proc,
                "key": np.asarray(df["MET_pt"], dtype=np.float32).view(np.uint32),
                "nj": np.asarray(df["n_ak4jets"]).astype(np.int64),
                "zh": np.asarray(df["ZH_pt"], dtype=np.float32),
                "w": np.asarray(getZhbbWeight(df, year), dtype=float),
                "disc": np.asarray(df[disc], dtype=float),
                "ttlf": ttlf_frac(df, model),
            }))
            print(f"  {path}: {len(df)} selected events")
    return pd.concat(frames, ignore_index=True)


def unique_merge(templates, h5, keys):
    """Left merge on exact keys; h5 events sharing a key are dropped (their template events count as
    not in h5)."""
    dup = h5.duplicated(keys, keep=False)
    m = templates.merge(h5[~dup], on=keys, how="left")
    print(f"  keys {keys}: {int(dup.sum())} ambiguous h5 events dropped, "
          f"{int(m['status'].notna().sum())} of {len(m)} template events matched")
    return m


def match(templates, h5, check_fatjet=True):
    keys = ["key", "nj"] if "nj" in h5 else ["key"]
    if "fj" in h5 and check_fatjet:
        templates = templates.assign(fjkey=templates["zh"].to_numpy(np.float32).view(np.uint32))
        h5 = h5.assign(fjkey=h5["fj"].to_numpy(np.float32).view(np.uint32))
        loose = unique_merge(templates, h5.drop(columns="fjkey"), keys)["status"].notna().sum()
        m = unique_merge(templates, h5, keys + ["fjkey"])
        if m["status"].notna().sum() < 0.9 * loose:
            print("  [WARNING] the fat-jet pT often differs from ZH_pt: check the h5 FatJet, or --no-fatjet-check")
    else:
        m = unique_merge(templates, h5, keys)
    found = m["status"].notna()
    n_h5 = h5["cls"].isin(templates["process"].map(PROCESS_CLASS).unique()).sum()
    print(f"h5 events (of the template classes) found in the templates: {int(found.sum())} of {int(n_h5)}")
    if found.sum() < 0.5 * n_h5:
        print("  [WARNING] most h5 events are not in the templates: different productions (MET, jets) or "
              "years/processes missing; f is then underestimated, not small")
    m["status"] = np.where(found, m["status"], NOT_IN_H5).astype(int)
    wrong = found & (m["cls"] != m["process"].map(PROCESS_CLASS))
    print(f"matched events whose h5 class differs from the template process: {int(wrong.sum())}")
    return m


def efficiency_ratio(d, t):
    """Trained / held-out efficiency of disc >= t, the template bias above t and their stat. errors."""
    tr, ho = d[d.status == TRAINED], d[d.status.isin([VALIDATION, TEST])]
    if tr.w.sum() <= 0 or ho.w.sum() <= 0:
        return None
    eff_tr = tr.w[tr.disc >= t].sum() / tr.w.sum()
    eff_ho = ho.w[ho.disc >= t].sum() / ho.w.sum()
    n_tr, n_ho = (tr.disc >= t).sum(), (ho.disc >= t).sum()
    if eff_ho <= 0 or n_ho == 0:
        return None
    r = eff_tr / eff_ho
    r_err = r * np.sqrt(1.0 / max(n_tr, 1) + 1.0 / n_ho)
    template = d.w[d.disc >= t].sum()
    unbiased = tr.w.sum() * eff_ho + d.w[(d.disc >= t) & (d.status != TRAINED)].sum()
    unb_err = tr.w.sum() * eff_ho / np.sqrt(n_ho)
    bias = template / unbiased - 1.0
    return {"thr": t, "n_trained_above": int(n_tr), "n_heldout_above": int(n_ho),
            "f_above": tr.w[tr.disc >= t].sum() / template if template else np.nan,
            "r": r, "r_err": r_err, "bias": bias, "bias_err": (1 + bias) * unb_err / unbiased}


def report(m, label, thresholds, rows):
    print(f"\n=== {label}")
    head = f"{'process':8}{'events':>10}{'sum w':>12}" + "".join(f"{STATUS_NAMES[s]:>12}" for s in STATUS_NAMES)
    print(head + "   (weighted fractions; f = trained)")
    for proc, d in m.groupby("process", sort=False):
        sw = d.w.sum()
        fr = {s: d.w[d.status == s].sum() / sw for s in STATUS_NAMES}
        print(f"{proc:8}{len(d):>10}{sw:>12.4g}" + "".join(f"{fr[s]:>12.3f}" for s in STATUS_NAMES))
        rows.append({"region": label, "process": proc, "thr": "", "events": len(d), "sumw": sw,
                     **{f"frac_{STATUS_NAMES[s].replace(' ', '_')}": fr[s] for s in STATUS_NAMES}})
    print(f"\n{'process':8}{'disc >=':>8}{'n tr':>8}{'n held':>8}{'f above':>9}{'r = eff tr/held':>18}{'template bias':>18}")
    for proc, d in m.groupby("process", sort=False):
        for t in thresholds:
            e = efficiency_ratio(d, t)
            if e is None:
                continue
            print(f"{proc:8}{t:>8.2f}{e['n_trained_above']:>8}{e['n_heldout_above']:>8}{e['f_above']:>9.3f}"
                  f"{e['r']:>10.3f} ± {e['r_err']:.3f}{e['bias']:>+11.3f} ± {e['bias_err']:.3f}")
            rows.append({"region": label, "process": proc, **e})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", required=True, help="training h5 of the model (parquet_to_h5.py train file)")
    ap.add_argument("--test", default=None, help="test h5 of the same conversion (optional)")
    ap.add_argument("-l", "--log-dir", default=None,
                    help="SPANet run directory: split and dataset_limit from its options.json")
    ap.add_argument("--split", type=float, default=0.95, help="train_validation_split without --log-dir")
    ap.add_argument("--model", default="refactor_noOverlap_MultiWP", help="SPANet model of the pickled scores")
    ap.add_argument("--years", nargs="+", default=YEARS)
    ap.add_argument("--processes", nargs="+", default=list(PROCESS_CLASS))
    ap.add_argument("--ttlf-cut", type=float, default=0.2, help="SR ttlf < cut (0: selection only)")
    ap.add_argument("--thresholds", nargs="+", type=float, default=[0.5, 0.7, 0.8, 0.9, 0.95])
    ap.add_argument("--per-year", action="store_true", help="also report each year separately")
    ap.add_argument("--no-fatjet-check", action="store_true", help="match on MET pT and jet count only")
    ap.add_argument("--csv", default=None, help="write the tables to this csv")
    args = ap.parse_args()

    split, limit = args.split, 1.0
    if args.log_dir:
        opts = json.load(open(os.path.join(args.log_dir, "options.json")))
        if int(opts.get("dataset_randomization", 0)) != 0:
            raise ValueError("dataset_randomization != 0: the trained events are not a contiguous range")
        limit = float(opts.get("dataset_limit", 1.0))
        split = limit * float(opts.get("train_validation_split", 0.95))
    h5 = [read_h5(args.train, TRAINED, split, limit)]
    if args.test:
        h5.append(read_h5(args.test, TEST))
    h5 = pd.concat(h5, ignore_index=True)

    print(f"Templates ({args.model}):")
    m = match(read_templates(args.years, args.processes, args.model), h5, not args.no_fatjet_check)

    rows = []
    regions = [("selection", m)]
    if args.ttlf_cut > 0:
        regions.append((f"SR ttlf < {args.ttlf_cut}", m[m.ttlf < args.ttlf_cut]))
    for label, d in regions:
        report(d, f"{label}, years {' '.join(args.years)}", args.thresholds, rows)
        if args.per_year:
            for year, dy in d.groupby("year"):
                report(dy, f"{label}, {year}", args.thresholds, rows)

    if args.csv:
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with open(args.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()

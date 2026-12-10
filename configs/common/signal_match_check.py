#!/usr/bin/env python3
"""
Is the low-score SPANet signal unmatched? Generator-level composition of the ttZ and ttH templates in the
datacard bins, from the nominal pickles (after outputToPkl, edges from makeDatacard). Run it from the run
directory: selection, binning and weights are that run's (makeDatacard.cuts, the NN edges file,
getZhbbWeight).

    cd configs/Run2 && python3 ../common/signal_match_check.py --ttlf-cut 0.2
    cd configs/Run3 && python3 ../common/signal_match_check.py --ttlf-cut 0.2 --model run3_refactor

The NN edges are set by the gen-matched signal only (DataCardShapes._signal_df: matchedGen_ZHbb_bb), but
the signal templates contain every ttZ / ttH event that passes the selection. Categories (exclusive, from
genmatcher.match_gen_sig; "jet" = Z/H candidate AK8 jet, matching dR < 0.6, gen Z/H pT > 100 GeV, |eta| < 2.4):

    bb      Z/H -> bb, both b quarks in the jet (matchedGen_ZHbb_bb: the selection of the edges)
    1b      Z/H -> bb, one b quark in the jet (matchedGen_ZHbb_b)
    0b      Z/H -> bb, jet matched to the Z/H but no b quark in it (matchedGen_ZHbb_nob)
    bb!lep  Z/H -> bb, jet matched, the lepton not matched to the top decay (matchedGenZH, not matchedGen_ZHbb)
    bb!jet  Z/H -> bb, jet not matched to the Z/H (or gen Z/H out of pT / eta)
    xx:jet  Z/H not -> bb (Z -> qq / ll / nunu, H -> non-bb), jet matched to the Z/H
    xx!jet  Z/H not -> bb, jet not matched

Printed per region, for ttZ, ttH and their sum, per reco pT channel and NN bin (summed over mass): the yield,
the MC events, and the weighted fraction of each category; a last row per channel over all NN bins. Years
pooled (the edges are common), --per-year for each year.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.getcwd())                     # the run directory (configs/Run2 or configs/Run3)
from analysis_years import PICKLE_DIR, YEARS        # noqa: E402
from datacard_shapes import getZhbbWeight, ttlf_frac   # noqa: E402
from makeDatacard import cuts, pt_bins              # noqa: E402
from spanet_models import ACTIVE_MODELS             # noqa: E402

SIGNAL = ["ttZ", "ttH"]
CHANNEL_EDGES = pt_bins + [500]                     # as DataCardShapes: pT clipped into (200, 500)
CHANNELS = range(1, len(CHANNEL_EDGES) - 1)
CATEGORIES = ["bb", "1b", "0b", "bb!lep", "bb!jet", "xx:jet", "xx!jet"]
FLAGS = ["Zbb", "Hbb", "matchedGenZH", "matchedGen_ZHbb", "matchedGen_ZHbb_bb", "matchedGen_ZHbb_b",
         "matchedGen_ZHbb_nob"]


def flag(df, name):
    return df[name].fillna(False).astype(bool).to_numpy()


def category(df):
    """Index into CATEGORIES of every event (exclusive, in the order of CATEGORIES)."""
    to_bb = flag(df, "Zbb") | flag(df, "Hbb")
    jet = flag(df, "matchedGenZH")
    zhbb = flag(df, "matchedGen_ZHbb")
    conds = [flag(df, "matchedGen_ZHbb_bb"), flag(df, "matchedGen_ZHbb_b"), flag(df, "matchedGen_ZHbb_nob"),
             to_bb & jet & ~zhbb, to_bb & ~jet, ~to_bb & jet, ~to_bb & ~jet]
    cat = np.select(conds, np.arange(len(conds)), default=-1)
    if (cat < 0).any():                              # matchedGen_ZHbb without a b-count flag: should not happen
        print(f"  [WARNING] {(cat < 0).sum()} events in no category")
    return cat


def load(year, proc, nn, region):
    path = os.path.join(PICKLE_DIR.format(year=year), f"{proc}.pkl")
    if not os.path.exists(path):
        print(f"  [WARNING] {path} missing")
        return None
    df = pd.read_pickle(path)
    missing = [c for c in FLAGS + [nn] if c not in df]
    if missing:
        raise SystemExit(f"{path}: no {missing} column(s)")
    if "process" in df:                             # the card template: process ttZ / ttH (old_ttZbb not used)
        df = df[df["process"] == proc]
    df = df[cuts(df, year) & (df[nn] >= 0)]
    df = df[np.asarray(region(df), dtype=bool)].copy()
    df["_w"] = getZhbbWeight(df, year)
    df["_ch"] = pd.cut(df["ZH_pt"].clip(CHANNEL_EDGES[0] + 1, CHANNEL_EDGES[-1] - 1), bins=CHANNEL_EDGES,
                       labels=False)
    df["_cat"] = category(df)
    return df[[nn, "_w", "_ch", "_cat"]]


def regions(model, nn, ttlf_cut):
    """[(name, row selection, {year: {channel: NN edges}})] of the cards."""
    def read(path):
        edges = json.load(open(path))
        first = next(iter(edges.values()))
        return {y: {i: np.asarray(edges.get(y, first)[f"Zhpt{i}"], dtype=float) for i in CHANNELS} for y in YEARS}

    if ttlf_cut is None:
        path = f"nn_edges_{nn}.json"
        if not os.path.exists(path):
            raise SystemExit(f"{path} not found: run makeDatacard.py first")
        print(f"NN edges from {path}")
        return [("default cards", lambda df: np.ones(len(df), dtype=bool), read(path))]
    path = f"nn_edges_{nn}_" + f"ttlf{ttlf_cut:g}".replace(".", "p") + ".json"
    if not os.path.exists(path):
        raise SystemExit(f"{path} not found: run makeDatacard.py --ttlf-cut {ttlf_cut:g} first")
    print(f"SR NN edges from {path}")
    one_bin = {y: {i: np.array([0.0, 1.0]) for i in CHANNELS} for y in YEARS}
    return [(f"SR (D_LF < {ttlf_cut:g})", lambda df: ttlf_frac(df, model) < ttlf_cut, read(path)),
            (f"CR (D_LF >= {ttlf_cut:g})", lambda df: ttlf_frac(df, model) >= ttlf_cut, one_bin)]


def table(frames, nn, edges, title):
    """frames: [(year, df)]; edges: {year: {channel: NN edges}} (common edges: any year's)."""
    print(f"\n  {title}")
    head = " ".join(f"{c:>7s}" for c in CATEGORIES)
    print(f"  {'bin':28s} {'yield':>9s} {'MC ev':>7s}  {head}")
    for i in CHANNELS:
        nbins = len(next(iter(edges.values()))[i]) - 1
        w = np.zeros((nbins, len(CATEGORIES)))
        n = np.zeros(nbins)
        for year, df in frames:
            sub = df[df["_ch"] == i]
            e = edges[year][i]
            if len(e) - 1 != nbins:
                raise SystemExit(f"Zhpt{i}: different number of NN bins per year, use --per-year")
            x = sub[nn].to_numpy(dtype=float)
            n += np.histogram(x, bins=e)[0]
            for k in range(len(CATEGORIES)):
                m = (sub["_cat"] == k).to_numpy()
                w[:, k] += np.histogram(x[m], bins=e, weights=sub["_w"].to_numpy(dtype=float)[m])[0]
        e = edges[frames[0][0]][i]
        rows = [(f"NN{b + 1} [{e[b]:.3f},{e[b + 1]:.3f}]", w[b], n[b]) for b in range(nbins)]
        rows.append(("all NN bins", w.sum(axis=0), n.sum()))
        for label, wb, nb in rows:
            tot = wb.sum()
            frac = " ".join(f"{v / tot:7.1%}" if tot > 0 else f"{'-':>7s}" for v in wb)
            print(f"  Zhpt{i} {label:22s} {tot:9.2f} {int(nb):7d}  {frac}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=ACTIVE_MODELS[0] if ACTIVE_MODELS else None)
    ap.add_argument("--ttlf-cut", type=float, default=None, help="two-step cards: SR D_LF < C and CR D_LF >= C")
    ap.add_argument("--per-year", action="store_true", help="one table per year (default: years pooled)")
    args = ap.parse_args()
    if not args.model:
        ap.error("--model: no active SPANet model in spanet_models.py")
    nn = f"disc_{args.model}"
    for name, region, edges in regions(args.model, nn, args.ttlf_cut):
        data = {p: [(y, df) for y in YEARS if (df := load(y, p, nn, region)) is not None] for p in SIGNAL}
        targets = [[y] for y in YEARS] if args.per_year else [list(YEARS)]
        for years in targets:
            label = years[0] if len(years) == 1 else "+".join(years)
            for procs in [[p] for p in SIGNAL] + [SIGNAL]:
                frames = [(y, df) for p in procs for y, df in data[p] if y in years]
                if not frames:
                    print(f"\n  {name}, {label}, {'+'.join(procs)}: no events")
                    continue
                table(frames, nn, edges, f"{name}, {label}, {'+'.join(procs)}")


if __name__ == "__main__":
    main()

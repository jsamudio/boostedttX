#!/usr/bin/env python3
"""
Is a minor process negligible? Its yield against the background of the cards and the signal in the datacard
bins, from the nominal pickles (after outputToPkl, before or after makeDatacard). Run it from the run
directory: the selection, binning and weights are that run's (makeDatacard.cuts / BACKGROUNDS, DataCardShapes,
getZhbbWeight).

    cd configs/Run2 && python3 ../common/minor_process_check.py --process QCD --ttlf-cut 0.2
    cd configs/Run3 && python3 ../common/minor_process_check.py --process VV

Regions: as the default cards (disc_<model> >= 0; NN edges nn_edges_disc_<model>.json if it exists, else
derived as makeDatacard: weighted signal quantiles, years pooled), or with --ttlf-cut C as the two-step cards:
SR (D_LF < C, edges nn_edges_disc_<model>_ttlf<C>.json from makeDatacard.py --ttlf-cut C) and CR (D_LF >= C,
one NN bin per channel). Reco pT channels Zhpt1-3 (pT clipped as DataCardShapes), mass bins of makeDatacard.

Printed per region and year: the total yield of every process; per channel and NN bin (summed over mass): the
process, the card background without it, the signal, process / background, process / signal, the background
MC statistical uncertainty, the process's own, and its number of MC events (a few events with large weights,
as QCD: the ratio is poorly known); the largest process / background over all (NN, mass) bins.

A process well below 1% of the background everywhere, and well below the background MC statistical
uncertainty, can be left out; the final check is the expected result with and without it in the cards.
Was Run3/vv_check.py (VV, 2026-12-01: 0.026% of the 2024 background, at most 0.44% in a bin).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.getcwd())                     # the run directory (configs/Run2 or configs/Run3)
from analysis_years import PICKLE_DIR, YEARS        # noqa: E402
from datacard_shapes import DataCardShapes, getZhbbWeight, ttlf_frac   # noqa: E402
from makeDatacard import BACKGROUNDS, cuts, mass_bins, pt_bins         # noqa: E402
from spanet_models import ACTIVE_MODELS             # noqa: E402

SIGNAL = ["ttZ", "ttH"]
CHANNEL_EDGES = pt_bins + [500]
CHANNELS = range(1, len(CHANNEL_EDGES) - 1)


def load(year, proc, nn, region):
    path = os.path.join(PICKLE_DIR.format(year=year), f"{proc}.pkl")
    if not os.path.exists(path):
        print(f"  [WARNING] {path} missing")
        return None
    df = pd.read_pickle(path)
    df = df[cuts(df, year) & (df[nn] >= 0)]
    df = df[np.asarray(region(df), dtype=bool)].copy()
    df["_w"] = getZhbbWeight(df, year)
    df["_ch"] = pd.cut(df["ZH_pt"].clip(CHANNEL_EDGES[0] + 1, CHANNEL_EDGES[-1] - 1), bins=CHANNEL_EDGES, labels=False)
    return df


def hists(df, nn, shapes, year):
    """{channel: (sum w, sum w^2, MC events)} as 2D (NN, mass) arrays."""
    out = {}
    for i in CHANNELS:
        sub = df[df["_ch"] == i]
        x, m, w = sub[nn].to_numpy(), sub["ZH_M"].to_numpy(), sub["_w"].to_numpy()
        h = shapes[year][i]
        out[i] = (h(x, m, weights=w)[0], h(x, m, weights=w * w)[0], h(x, m)[0])
    return out


def regions(model, nn, ttlf_cut):
    """[(name, row selection, DataCardShapes)] of the cards."""
    if ttlf_cut is None:
        edges_file = f"nn_edges_{nn}.json"
        if os.path.exists(edges_file):
            print(f"NN edges from {edges_file}")
            shapes = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, edges_file=edges_file)
        else:
            print("NN edges derived as makeDatacard (signal quantiles, years pooled)")
            shapes = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, common_binning=True)
        return [("default cards", lambda df: np.ones(len(df), dtype=bool), shapes)]
    edges_file = f"nn_edges_{nn}_" + f"ttlf{ttlf_cut:g}".replace(".", "p") + ".json"
    if not os.path.exists(edges_file):
        raise SystemExit(f"{edges_file} not found: run makeDatacard.py --ttlf-cut {ttlf_cut:g} first")
    print(f"SR NN edges from {edges_file}")
    sr = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, edges_file=edges_file)
    one_bin = {y: {f"Zhpt{i}": [0.0, 1.0] for i in CHANNELS} for y in YEARS}
    cr = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, edges=one_bin)
    return [(f"SR (D_LF < {ttlf_cut:g})", lambda df: ttlf_frac(df, model) < ttlf_cut, sr),
            (f"CR (D_LF >= {ttlf_cut:g})", lambda df: ttlf_frac(df, model) >= ttlf_cut, cr)]


def check(proc, h, name, year):
    bkg = [p for p in BACKGROUNDS if p in h and p != proc]
    sig = [p for p in SIGNAL if p in h]
    tot_p = sum(h[proc][i][0].sum() for i in CHANNELS)
    tot_b = sum(h[p][i][0].sum() for p in bkg for i in CHANNELS)
    n_mc = int(sum(h[proc][i][2].sum() for i in CHANNELS))
    print(f"\n  {name}, {year}: {proc} / background ({'+'.join(bkg)}), all bins: "
          f"{tot_p / tot_b if tot_b else np.nan:.4%}  ({tot_p:.2f} of {tot_b:.1f} events; {n_mc} {proc} MC events)")
    print(f"  {'bin':10s} {proc:>9s} {'bkg':>10s} {'signal':>8s} {proc + '/bkg':>9s} {proc + '/sig':>9s} "
          f"{'bkg stat':>9s} {proc + ' stat':>9s} {'MC ev':>6s}")
    worst2d = 0.0
    for i in CHANNELS:
        p, p2, pn = h[proc][i]
        b = sum(h[q][i][0] for q in bkg)
        b2 = sum(h[q][i][1] for q in bkg)
        s = sum(h[q][i][0] for q in sig) if sig else np.zeros_like(b)
        with np.errstate(divide="ignore", invalid="ignore"):
            worst2d = max(worst2d, float(np.nanmax(np.where(b > 0, p / b, 0.0))))
        for k in range(p.shape[0]):                         # NN bins, summed over mass
            v, bb, ss = p[k].sum(), b[k].sum(), s[k].sum()
            bstat = np.sqrt(b2[k].sum()) / bb if bb > 0 else float("nan")
            pstat = np.sqrt(p2[k].sum()) / v if v > 0 else float("nan")
            print(f"  Zhpt{i} NN{k + 1:<2d} {v:9.3f} {bb:10.2f} {ss:8.2f} {v / bb if bb else np.nan:9.3%} "
                  f"{v / ss if ss else np.nan:9.2%} {bstat:9.2%} {pstat:9.0%} {int(pn[k].sum()):6d}")
    print(f"  largest {proc} / background over all (NN, mass) bins: {worst2d:.3%}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--process", default="QCD", help="pickled process to check (e.g. QCD, VV)")
    ap.add_argument("--model", default=ACTIVE_MODELS[0] if ACTIVE_MODELS else None)
    ap.add_argument("--ttlf-cut", type=float, default=None, help="two-step cards: SR D_LF < C and CR D_LF >= C")
    args = ap.parse_args()
    if not args.model:
        ap.error("--model: no active SPANet model in spanet_models.py")
    nn = f"disc_{args.model}"
    processes = list(dict.fromkeys(SIGNAL + BACKGROUNDS + [args.process]))
    for name, region, shapes in regions(args.model, nn, args.ttlf_cut):
        for year in YEARS:
            h = {}
            print(f"\n{name}, {year}: selected yields")
            for proc in processes:
                df = load(year, proc, nn, region)
                if df is None:
                    continue
                h[proc] = hists(df, nn, shapes, year)
                print(f"  {proc:10s} {df['_w'].sum():12.2f}   ({len(df)} MC events)")
            if args.process not in h:
                print(f"  no {args.process} pickle")
                continue
            check(args.process, h, name, year)


if __name__ == "__main__":
    main()

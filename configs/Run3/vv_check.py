#!/usr/bin/env python3
"""
Is VV negligible in Run 3? Yields of VV against the total background and the signal in the bins of the
default datacard, from the nominal pickles (run after outputToPkl, before or after makeDatacard).

Selection and binning as makeDatacard.py (default cards): makeDatacard.cuts, disc_<model> >= 0, reco pT
channels Zhpt1-3 (pT clipped as DataCardShapes), NN edges of nn_edges_disc_<model>.json if it exists, else
derived as makeDatacard does (weighted signal quantiles, years pooled), mass bins. Weight: getZhbbWeight.

Printed per year: the total yield of each process; per channel and NN bin (summed over mass): VV, the
background without VV, the signal, VV / background, VV / signal, and 10% of VV (its current lnN placeholder)
against the background MC statistical uncertainty; the largest VV / background over all (NN, mass) bins.

    python3 vv_check.py [--model M]

VV small everywhere (e.g. < 1% of the background, and well below the background MC stat. uncertainty) is
the case for leaving it out; the final check is the expected result with and without VV in the cards.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

from analysis_years import PICKLE_DIR, YEARS
from datacard_shapes import DataCardShapes, getZhbbWeight
from makeDatacard import cuts, mass_bins, pt_bins
from outputToPkl import PROCESSES
from spanet_models import ACTIVE_MODELS

SIGNAL = ["ttZ", "ttH"]
BACKGROUND = [p for p in PROCESSES if p not in SIGNAL]
CHANNEL_EDGES = pt_bins + [500]
CHANNELS = range(1, len(CHANNEL_EDGES) - 1)


def load(year, proc, nn):
    path = os.path.join(PICKLE_DIR.format(year=year), f"{proc}.pkl")
    if not os.path.exists(path):
        print(f"  [WARNING] {path} missing")
        return None
    df = pd.read_pickle(path)
    df = df[cuts(df, year) & (df[nn] >= 0)].copy()
    df["_w"] = getZhbbWeight(df, year)
    df["_ch"] = pd.cut(df["ZH_pt"].clip(CHANNEL_EDGES[0] + 1, CHANNEL_EDGES[-1] - 1), bins=CHANNEL_EDGES, labels=False)
    return df


def hists(df, nn, hist2d, year):
    """{channel: (sum w, sum w^2)} as 2D (NN, mass) arrays."""
    out = {}
    for i in CHANNELS:
        sub = df[df["_ch"] == i]
        x, m, w = sub[nn].to_numpy(), sub["ZH_M"].to_numpy(), sub["_w"].to_numpy()
        out[i] = (hist2d[year][i](x, m, weights=w)[0], hist2d[year][i](x, m, weights=w * w)[0])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=ACTIVE_MODELS[0])
    args = ap.parse_args()
    nn = f"disc_{args.model}"
    edges_file = f"nn_edges_{nn}.json"
    if os.path.exists(edges_file):
        print(f"NN edges from {edges_file}")
        hist2d = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, edges_file=edges_file)
    else:
        print("NN edges derived as makeDatacard (signal quantiles, years pooled)")
        hist2d = DataCardShapes(pt_bins, mass_bins, nn=nn, years=YEARS, common_binning=True)

    for year in YEARS:
        h = {}
        print(f"\n{year}: selected yields")
        for proc in PROCESSES:
            df = load(year, proc, nn)
            if df is None:
                continue
            h[proc] = hists(df, nn, hist2d, year)
            print(f"  {proc:10s} {df['_w'].sum():12.2f}   ({len(df)} MC events)")
        if "VV" not in h:
            print("  no VV pickle")
            continue
        bkg = [p for p in BACKGROUND if p in h and p != "VV"]
        sig = [p for p in SIGNAL if p in h]
        tot_vv = sum(h["VV"][i][0].sum() for i in CHANNELS)
        tot_b = sum(h[p][i][0].sum() for p in bkg for i in CHANNELS)
        print(f"  VV / background (without VV), all bins: {tot_vv / tot_b:.4%}")

        print(f"\n  {'bin':10s} {'VV':>9s} {'bkg':>10s} {'signal':>8s} {'VV/bkg':>8s} {'VV/sig':>8s} "
              f"{'0.1VV/bkg':>10s} {'bkg stat':>9s} {'VV stat':>8s}")
        worst2d = 0.0
        for i in CHANNELS:
            vv, vv2 = h["VV"][i]
            b = sum(h[p][i][0] for p in bkg)
            b2 = sum(h[p][i][1] for p in bkg)
            s = sum(h[p][i][0] for p in sig) if sig else np.zeros_like(b)
            with np.errstate(divide="ignore", invalid="ignore"):
                worst2d = max(worst2d, float(np.nanmax(np.where(b > 0, vv / b, 0.0))))
            for k in range(vv.shape[0]):                        # NN bins, summed over mass
                v, bb, ss = vv[k].sum(), b[k].sum(), s[k].sum()
                bstat = np.sqrt(b2[k].sum()) / bb if bb > 0 else float("nan")
                vstat = np.sqrt(vv2[k].sum()) / v if v > 0 else float("nan")
                print(f"  Zhpt{i} NN{k + 1:<2d} {v:9.3f} {bb:10.2f} {ss:8.2f} {v / bb if bb else np.nan:8.3%} "
                      f"{v / ss if ss else np.nan:8.2%} {0.1 * v / bb if bb else np.nan:10.4%} {bstat:9.2%} "
                      f"{vstat:8.0%}")
        print(f"  largest VV / background over all (NN, mass) bins: {worst2d:.3%}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
ROC curves and normalized score shapes of a SPANet model on the analysis samples (Run 3).
Run 3 copy of configs/Run2/plot_spanet_roc.py (keep the two in line): 13.6 TeV, the backgrounds of the
Run 3 cards (makeDatacard.BACKGROUNDS: no VV, no QCD), all years together labelled Run 3, the
luminosity in whole fb-1 (2024: 110).

Reads the analysis pickles (outputToPkl.py: PICKLE_DIR / <process>.pkl) and uses the discriminant
disc_<model> = sig / (sig + ttbb + ttlf), the event weight of the datacards (getZhbbWeight) and,
by default, the datacard selection (makeDatacard.cuts: >= 5 AK4, 2 b outside the candidate,
Xbb >= LP, MET, 50 < ZH_M < 200).

    python3 plot_spanet_roc.py                          # active model, all years + combined
    python3 plot_spanet_roc.py --model run3_refactor --years 2024 --selection none

Outputs (in --outdir): roc_<model>_<year>.pdf/.png, score_<model>_<year>.pdf/.png (--yields: yields_<model>_<year>), and the AUCs on
stdout. Signal = ttH + ttZ; ROC backgrounds: all, tt+B, tt+LF/C. CMS style and labels from mplhep
(--com: centre-of-mass energy label, default 13.6 TeV). Several years: also <name>_<model>_Run3 (all
together).
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import pandas as pd

from analysis_years import YEARS, PICKLE_DIR, LUMI_FB
from datacard_shapes import getZhbbWeight
from spanet_models import ACTIVE_MODELS

# process groups of the shape plot, in a fixed color order (signal solid, background dashed)
GROUPS = {
    "ttH":        {"processes": ["ttH"], "label": r"$t\bar{t}H$", "signal": True},
    "ttZ":        {"processes": ["ttZ"], "label": r"$t\bar{t}Z$", "signal": True},
    "tt_B":       {"processes": ["tt_B"], "label": r"$t\bar{t}+B$", "signal": False},
    "TTBar":      {"processes": ["TTBar"], "label": r"$t\bar{t}$+LF/C", "signal": False},
    "minor":      {"processes": ["SingleTop", "ttX", "VJets"], "label": "Minor (t, ttX, V+jets)",
                   "signal": False},
}
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
SIGNAL = ["ttH", "ttZ"]
ROC_BACKGROUNDS = {"all": ["tt_B", "TTBar", "SingleTop", "ttX", "VJets"],
                   "tt_B": ["tt_B"], "TTBar": ["TTBar"]}
ROC_LABELS = {"all": "all backgrounds", "tt_B": r"$t\bar{t}+B$", "TTBar": r"$t\bar{t}$+LF/C"}
COMBINED, COMBINED_LABEL = "Run3", "Run 3"       # key / label of all years together


def load(years, model, selection, score_name="disc"):
    """One DataFrame per year with process, score (column <score_name>_<model>) and weight."""
    if selection == "datacard":
        from makeDatacard import cuts
    score = f"{score_name}_{model}"
    out = {}
    processes = sorted({p for g in GROUPS.values() for p in g["processes"]})
    for year in years:
        frames = []
        for proc in processes:
            path = os.path.join(PICKLE_DIR.format(year=year), f"{proc}.pkl")
            if not os.path.exists(path):
                continue
            df = pd.read_pickle(path)
            if score not in df:
                raise SystemExit(f"{path} has no column {score}: rerun outputToPkl.py with the model active")
            if selection == "datacard":
                df = df[cuts(df, year)]
            frames.append(pd.DataFrame({"process": proc, "score": df[score].to_numpy(),
                                        "weight": getZhbbWeight(df, year).to_numpy()}))
        if frames:
            out[year] = pd.concat(frames, ignore_index=True)
        else:
            print(f"  [skip] no pickles for {year} in {PICKLE_DIR.format(year=year)}")
    return out


def roc(score_s, w_s, score_b, w_b):
    """(signal efficiency, background efficiency, AUC) scanning the cut on the score."""
    cuts = np.unique(np.concatenate([score_s, score_b]))[::-1]
    def eff(score, w):
        order = np.argsort(score)[::-1]
        cum = np.concatenate([[0.], np.cumsum(w[order])]) / w.sum()
        idx = np.searchsorted(-score[order], -cuts, side="right")      # events with score >= cut
        return cum[idx]
    eff_s, eff_b = np.concatenate([[0.], eff(score_s, w_s)]), np.concatenate([[0.], eff(score_b, w_b)])
    trapezoid = getattr(np, "trapezoid", None) or np.trapz
    auc = float(trapezoid(eff_s, eff_b))
    return eff_s, eff_b, auc


def plot_year(df, year, model, outdir, bins, score_name="disc", cut=None, yields=False, com=13.6):
    tag = f"{model}_{year}" if score_name == "disc" else f"{score_name}_{model}_{year}"
    sig = df[df.process.isin(SIGNAL)]
    aucs = {}

    # ---- ROC
    fig, ax = plt.subplots()
    for (name, procs), color, ls in zip(ROC_BACKGROUNDS.items(), ["#2a78d6", "#1baf7a", "#eda100"], ["-", "--", ":"]):
        bkg = df[df.process.isin(procs)]
        if bkg.empty or sig.empty:
            continue
        eff_s, eff_b, auc = roc(sig.score.to_numpy(), sig.weight.to_numpy(),
                                bkg.score.to_numpy(), bkg.weight.to_numpy())
        aucs[name] = auc
        ax.plot(eff_s, eff_b, color=color, ls=ls, lw=3,
                label=f"{ROC_LABELS[name]} (AUC = {auc:.3f})")
    ax.plot([0, 1], [0, 1], color="#b0b0a8", lw=1, ls="-", zorder=0)
    ax.set_xlabel(r"Signal efficiency ($t\bar{t}H + t\bar{t}Z$)")
    ax.set_ylabel("Background efficiency")
    ax.set_yscale("log")
    ax.set_xlim(0, 1)
    ax.set_ylim(1e-3, 1.05)
    ax.legend(loc="lower right", title=f"SPANet {model}")
    _label(ax, year, com=com)
    _save(fig, outdir, f"roc_{tag}")

    # ---- score shapes: unit area, or (yields) weighted event yields on a log scale
    fig, ax = plt.subplots()
    edges = np.linspace(0, 1, bins + 1)
    for (name, g), color in zip(GROUPS.items(), COLORS):
        sel = df[df.process.isin(g["processes"])]
        if sel.empty or sel.weight.sum() == 0:
            continue
        h, _ = np.histogram(sel.score, edges, weights=sel.weight)
        h2, _ = np.histogram(sel.score, edges, weights=sel.weight ** 2)
        norm = 1.0 if yields else h.sum()
        hep.histplot(h / norm, edges, yerr=np.sqrt(h2) / norm, histtype="step", color=color, lw=3,
                     ls="-" if g["signal"] else "--", label=g["label"], ax=ax)
    ax.set_xlabel("SPANet score" if score_name == "disc" else f"SPANet {score_name}")
    ax.set_xlim(0, 1)
    if yields:
        ax.set_ylabel("Events")
        ax.set_yscale("log")
        lo, hi = ax.get_ylim()
        ax.set_ylim(max(lo, 1e-2), hi * 1e3)       # headroom for the legend
    else:
        ax.set_ylabel("a.u.")
        ax.set_ylim(0, 1.5 * ax.get_ylim()[1])    # headroom for the legend
    if cut is not None:
        ax.axvline(cut, color="#b0b0a8", lw=2, ls="-.")
    ax.legend(loc="upper center", ncol=2, fontsize="small", title=f"SPANet {model}")
    _label(ax, year, lumi=yields, com=com)
    _save(fig, outdir, f"{'yields' if yields else 'score'}_{tag}")
    return aucs


def _label(ax, year, lumi=False, com=13.6):
    """'CMS Simulation Preliminary' + era / sqrt(s); luminosity only for event yields."""
    era = COMBINED_LABEL if year == COMBINED else year
    if lumi:
        fb = sum(v for k, v in LUMI_FB.items() if year == COMBINED or k.startswith(year))
        hep.cms.label("Preliminary", data=False, rlabel=f"{fb:.0f} fb$^{{-1}}$ ({com:g} TeV)", ax=ax)
    else:
        hep.cms.label("Preliminary", data=False, rlabel=f"{era} ({com:g} TeV)", ax=ax)


def _save(fig, outdir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), bbox_inches="tight", dpi=150)
    print(f"  wrote {os.path.join(outdir, name)}.pdf/.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=ACTIVE_MODELS[0] if ACTIVE_MODELS else "run3_refactor")
    ap.add_argument("--years", nargs="+", default=list(YEARS))
    ap.add_argument("--selection", choices=["datacard", "none"], default="datacard",
                    help="datacard: makeDatacard.cuts (incl. Xbb >= LP); none: all pickled events (btag_mask)")
    ap.add_argument("--score", default="disc",
                    help="score column <score>_<model>: disc, sig_score, ttbb_score or ttlf_score "
                         "(ttlf_score: signal at low values, so the ROC AUCs are 1 - AUC)")
    ap.add_argument("--cut", type=float, default=None, help="vertical line on the score plot (e.g. the ttlf cut)")
    ap.add_argument("--yields", action="store_true",
                    help="score plot in weighted event yields (datacard weight) on a log scale instead of unit area")
    ap.add_argument("--bins", type=int, default=20)
    ap.add_argument("--com", type=float, default=13.6, help="centre-of-mass energy label [TeV]")
    ap.add_argument("--outdir", default="plots/spanet")
    ap.add_argument("--no-combined", action="store_true", help="skip the plots of all years together")
    args = ap.parse_args()

    plt.style.use(hep.style.CMS)

    os.makedirs(args.outdir, exist_ok=True)
    data = load(args.years, args.model, args.selection, args.score)
    if not data:
        raise SystemExit("No pickles found")
    if not args.no_combined and len(data) > 1:
        data[COMBINED] = pd.concat(data.values(), ignore_index=True)

    print(f"\nSPANet {args.model} ({args.score}), selection: {args.selection}")
    table = {}
    for year, df in data.items():
        print(f"{year}: " + ", ".join(f"{p} {n}" for p, n in df.process.value_counts().items()))
        table[year] = plot_year(df, year, args.model, args.outdir, args.bins, args.score, args.cut, args.yields,
                                args.com)
    names = {"all": "all bkg", "tt_B": "tt+B", "TTBar": "tt+LF/C"}
    print("\nAUC, signal = ttH + ttZ")
    print(f"{'':>8}" + "".join(f"{names[b]:>10}" for b in ROC_BACKGROUNDS))
    for year, aucs in table.items():
        print(f"{year:>8}" + "".join(f"{aucs.get(b, float('nan')):>10.4f}" for b in ROC_BACKGROUNDS))


if __name__ == "__main__":
    main()

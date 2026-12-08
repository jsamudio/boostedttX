#!/usr/bin/env python3
"""
Pre-fit datacard templates (MC only, blinded): the flattened 2D (SPANet bin x Z/H mass bin)
templates of every channel side by side, stacked processes, signal on top, and the pre-fit
uncertainty band. One figure per datacard (year). Works for any datacard written by
makeDatacard.py (Run 2, and Run 3 once it has datacards in the same format).

    cd configs/Run2
    python3 ../common/plot_templates.py datacards/datacard_nominal_disc_<model>_{2016,2017,2018}.txt \\
        --edges nn_edges_disc_<model>.json -o plots/templates

The luminosity label is taken per card from analysis_years.py of the directory the script is run
from (the year in the card name); --lumi overrides it. --com picks the run: the ttX legend and the
label rounding (Run 2, 13 TeV: 0.1 fb-1; Run 3, 13.6 TeV: whole fb-1, 2024 = 110) follow RUN_STYLE.

--merge draws all the cards in ONE figure, side by side in the given order (e.g. the signal-enriched
and the tt+LF/C-enriched region cards of the two-step categorization), each under its --region-labels
entry; --edges then takes one file per card, "-" for a card with one SPANet bin per channel (the CR):

    python3 ../common/plot_templates.py SR_Run2.txt CR_Run2.txt --merge --edges nn_edges_SR.json - \
        --region-labels "Signal-enriched" "tt+LF/C-enriched" --lumi 138 --stat-only --out templates_Run2.pdf

The uncertainty band per bin is the quadratic sum of
  * the MC statistical uncertainty (sum of the template variances),
  * every lnN and shape nuisance of the card, each fully correlated across processes:
    shift = sum over processes of (up - nominal) and (down - nominal), symmetrized,
excluding rateParams (e.g. the free tt+bb normalization). --stat-only shows only the first.
This approximates the combine pre-fit uncertainty, without correlations between bins.
"""
import argparse
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import uproot

# card process -> plot group (regular expressions, first match), stacked bottom to top
GROUPS = [
    ("ttH",       r"^ttH\d*$",         r"$t\bar{t}H$",                         "#e600e6"),
    ("ttZ",       r"^ttZ\d*$",         r"$t\bar{t}Z$",                         "#1f3a93"),
    ("ttX",       r"^ttX$",            None,                                   "#b2182b"),   # label: RUN_STYLE
    ("VJets",     r"^VJets$",          "V+jets",                               "#66ccee"),
    ("SingleTop", r"^SingleTop$",      "single top",                           "#8c564b"),
    ("tt_B",      r"^tt_B$",           r"$t\bar{t}+b\bar{b}$",                 "#4daf4a"),
    ("TTBar",     r"^TTBar$",          r"$t\bar{t}$+LF, $t\bar{t}+c\bar{c}$", "#ff9933"),
    #("QCD",       r"^QCD$",            "QCD",                                  "#999999"),
]
# per centre-of-mass energy (Run 2: 13, Run 3: 13.6 TeV): the ttX legend (samples in the cards' ttX)
# and the digits of the luminosity label (Run 3 in whole fb-1, e.g. 2024 = 110)
RUN_STYLE = {13:   (r"$t\bar{t}t\bar{t}$, $t\bar{t}\gamma$, $t\bar{t}W$", 1),
             13.6: (r"$t\bar{t}W$, $t\bar{t}t\bar{t}$, tHW, tHq, tZq", 0)}
# Run 2 channels (makeDatacard.pt_bins = [0, 200, 300, 450])
CHANNEL_LABELS = {"Zhpt1": r"$200 < p_{T}^{Z/H\ cand.} < 300$",
                  "Zhpt2": r"$300 < p_{T}^{Z/H\ cand.} < 450$",
                  "Zhpt3": r"$p_{T}^{Z/H\ cand.} > 450$"}
# narrow channels (fewer than NARROW_BINS bins, e.g. the one-SPANet-bin CR of a merged figure)
CHANNEL_SHORT = {"Zhpt1": "200–\n300", "Zhpt2": "300–\n450", "Zhpt3": ">450"}
NARROW_BINS = 10


# ---------------------------------------------------------------- datacard
def parse_card(path):
    """(columns, nuisances, shapes file): columns = [(channel, process)], nuisances =
    [(name, type, [value per column])] for lnN and shape nuisances."""
    lines = [l.split("#")[0].strip() for l in open(path)]
    lines = [l for l in lines if l and not set(l) <= {"-"}]
    shapes_file, bins = None, None
    columns, nuisances = None, []
    for i, line in enumerate(lines):
        tok = line.split()
        if tok[0] == "shapes" and tok[1] == "*" and shapes_file is None:
            shapes_file = os.path.join(os.path.dirname(path), tok[3])
        elif tok[0] == "bin" and i + 1 < len(lines) and lines[i + 1].split()[0] == "process":
            bins = tok[1:]
            columns = list(zip(bins, lines[i + 1].split()[1:]))
        elif columns and len(tok) >= 2 + len(columns) and tok[1] in ("lnN", "shape"):
            nuisances.append((tok[0], tok[1], tok[2:2 + len(columns)]))
    if columns is None:
        raise SystemExit(f"No bin/process lines found in {path}")
    return columns, nuisances, shapes_file


def lnn(value):
    """(kappa_down, kappa_up) of an lnN entry ('1.05' or '0.95/1.06'); None for '-'."""
    if value == "-":
        return None
    if "/" in value:
        down, up = (float(v) for v in value.split("/"))
        return down, up
    k = float(value)
    return 1 / k, k


# ---------------------------------------------------------------- templates
def load(card):
    """{channel: {"groups": {group: sumw}, "stat2": array, "shifts": [array per nuisance]}}."""
    columns, nuisances, shapes_file = parse_card(card)
    f = uproot.open(shapes_file)
    channels = list(dict.fromkeys(ch for ch, _ in columns))
    out = {}
    for ch in channels:
        nominal, groups = {}, {}
        stat2 = None
        for (c, proc) in columns:
            if c != ch:
                continue
            h = f[f"{ch}_{proc}"]
            nominal[proc] = h.values()
            var = h.variances()
            stat2 = var if stat2 is None else stat2 + var
            group = next((g for g, pattern, _, _ in GROUPS if re.match(pattern, proc)), "other")
            groups[group] = groups.get(group, 0) + nominal[proc]
        shifts = []
        for name, kind, values in nuisances:
            up = np.zeros_like(stat2)
            down = np.zeros_like(stat2)
            for (c, proc), value in zip(columns, values):
                if c != ch or value == "-":
                    continue
                if kind == "lnN":
                    kd, ku = lnn(value)
                    up += nominal[proc] * (ku - 1)
                    down += nominal[proc] * (kd - 1)
                else:
                    key = f"{ch}_{proc}_{name}"
                    if f"{key}Up" in f and f"{key}Down" in f:
                        up += f[f"{key}Up"].values() - nominal[proc]
                        down += f[f"{key}Down"].values() - nominal[proc]
            shifts.append(0.5 * (np.abs(up) + np.abs(down)))
        out[ch] = {"groups": groups, "stat2": stat2, "shifts": shifts}
    return out


def nn_bins(edges_file, year, channel, n_bins):
    """Number of SPANet bins of a channel (from the edges JSON; "-": one bin; 6 if not given)."""
    if edges_file == "-":
        return 1
    if edges_file:
        edges = json.load(open(edges_file))
        e = edges.get(year) or next(iter(edges.values()))
        return len(e[channel]) - 1
    return 6 if n_bins % 6 == 0 else n_bins


# ---------------------------------------------------------------- plot
def plot(segments, out, lumi, stat_only, com):
    """segments: [(region label or None, templates of a card (load), edges file, year)], drawn side by
    side in this order (one segment = one card)."""
    plt.style.use(hep.style.CMS)
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(21, 9), gridspec_kw={"height_ratios": [4, 1]}, sharex=True)
    all_channels = [t[ch] for _, t, _, _ in segments for ch in t]
    present = [g for g, *_ in GROUPS if any(g in c["groups"] for c in all_channels)]
    others = any("other" in c["groups"] for c in all_channels)

    stacks = {g: [] for g in present + (["other"] if others else [])}
    total, unc = [], []
    boundaries, nn_lines, labels, regions = [0], [], [], []
    for region, templates, edges_file, year in segments:
        region_start = boundaries[-1]
        for ch in templates:
            t = templates[ch]
            n = len(t["stat2"])
            for g in stacks:
                stacks[g].append(t["groups"].get(g, np.zeros(n)))
            tot = sum(t["groups"].values())
            var = t["stat2"] + (0 if stat_only else sum(s ** 2 for s in t["shifts"]))
            total.append(tot)
            unc.append(np.sqrt(var))
            n_nn = nn_bins(edges_file, year, ch, n)
            n_mass = n // n_nn
            start = boundaries[-1]
            nn_lines += [start + k * n_mass for k in range(1, n_nn)]
            labels.append((start, start + n, ch, n_nn, n_mass))
            boundaries.append(start + n)
        regions.append((region_start, boundaries[-1], region))
    total, unc = np.concatenate(total), np.concatenate(unc)
    x = np.arange(len(total) + 1)

    ttx_label, lumi_digits = RUN_STYLE.get(com, ("ttX", 1))
    group_style = {g: (label or ttx_label, color) for g, _, label, color in GROUPS}
    group_style["other"] = ("other", "#cccccc")
    order = list(stacks)
    hep.histplot([np.concatenate(stacks[g]) for g in order], x, stack=True, histtype="fill",
                 label=[group_style[g][0] for g in order], color=[group_style[g][1] for g in order], ax=ax)
    band = "stat." if stat_only else "stat.+syst."
    ax.stairs(total + unc, x, baseline=np.clip(total - unc, 1e-6, None), fill=True, hatch="xxxx",
              facecolor="none", edgecolor="#d62728", linewidth=0, label=band)

    rel = np.divide(unc, total, out=np.zeros_like(unc), where=total > 0)
    rax.stairs(1 + rel, x, baseline=1 - rel, fill=True, hatch="xxxx", facecolor="none",
               edgecolor="#d62728", linewidth=0)
    rax.axhline(1, color="black", lw=1)
    rax.set_ylim(0.5, 1.5)
    rax.set_ylabel("Unc. / MC", fontsize="small")
    rax.set_xlabel("Analysis bins")

    ax.set_yscale("log")
    ymax = np.max(total + unc) if np.any(total > 0) else 1
    ylow, ytop = max(1e-2, 1e-3 * ymax), 1e4 * ymax
    ax.set_ylim(ylow, ytop)
    ax.set_ylabel("Events / bin")
    line_top = 3 * ymax                       # separators end here; the header above stays clean
    ax.vlines(boundaries[1:-1], ylow, ytop, color="black", lw=1.5)
    ax.vlines([stop for _, stop, _ in regions[:-1]], ylow, ytop, color="black", lw=3)
    ax.vlines(nn_lines, ylow, line_top, color="black", lw=0.8, ls="--")
    for b in boundaries[1:-1]:
        rax.axvline(b, color="black", lw=1.5)
    for _, stop, _ in regions[:-1]:
        rax.axvline(stop, color="black", lw=3)
    for start, stop, region in regions:
        if region:                            # smaller header over a narrow region (labels may contain \n)
            size = "small" if (stop - start) > 0.3 * len(total) else "x-small"
            ax.text(0.5 * (start + stop), 3e3 * ymax, region, ha="center", va="center", fontsize=size,
                    weight="bold", linespacing=1.1, bbox=dict(facecolor="white", edgecolor="none", pad=1))
    for b in nn_lines:
        rax.axvline(b, color="black", lw=0.8, ls="--")
    for start, stop, ch, n_nn, n_mass in labels:
        if stop - start < NARROW_BINS:        # compact pT range (GeV) where the full label does not fit
            ax.text(0.5 * (start + stop), 4e2 * ymax, CHANNEL_SHORT.get(ch, ch), ha="center", va="top",
                    fontsize="xx-small", linespacing=1.0)   # hangs below the region header
        else:
            ax.text(0.5 * (start + stop), 6e2 * ymax, CHANNEL_LABELS.get(ch, ch), ha="center", fontsize="x-small")
        for k in range(n_nn if n_nn > 1 else 0):   # SPANet bin numbers, in every channel, above the lines
            ax.text(start + (k + 0.5) * n_mass, 6 * ymax, str(k + 1), ha="center", fontsize="xx-small")
    ax.text(0.3, 4e1 * ymax, "SPANet bin", fontsize="xx-small")
    ax.set_xlim(0, len(total))
    ax.legend(ncol=1, fontsize="x-small", loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    com = int(com) if float(com).is_integer() else com          # "13 TeV", not "13.0 TeV"
    if lumi is not None:
        lumi = round(float(lumi), lumi_digits)
        lumi = int(lumi) if lumi.is_integer() else lumi          # "138 fb-1", not "138.0"
    hep.cms.label("Preliminary", data=False, lumi=lumi, com=com, ax=ax)

    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(os.path.splitext(out)[0] + ".png", bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"Saved {out}")


def default_lumi(year):
    """Luminosity of a year from the analysis_years.py of the directory the script is run from
    (sum of its eras, e.g. 2016 = PreVFP + PostVFP); None if not available."""
    sys.path.insert(0, os.getcwd())
    try:
        from analysis_years import LUMI_FB, ERA_TO_YEAR
    except ImportError:
        return None
    total = sum(l for era, l in LUMI_FB.items() if ERA_TO_YEAR.get(era) == year)
    return round(total, 1) if total else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cards", nargs="+", help="datacard .txt file(s), one figure each")
    ap.add_argument("--edges", nargs="+", default=None,
                    help="nn_edges_disc_<model>.json (number of SPANet bins): one for all cards, or one per card; "
                         "'-' = one SPANet bin per channel")
    ap.add_argument("--year", default=None, help="year key in the edges file (default: from the card name)")
    ap.add_argument("--lumi", type=float, default=None,
                    help="luminosity label [fb^-1] (default: the card's year from analysis_years.py)")
    ap.add_argument("--com", type=float, default=13, help="centre-of-mass energy label [TeV]")
    ap.add_argument("--stat-only", action="store_true", help="band = MC statistical uncertainty only")
    ap.add_argument("-o", "--outdir", default="plots/templates")
    ap.add_argument("--merge", action="store_true", help="all cards in one figure, side by side")
    ap.add_argument("--region-labels", nargs="+", default=None, help="with --merge: one header per card")
    ap.add_argument("--out", default=None, help="with --merge: output .pdf (default: <outdir>/<first card>_merged.pdf)")
    args = ap.parse_args()
    edges = args.edges or [None]
    if len(edges) not in (1, len(args.cards)):
        ap.error("--edges: give one file for all cards or one per card")
    edges = edges * len(args.cards) if len(edges) == 1 else edges
    years = [args.year or (re.findall(r"(20\d\d)", os.path.basename(c)) or [None])[-1] for c in args.cards]
    if args.merge:
        labels = args.region_labels or [None] * len(args.cards)
        if len(labels) != len(args.cards):
            ap.error("--region-labels: one per card")
        out = args.out or os.path.join(args.outdir, os.path.splitext(os.path.basename(args.cards[0]))[0] + "_merged.pdf")
        lumi = args.lumi if args.lumi is not None else default_lumi(years[0])
        plot([(l, load(c), e, y) for l, c, e, y in zip(labels, args.cards, edges, years)],
             out, lumi, args.stat_only, args.com)
        return
    if args.region_labels or args.out:
        ap.error("--region-labels and --out need --merge")
    for card, edges_file, year in zip(args.cards, edges, years):
        out = os.path.join(args.outdir, os.path.splitext(os.path.basename(card))[0] + ".pdf")
        lumi = args.lumi if args.lumi is not None else default_lumi(year)
        plot([(None, load(card), edges_file, year)], out, lumi, args.stat_only, args.com)


if __name__ == "__main__":
    main()

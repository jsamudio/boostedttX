#!/usr/bin/env python3
"""
Numbers of the AN tables, as LaTeX rows to paste, written by make_an_plots.py to <out>/TABLES.md (and printed).

    tab:trigsf_unc         alpha, ranges of the SF uncertainties   <out>/numbers/<run>/AN_numbers_<Lep>_<era>.json
    tab:etasym:ele / :mu   eta-symmetry test of the data efficiency  (written by TrigEff.ipynb, trigger figures)
    tab:nbins              bins per channel and region              nn_edges JSON of the AN model + makeDatacard bins
    tab:xbb_wps            Xbb working points                       analysis_years.XBB_WP_DICT
    tab:systematics:inclxs ttX scale / PDF+alpha_s uncertainty      process_norms/process_norms_<year>.json

Only stdlib: runs outside the analysis environment too (python3 configs/common/make_an_plots.py --tables).
A table whose inputs are missing is listed with what is missing.
"""
import ast
import glob
import importlib.util
import json
import math
import os

from an_figures import AN_SETTINGS, CONFIGS

TAGGERS = {"Run2": "ParticleNet-MD XbbVsQCD", "Run3": "GloParT XbbVsQCD"}
WP_DIGITS = {"Run2": 4, "Run3": 3}
LEPTON_TEX = {"ele": "$e$", "mu": "$\\mu$"}


def run_config(run):
    """analysis_years.py of a run (stdlib only), loaded under its own name."""
    path = os.path.join(CONFIGS, run, "analysis_years.py")
    spec = importlib.util.spec_from_file_location(f"analysis_years_{run}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def module_lists(path, names):
    """Module-level list literals of a Python file (e.g. makeDatacard.pt_bins), without importing it."""
    found = {}
    for node in ast.parse(open(path).read()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id in names:
                found[node.targets[0].id] = ast.literal_eval(node.value)
    return found


def era_order(era):
    """2016 PreVFP before PostVFP, then the years."""
    return (era[:4], 0 if "PreVFP" in era else 1, era)


# ---------------------------------------------------------------- trigger
def trigger_numbers(out, run):
    rows = []
    for path in glob.glob(os.path.join(out, "numbers", run, "AN_numbers_*.json")):
        d = json.load(open(path))
        d["era"] = os.path.basename(path)[len("AN_numbers_"):-len(".json")].split("_", 1)[1]
        rows.append(d)
    return sorted(rows, key=lambda d: (d["lepton"] != "ele", era_order(d["era"])))


def rng(pair, digits=1):
    lo, hi = pair
    return f"{lo:.{digits}f}--{hi:.{digits}f}"


def trigger_tables(out, run):
    nums = trigger_numbers(out, run)
    if not nums:
        return [f"### {run}: tab:trigsf_unc, tab:etasym:ele, tab:etasym:mu",
                f"Missing: `numbers/{run}/AN_numbers_<Lep>_<era>.json` (make_an_plots.py --stage notebook "
                f"--only trigger_ele trigger_mu)", ""]
    lines = [f"### {run}: tab:trigsf_unc (alpha and uncertainty ranges in %, over all (pT, |eta|) bins)", "",
             "```latex"]
    for lep in ("ele", "mu"):
        sub = [d for d in nums if d["lepton"] == lep]
        if not sub:
            continue
        lines.append(f"\\multirow{{{len(sub)}}}{{*}}{{{LEPTON_TEX[lep]}}}")
        for d in sub:
            u = d["unc_range_percent"]
            lines.append(f"& {d['era'].replace('_', ' ')} & ${d['alpha']:.4f} \\pm {d['alpha_err']:.4f}$ & "
                         f"{rng(u['stat_up'])} & {rng(u['stat_down'])} & {d['ref_corr_percent']:.1f} & "
                         f"{rng(u['nonprompt'])} & {rng(u['eta_asym'])} \\\\")
        lines.append("\\hline")
    lines += ["```", ""]
    for lep in ("ele", "mu"):
        sub = [d for d in nums if d["lepton"] == lep]
        if not sub:
            continue
        frac = [100 * d["semileptonic_fraction"] for d in sub]
        per_era = ", ".join("%s: %.2f%%" % (d["era"], f) for d, f in zip(sub, frac))
        lines.append(f"Non-prompt text ({lep}): semileptonic ttbar = {min(frac):.1f}--{max(frac):.1f}% of the weighted "
                     f"simulated denominator ({per_era}).")
    lines.append("")

    for lep in ("ele", "mu"):
        sub = [d for d in nums if d["lepton"] == lep]
        if not sub:
            continue
        eta = sub[0]["eta_bins"]
        regions = [f"{lo:g}<|eta|<{hi:g}" if lo > 0 else f"|eta|<{hi:g}" for lo, hi in zip(eta[:-1], eta[1:])]
        n_pt = len(sub[0]["pt_bins"]) - 1
        lines += [f"### {run}: tab:etasym:{lep} (mean pull over the {n_pt} pT bins per region: {', '.join(regions)}; "
                  f"limit |d| < {sub[0]['mean_pull_limit']:.2f})", "", "```latex"]
        flagged = []
        for d in sub:
            cells = []
            for region, m, n in zip(regions, d["mean_pull"], d["mean_pull_n"]):
                sig = abs(m) * math.sqrt(n)
                cells.append(f"${m:+.2f}$ (${sig:.1f}\\sigma$)")
                if abs(m) > d["mean_pull_limit"]:
                    flagged.append(f"{d['era']}, {region} ({sig:.1f} sigma)")
            lines.append(f"{d['era'].replace('_', ' ')} & {d['chi2']:.1f}/{d['ndf']} & {d['p_value']:.2f} & "
                         f"{d['max_abs_pull']:.2f} & " + " & ".join(cells) + " \\\\")
        lines += ["```", "",
                  f"Text ({lep}): global test p >= {min(d['p_value'] for d in sub):.2f}; largest |d| = "
                  f"{max(d['max_abs_pull'] for d in sub):.2f}; {len(flagged)} of {len(sub) * len(regions)} per-region "
                  f"tests above the limit" + (f": {'; '.join(flagged)}." if flagged else "."), ""]
    return lines


# ---------------------------------------------------------------- binning, working points, ttX
def nbins_table(run, model):
    s = AN_SETTINGS[run]
    run_dir = os.path.join(CONFIGS, run)
    bins = module_lists(os.path.join(run_dir, "makeDatacard.py"), {"pt_bins", "mass_bins"})
    tag = f"_ttlf{s['ttlf_cut']:g}".replace(".", "p") if s.get("ttlf_cut") is not None else ""
    edges_file = f"nn_edges_disc_{model}{tag}.json"
    head = f"### {run}: tab:nbins (model {model}, `{edges_file}`)"
    if not os.path.exists(os.path.join(run_dir, edges_file)):
        return [head, f"Missing: `configs/{run}/{edges_file}` (makeDatacard.py)", ""]
    edges = json.load(open(os.path.join(run_dir, edges_file)))
    edges = edges.get(s["years"][0]) or next(iter(edges.values()))
    pt = bins["pt_bins"][1:] + [None]                         # channels Zhpt1.. (pT > pt_bins[1])
    n_mass = len(bins["mass_bins"]) - 1
    two_region = s.get("ttlf_cut") is not None
    lines, tot_sr, tot_cr = [head, "", "```latex"], 0, 0
    for i in range(1, len(pt)):
        lo, hi = pt[i - 1], pt[i]
        label = f"$[{lo},{hi})$" if hi is not None else f"$\\geq {lo}$"
        m = n_mass - 1 if i == 1 else n_mass                 # Zhpt1: last two mass bins merged (makeDatacard)
        nn = len(edges[f"Zhpt{i}"]) - 1
        sr, cr = m * nn, (m if two_region else 0)
        tot_sr, tot_cr = tot_sr + sr, tot_cr + cr
        lines.append(f"{label} & {m} & {nn} & {sr} & {cr} & {sr + cr} \\\\" if two_region
                     else f"{label} & {m} & {nn} & {sr} \\\\")
    lines.append(f"Total & & & {tot_sr} & {tot_cr} & {tot_sr + tot_cr} \\\\" if two_region
                 else f"Total & & & {tot_sr} \\\\")
    return lines + ["```", ""]


def xbb_table():
    lines = ["### tab:xbb_wps (analysis_years.XBB_WP_DICT)", "", "```latex"]
    for run in ("Run2", "Run3"):
        ay = run_config(run)
        for era, wps in sorted(ay.XBB_WP_DICT.items(), key=lambda kv: era_order(kv[0])):
            lines.append(f"{era.replace('_', '')} & {TAGGERS[run]} & " + " & ".join(f"{wps[k]:.{WP_DIGITS[run]}f}" for k in ("LP", "MP", "HP"))
                         + " \\\\")
        lines.append("\\hline")
    return lines + ["```", ""]


def ttx_table(run):
    s = AN_SETTINGS[run]
    lines = [f"### {run}: tab:systematics:inclxs, ttX (process_norms ttX_xsec_unc: scale envelope, PDF+alpha_s)", ""]
    for year in s["years"]:
        path = os.path.join(CONFIGS, run, "process_norms", f"process_norms_{year}.json")
        unc = json.load(open(path)).get(year, {}).get("ttX_xsec_unc") if os.path.exists(path) else None
        if not unc:
            lines.append(f"- {year}: missing (`configs/{run}/process_norms/process_norms_{year}.json` with ttX_xsec_unc; "
                         f"make_process_norms.py)")
            continue
        pdf = f", PDF+alpha_s $\\pm{100 * (unc['pdf_alphas'] - 1):.1f}\\%$" if "pdf_alphas" in unc else ""
        lines.append(f"- {year}: scales $+{100 * (unc['scale_up'] - 1):.1f}\\%$/$-{100 * (1 - unc['scale_down']):.1f}\\%$"
                     + pdf)
    return lines + [""]


def build(out, models):
    lines = ["# AN table numbers", "",
             "Made by configs/common/make_an_plots.py (an_tables.py) from the outputs under this directory and the "
             "configs; LaTeX rows to paste into the AN tables.", ""]
    for run in ("Run2", "Run3"):
        model = models.get(run, AN_SETTINGS[run]["model"])
        lines += [f"## {run}", ""]
        lines += trigger_tables(out, run)
        lines += nbins_table(run, model)
        lines += ttx_table(run)
    lines += ["## Both runs", ""] + xbb_table()
    return "\n".join(lines)


def write(out, models):
    text = build(out, models)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "TABLES.md"), "w") as f:
        f.write(text)
    return text

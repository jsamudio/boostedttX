"""
Single source of truth for the samples of the Run 3 analysis (2024 so far).

Pure Python (no coffea / pocket-coffea imports): used by the pocket-coffea configs and by the
post-processing scripts.

  * DATASET_JSONS  - dataset definition files (datasets/<name>.json)
  * GROUPS         - which samples are processed together by one inference_conf_<group>.py
  * PROCESS_LABELS - the 'process' label of each non-ttbar sample (ttbar samples are labelled
                     per event from genTtbarId, see genmatcher.match_gen_tt)
  * TTBAR_SPLIT /
    GENMATCH_SPLIT - subsample definitions (turned into Cut objects in inference_common.py)
  * PICKLE_SIGNAL /
    PICKLE_BACKGROUND - which (sub)samples outputToPkl.py exports to the analysis pickles
"""

import re

import spanet_training

# ---------------------------------------------------------------- dataset definition files
DATASET_JSONS = [
    "ttHTobb", "ttHToNonbb",
    "TTZToQQ", "TTLL", "TTNuNu",
    "TTbb_Hadronic", "TTbb_2L2Nu", "TTbb_SemiLeptonic",
    "TTToHadronic", "TTTo2L2Nu", "TTToSemiLeptonic",
    "WJets", "DYJets", "SingleTop", "TTX", "VV", "QCD",
    "DATA_EGamma", "DATA_Muon",
    "ttHSMEFT", "ttbbSMEFT",
]
# Dataset files built later (after a Rucio transfer) -> the sample they belong to. A missing file is
# skipped, unless its sample is processed (then inference_common.dataset_jsons raises).
#   TTWToLNu: ttW (W -> l nu) for the TTX sample, datasets/ttw_lnu_definitions.json
#   ttZSMEFT: central ttZ SMEFT NanoAOD (private Nano of the central MiniAOD), datasets/ttZSMEFT.json from
#             common/build_dataset_local.py
PENDING_DATASET_JSONS = {"TTWToLNu": "TTX", "ttZSMEFT": "ttZSMEFT"}

# ---------------------------------------------------------------- sample groups
# ttZ: there is no dedicated Z->bb sample in Run 3, so Z->bb comes from TTZToQQ (kept as signal);
# Z->ll / Z->nunu from TTLL (two m(ll) bins) and TTNuNu
SIGNAL_SAMPLES = ["ttHTobb", "ttHToNonbb", "TTZToQQ", "TTLL", "TTNuNu"]
TTBAR_SAMPLES = ["TTbb_Hadronic", "TTbb_SemiLeptonic", "TTbb_2L2Nu",
                 "TTToHadronic", "TTTo2L2Nu", "TTToSemiLeptonic"]

# ttbar / ttbb modelling variations (dedicated samples, same cross section as the nominal sample).
# datasets/<name>.json are built with pocket-coffea build-datasets from
# datasets/ttbar_variations_definitions.json; they are loaded only when processed (inference_common.py).
# No hdamp samples exist for the ttbb in 2024 (DCTR reweighting instead, dctr.py).
TTBAR_VARIATIONS = ["hdampUP", "hdampDOWN", "TuneCP5up", "TuneCP5down"]
# No ttbb variations: the 2024 TTBB tune samples (TTBBto*_TuneCP5Up/Down) are of the first production (wrong
# theory weights, other scale nominal) and have no remade version; the UE uncertainty is applied to the 5FS
# ttbar only (AN), as in Run 2.
TTBB_VARIATIONS = []
TTBAR_VARIATION_SAMPLES = ([f"{s}_{v}" for s in ["TTToHadronic", "TTToSemiLeptonic", "TTTo2L2Nu"] for v in TTBAR_VARIATIONS]
                           + [f"{s}_{v}" for s in ["TTbb_Hadronic", "TTbb_SemiLeptonic", "TTbb_2L2Nu"] for v in TTBB_VARIATIONS])
MINOR_SAMPLES = ["WJets", "DYJets", "SingleTop", "TTX", "VV"]
QCD_SAMPLES = ["QCD"]
EFT_SAMPLES = ["ttHSMEFT", "ttZSMEFT", "ttbbSMEFT"]
# EFT signal samples: signal gen matching (genZHpt), signal columns and b-tag efficiency map
EFT_SIGNAL_SAMPLES = ["ttHSMEFT", "ttZSMEFT"]
DATA_SAMPLES = ["DATA_EGamma", "DATA_Muon"]
# Trigger efficiency (orthogonal method in ttbar e-mu): dileptonic + semileptonic ttbar and both
# data streams (the notebook uses one primary dataset per measurement)
TRIGEFF_MC_SAMPLES = ["TTTo2L2Nu", "TTToSemiLeptonic", "TTbb_2L2Nu", "TTbb_SemiLeptonic"]

# Xbb working points (derive_xbb_wps.py): mistag rate on light-flavour fatjets of tt+LF events,
# efficiency on H/Z -> bb fatjets of ttH(bb) / ttZ(bb)
XBBWP_MISTAG_SAMPLES = ["TTToSemiLeptonic", "TTTo2L2Nu"]
XBBWP_SIGNAL_SAMPLES = ["ttHTobb", "TTZToQQ"]
XBBWP_SAMPLES = XBBWP_MISTAG_SAMPLES + XBBWP_SIGNAL_SAMPLES

# b-tag efficiency maps (derive_btag_eff.py), one per group of processes: the jets of each sample
# are corrected with the map of its group. The subsamples are those the analysis takes from the
# sample (tt+B from the 4FS TTbb, tt+LF / tt+C from the 5FS TTTo), so no event enters twice.
BTAG_EFF_GROUPS = {
    "ttLF_C": {"samples": ["TTToHadronic", "TTToSemiLeptonic", "TTTo2L2Nu"], "subsamples": ["tt+LF", "tt+C"]},
    "ttB":    {"samples": ["TTbb_Hadronic", "TTbb_SemiLeptonic", "TTbb_2L2Nu", "ttbbSMEFT"], "subsamples": ["tt+B"]},
    "signal": {"samples": SIGNAL_SAMPLES + EFT_SIGNAL_SAMPLES},
    "minor":  {"samples": MINOR_SAMPLES + QCD_SAMPLES},
}
# Processed for the maps: the nominal MC of the analysis (QCD uses the 'minor' map)
BTAG_EFF_SAMPLES = SIGNAL_SAMPLES + TTBAR_SAMPLES + MINOR_SAMPLES


def btag_eff_group(sample, subsample=None):
    """Efficiency-map group of a sample (variation samples: that of their nominal sample). With a
    subsample: None if the analysis does not use that subsample of the sample."""
    nominal = re.sub(r"_(hdampUP|hdampDOWN|TuneCP5up|TuneCP5down)$", "", sample)
    for group, opts in BTAG_EFF_GROUPS.items():
        if nominal in opts["samples"]:
            if subsample is not None and subsample not in opts.get("subsamples", [subsample]):
                return None
            return group
    raise ValueError(f"Sample '{sample}' is in no b-tag efficiency group (samples.BTAG_EFF_GROUPS)")


# One entry per inference_conf_<group>.py. Options:
#   samples   - samples to process
#   is_data   - no MC weights / gen information in the output columns
#   selection - "analysis" (default), "trigeff" (e-mu ttbar, no trigger requirement) or "spanet"
#               (SPANet training inputs, samples and options in spanet_training.py) or "xbbwp"
#               (all fatjets of the preselection, for the Xbb working points) or "btageff"
#               (AK4 jets of the preselection, b-tag efficiency histograms)
#   reference_muon - trigeff only: True = muons selected as in the MUO trigger-SF denominator
#                    (inference_common.TRIGEFF_POG_MUON) and the MUO muon trigger SF applied,
#                    instead of the analysis muon
#   dump_dir  - pocket-coffea 'dump_columns_as_arrays_per_chunk' directory (None = keep in .coffea)
GROUPS = {
    "signal":  {"samples": SIGNAL_SAMPLES},
    "bkg":     {"samples": TTBAR_SAMPLES},
    "minor":   {"samples": MINOR_SAMPLES},
    "variations": {"samples": TTBAR_VARIATION_SAMPLES},
    "qcd":     {"samples": QCD_SAMPLES},
    # per-chunk parquet dumps (EFT coefficients per event), read by eft_scaling_ttlf.py
    "EFT":     {"samples": EFT_SAMPLES,
                "dump_dir": "/cms/data/store/user/jsamudio/eftchunks/{era}/"},
    "data":    {"samples": DATA_SAMPLES, "is_data": True},
    # Pass 1, electron trigger efficiency: muon trigger = reference -> Muon data, reference muon
    "trigeff_ele": {"samples": TRIGEFF_MC_SAMPLES + ["DATA_Muon"], "selection": "trigeff",
                    "reference_muon": True},
    # Pass 2, muon trigger efficiency: electron trigger = reference -> EGamma data, analysis muon
    # (the muon whose trigger SF is measured)
    "trigeff_mu":  {"samples": TRIGEFF_MC_SAMPLES + ["DATA_EGamma"], "selection": "trigeff",
                    "reference_muon": False},
    "spanet":  {"samples": spanet_training.sample_names(), "selection": "spanet"},
    "xbbwp":   {"samples": XBBWP_SAMPLES, "selection": "xbbwp"},
    "btageff": {"samples": BTAG_EFF_SAMPLES, "selection": "btageff"},
}

# ---------------------------------------------------------------- process labels
PROCESS_LABELS = {
    "ttHTobb": "ttH", "ttHToNonbb": "ttH", "ttHSMEFT": "ttH", "ttZSMEFT": "ttZ",
    "TTZToQQ": "ttZ", "TTLL": "ttZ", "TTNuNu": "ttZ",
    "WJets": "VJets", "DYJets": "VJets",
    "SingleTop": "SingleTop", "TTX": "ttX", "VV": "VV", "QCD": "QCD",
    "DATA_EGamma": "data_obs", "DATA_Muon": "data_obs",
}

# ---------------------------------------------------------------- subsamples
# genTtbarId % 100 categories (https://twiki.cern.ch/twiki/bin/view/CMSPublic/GenHFHadronMatcher)
TTBAR_SPLIT = {
    "tt+LF": [0],
    "tt+C":  [41, 42, 43, 44, 45, 46],
    "tt+B":  [51, 52, 53, 54, 55, 56],
}
# Signal split on matchedGen_ZHbb_bb (see genmatcher.match_gen_sig)
GENMATCH_SPLIT = ["genMatch", "non_genMatch"]


def subsample_names(sample):
    """Output keys of a sample in the .coffea file, e.g. 'TTToHadronic__tt+LF'."""
    if sample in TTBAR_SAMPLES or sample in TTBAR_VARIATION_SAMPLES:
        return [f"{sample}__{s}" for s in TTBAR_SPLIT]
    if sample in SIGNAL_SAMPLES:
        return [f"{sample}__{s}" for s in GENMATCH_SPLIT]
    return [sample]


# ---------------------------------------------------------------- sample-specific output columns
def extra_column_group(sample):
    """Which outvars list a sample exports on top of the common columns: 'sig', 'bkg' or None."""
    if sample in SIGNAL_SAMPLES or sample in EFT_SIGNAL_SAMPLES:
        return "sig"
    if sample in TTBAR_SAMPLES or sample in TTBAR_VARIATION_SAMPLES or sample == "ttbbSMEFT":
        return "bkg"
    return None


EFT_COLUMNS = ["EFTfitCoefficients", "EFTfitCoefficientIndex1", "EFTfitCoefficientIndex2", "WCnames"]

# ---------------------------------------------------------------- pickling (outputToPkl.py)
# Both gen-matching categories of every signal sample (TTZToQQ keeps its Z -> bb events: ttZ signal)
PICKLE_SIGNAL = [f"{s}__{m}" for s in SIGNAL_SAMPLES for m in GENMATCH_SPLIT]
# tt+B from the dedicated TTbb samples, tt+LF / tt+C from the inclusive ttbar samples (as in Run 2)
PICKLE_BACKGROUND = (
    [f"{s}__tt+B" for s in ["TTbb_Hadronic", "TTbb_SemiLeptonic", "TTbb_2L2Nu"]]
    + [f"{s}__{c}" for s in ["TTToSemiLeptonic", "TTTo2L2Nu", "TTToHadronic"] for c in ("tt+LF", "tt+C")]
    + MINOR_SAMPLES + QCD_SAMPLES
)

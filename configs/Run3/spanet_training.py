"""
SPANet training inputs of the Run 3 analysis: the ONE place to edit when the training inputs change.

Pure Python (no coffea imports). Read by
  * inference_common.build_config("spanet") / inference_conf_spanet.py  (pocket-coffea columns, cuts,
    subsamples, weights, gen matching options)
  * ../common/make_spanet_configs.py  (YAML configs of the converters in ../spanet_inputs: coffea ->
    parquet -> h5, and the INPUTS section of the SPANet event-info file)

Workflow (see README.md, "SPANet training inputs"):
    python3 run_pipeline.py inference --backend pbs --groups spanet        # 1. ntuples (.coffea)
    python3 ../common/make_spanet_configs.py                               # 2. converter YAMLs
    cd ../spanet_inputs
    python3 coffea_to_parquet_script.py -c ../Run3/spanet/features_parquet.yaml \\
        -i ../Run3/outputs/nominal/spanet/output_all.coffea -o <dir>/run3.parquet --cat spanet
    python3 parquet_to_h5.py -c ../Run3/spanet/features_h5.yaml -i <dir>/run3_*.parquet -o <dir>/run3.h5

Gen matching (MC, spanet_training_workflow.py): hard-process partons from GenPart (ancestry, not the
LHE ordering, so it works for Powheg ttH and MadGraph ttZ+jet alike) with the Run 2 provenance codes
  1 = H/Z -> qq (and the extra g -> bb in the 4F ttbb sample, Run 2 convention)
  2 = b from the hadronic top    3 = b from the leptonic top
  4 = additional radiation       5 = quarks from the hadronic W      -1 = unmatched
AK4 jets get `matched` / `prov` / `dRMatchedJet` from a dR match to these partons; the fatjets get
`matched` / `prov` from a dR match to the hard-process H/Z (-> qq).
"""

# ---------------------------------------------------------------- samples and classes
# Training samples (must be in samples.DATASET_JSONS). Options:
#   subsamples         - None (whole sample), "ttbar" (genTtbarId split: tt+LF / tt+C / tt+B) or
#                        {name: event flag} with boolean event columns set by the workflow
#                        (genmatcher.match_gen_sig: Zbb, Hbb, Zqq, ...)
#   extra_b_as_boson   - label hard-process b quarks not from t/W/Z/H with provenance 1 (4F ttbb)
# Signal as in Run 2: gen-matched events only (matchedGen_ZHbb_bb: H/Z -> bb, lepton matched, both b
# quarks within dR 0.6 of the candidate fat jet). For TTZToQQ (no TTZ->bb sample in Run 3) the flag
# also selects Z -> bb.
SAMPLES = {
    "ttHTobb":           {"subsamples": {"genMatch": "matchedGen_ZHbb_bb"}},
    "TTZToQQ":           {"subsamples": {"genMatch": "matchedGen_ZHbb_bb"}},
    "TTbb_SemiLeptonic": {"subsamples": "ttbar", "extra_b_as_boson": True},
    "TTToSemiLeptonic":  {"subsamples": "ttbar"},
}

# Classification targets: full <sample>__<subsample> name -> (class, index). The index is the SPANet
# output position (0..N-1), which spanet_models.SPANET_CLASSES must follow (same as Run 2). The converter
# writes one parquet per (sub)sample (<output>_<sample>__<subsample>.parquet); a (sub)sample without a
# key is not in the training (parquet_to_h5.py skips its file): here the 5FS tt+B
# (TTToSemiLeptonic__tt+B) and the 4FS tt+C / tt+LF (TTbb_SemiLeptonic__tt+C / __tt+LF). Each key must
# match exactly one (sub)sample.
CLASSES = {
    "ttHTobb__genMatch":       ("tthbb", 0),
    "TTZToQQ__genMatch":       ("ttzbb", 1),
    "TTbb_SemiLeptonic__tt+B": ("ttbb", 2),     # 4FS tt+B only
    "TTToSemiLeptonic__tt+C":  ("ttlf", 3),     # 5FS tt+C / tt+LF only
    "TTToSemiLeptonic__tt+LF": ("ttlf", 3),
}

# ---------------------------------------------------------------- event selection
# The analysis preselection (trigger, 1 lepton, >= 5 AK4, >= 1 AK8, PUPPI MET, low-mass vetoes) and,
# on top, the category below. None disables a requirement.
CATEGORY = "spanet"
SELECTION = {
    "min_b_jets":  2,           # nbJetGood >= (UParT medium), the analysis btag_mask
    "min_ak4_jets": 5,          # n_ak4jets >= (all AK4 jets, as in the analysis)
    "n_b_outZH":   2,           # b jets outside the candidate cone ==
    "zh_mass":     (50, 200),   # GloParT regressed mass window of the candidate [GeV]
    "min_xbb":     None,        # candidate GloParT XbbVsQCD >= ; keep None so the export does not depend
                                #  on a WP: the training cut is TRAIN_MIN_XBB, applied at the h5 conversion
}

# Xbb working points of the training, applied by the h5 converter (parquet_to_h5.py) to the continuous
# score FatJetSorted.bbtag, so the exported parquet does not depend on them (retraining with other WPs
# = new h5 from the same parquet):
#   XBB_WPS       - {"L": cut, "M": cut, "T": cut}: SPANet inputs xbb_wp_<WP> = bbtag >= cut (list them in
#                   SPANET_INPUTS["FatJet"] to use them); None = no flags
#   TRAIN_MIN_XBB - events with candidate bbtag < cut are dropped from the training (the analysis Xbb
#                   preselection); None = no cut
# A model trained with flags records XBB_WPS in its spanet_models.py entry ("xbb_wps"), from which the
# inference builds the same flags (make_spanet_configs.py prints the entry).
# PROVISIONAL (2026-11-24): L = Run 3 cut with the Run 2 LP's tt+LF / signal (scan_xbb_wp.py composition),
# M / T = best multiwp set of the stat-only scan; to be fixed with analysis_years.XBB_WP_DICT. Training
# cut = L, as Run 2 (candidate >= LP). Changing them needs only a new h5, not a new export.
XBB_WPS = {"L": 0.25, "M": 0.877, "T": 0.975}
TRAIN_MIN_XBB = XBB_WPS["L"]
XBB_SCORE = ("FatJetSorted", "bbtag")       # (collection, feature) of the continuous score

# AK4 jets used by SPANet: False = all JetGood, True = only jets with dR > 0.8 from the ZH candidate.
# Must agree with the model's "clean_jets" in spanet_models.py.
CLEAN_JETS = True                   # as the Run 2 model refactor_noOverlap_MultiWP

# Event-level inputs (../common/event_variables.py): sphericity, aplanarity, centrality over the
# lepton, the candidate fat jet and the AK4 jets outside it; jet / b-jet counts.
# COUNT_CLEAN_JETS: count only AK4 jets outside the candidate (False = all AK4 jets).
# Must agree with the model's "event_features" / "count_clean_jets" in spanet_models.py.
BTAG_COUNT_WPS = ["L", "M", "T"]        # UParT working points
COUNT_CLEAN_JETS = False
EVENT_FEATURES = ["sphericity", "aplanarity", "centrality", "n_jets"] + [f"n_bjets_{wp}" for wp in BTAG_COUNT_WPS]

# ---------------------------------------------------------------- gen matching
MATCHING = {
    "jet_dr":     0.3,              # parton - AK4 jet
    "fatjet_dr":  0.6,              # H/Z - AK8 jet
    "parton_copy": "isFirstCopy",   # GenPart copy used for the partons ("isFirstCopy" ~ LHE level,
                                    #  "isLastCopyBeforeFSR" = after ISR, before FSR)
}

# Event weight of the "weight" column (pocket-coffea weights); the converter divides it by the sum
# of genweights, so it is normalized to xsec x lumi per sample
WEIGHTS = ["genWeight", "lumi", "XS", "pileup"]

# ---------------------------------------------------------------- exported collections
# {collection: {"fields": {feature name: field}, "jagged": bool, "max": n}}
#   feature name - name in the parquet / h5 files (and the SPANet input names)
#   field        - field of the collection in the workflow
#   jagged       - keep as a variable-length list (awkward collection in the parquet)
#   max          - export only the first n objects (1 = one value per event, as a flat column)
# "events" holds per-event columns. Fields added by the workflow: JetGood.btag_{L,M,T,XT,XXT},
# JetGood/FatJetSorted.{matched,prov,dRMatchedJet}, LeptonGood.is_electron, events.n_*, the EVENT_FEATURES.
EXPORT = {
    "JetGood": {"jagged": True, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "mass": "mass",
        "btagB": "btagB", "btag_L": "btag_L", "btag_M": "btag_M", "btag_T": "btag_T",
        "hadronFlavour": "hadronFlavour",
        "matched": "matched", "prov": "prov", "dRMatchedJet": "dRMatchedJet"}},
    "FatJetSorted": {"max": 1, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "mass": "mass", "bbtag": "btagBB",
        "matched": "matched", "prov": "prov", "dRMatchedJet": "dRMatchedJet"}},
    "LeptonGood": {"max": 1, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "pdgId": "pdgId", "is_electron": "is_electron"}},
    "PuppiMET": {"fields": {"pt": "pt", "phi": "phi"}},
    "Parton": {"jagged": True, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "mass": "mass", "pdgId": "pdgId", "prov": "provenance"}},
    # partons in the AK4-jet ordering (None -> -999 where the jet is unmatched)
    "PartonMatched": {"jagged": True, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "mass": "mass", "pdgId": "pdgId", "prov": "provenance"}},
    "LeptonParton": {"jagged": True, "fields": {
        "pt": "pt", "eta": "eta", "phi": "phi", "mass": "mass", "pdgId": "pdgId"}},
    "Generator": {"fields": {"x1": "x1", "x2": "x2", "pdgid1": "id1", "pdgid2": "id2"}},
    "events": {"fields": {
        "n_ak4jets": "n_ak4jets", "n_b_inZH": "n_b_inZH", "n_b_outZH": "n_b_outZH", "ZH_M": "ZH_M",
        "nParton": "nParton", "nPartonMatched": "nPartonMatched",
        "nBosonPartonsInFatJet": "nBosonPartonsInFatJet",
        "event": "event",                  # event-number parity: held-out / two-fold splits
        **{f: f for f in EVENT_FEATURES}}},
}

# Matched collections for the parquet converter: entries with pt == -999 become None
MATCHED_COLLECTIONS = {"Parton": "PartonMatched"}

# ---------------------------------------------------------------- SPANet inputs (h5)
# {SPANet input: (exported collection, [features])}. Besides the exported feature names the h5
# converter provides MASK (pt != 0), sin_phi, cos_phi and is_electron (from pdgId).
SPANET_INPUTS = {
    "Jet":    ("JetGood",      ["MASK", "pt", "eta", "sin_phi", "cos_phi", "btagB"]),
    "Lepton": ("LeptonGood",   ["pt", "eta", "sin_phi", "cos_phi"]),
    "Met":    ("PuppiMET",     ["pt", "sin_phi", "cos_phi"]),
    "FatJet": ("FatJetSorted", ["pt", "eta", "sin_phi", "cos_phi", "xbb_wp_L", "xbb_wp_M", "xbb_wp_T"]),
    "Event":  ("events",       list(EVENT_FEATURES)),
}
PARTICLES = ["t1", "t2", "h"]       # assignment targets (h5.py: t1 = hadronic top, t2 = leptonic b, h = prov 1)

# SPANet event topology of the event-info file (make_spanet_configs.py -> spanet/event_info.yaml):
# assignment targets among the Jet inputs and their permutations, and the classification target. The
# H/Z b jets are not targets (inside the candidate, removed by CLEAN_JETS; the h targets the h5 writes
# are unused), as in the Run 2 event file spanet_inputs/event_files/trainingfile.yaml.
EVENT_TOPOLOGY = {"t1": ["q1", "q2", "b"], "t2": ["b"]}
EVENT_PERMUTATIONS = {"t1": [["q1", "q2"]]}
EVENT_CLASSIFICATIONS = ["signal"]
FRAC_TRAIN = 0.8

# k-fold training on the event number, fold = event % N_FOLDS (N_FOLDS = 2: even/odd). The model of
# fold k is trained on the events of the other folds and applied in the analysis only to the events of
# fold k (../common/spanet_folds.py), so no template event is scored by a model that saw it.
# parquet_to_h5.py --fold k: training file = event % N_FOLDS != k (all of it; SPANet takes the
# validation from its end), test file = fold k, i.e. the events the model is applied to (FRAC_TRAIN
# is then not used). Without --fold the converter makes the single-model FRAC_TRAIN split.
N_FOLDS = 2
FOLD_KEY = ("events", "event")          # exported collection / field with the event number

# What the inference (spanet_inference.onnx_inference) can feed: Jet / FatJet / Event any subset (the
# model's feature lists in spanet_models.py), Lepton and Met fixed; a model trained on other inputs
# needs the inference extended (../common/make_spanet_configs.py warns)
INFERENCE_FEATURES = {
    "Jet": ["MASK", "pt", "eta", "sin_phi", "cos_phi", "btagB"],
    "FatJet": ["pt", "eta", "sin_phi", "cos_phi", "bbtag", "xbb_wp_L", "xbb_wp_M", "xbb_wp_T"],
    "Event": list(EVENT_FEATURES),
    "Lepton": ["pt", "eta", "sin_phi", "cos_phi"],
    "Met": ["pt", "sin_phi", "cos_phi"],
}
INFERENCE_FIXED = {"Lepton", "Met"}


# ---------------------------------------------------------------- helpers
def sample_names():
    return list(SAMPLES)


def exported_fields(collection):
    """Fields of the workflow collection to export (deduplicated, in order)."""
    return list(dict.fromkeys(EXPORT[collection]["fields"].values()))


def validate():
    """Basic consistency checks (raises ValueError)."""
    for name, (collection, features) in SPANET_INPUTS.items():
        if collection not in EXPORT:
            raise ValueError(f"SPANET_INPUTS[{name}] uses {collection}, which is not in EXPORT")
        derived = {"MASK": "pt", "sin_phi": "phi", "cos_phi": "phi", "is_electron": "pdgId"}
        if collection == XBB_SCORE[0]:          # xbb_wp_<WP>: built from the score at the h5 conversion
            derived.update({f"xbb_wp_{wp}": XBB_SCORE[1] for wp in (XBB_WPS or {})})
        for feature in features:
            if feature.startswith("xbb_wp_") and feature[7:] not in (XBB_WPS or {}):
                raise ValueError(f"SPANet input {name}.{feature} needs XBB_WPS['{feature[7:]}']")
            needed = derived.get(feature, feature)
            if needed not in EXPORT[collection]["fields"]:
                raise ValueError(f"SPANet input {name}.{feature} needs feature '{needed}' of {collection} in EXPORT")
    for coll, matched in MATCHED_COLLECTIONS.items():
        for c in (coll, matched):
            if c not in EXPORT or not EXPORT[c].get("jagged"):
                raise ValueError(f"MATCHED_COLLECTIONS: {c} must be a jagged collection in EXPORT")
    for sample, opts in SAMPLES.items():
        subs = opts.get("subsamples")
        if not (subs is None or subs == "ttbar" or isinstance(subs, dict)):
            raise ValueError(f"SAMPLES[{sample}]['subsamples'] must be None, 'ttbar' or a dict")
    for collection, spec in EXPORT.items():
        if spec.get("jagged") and spec.get("max") == 1:
            raise ValueError(f"EXPORT[{collection}]: max = 1 is a flat column, drop 'jagged'")
    if not (isinstance(N_FOLDS, int) and N_FOLDS >= 1):
        raise ValueError(f"N_FOLDS = {N_FOLDS}: must be an integer >= 1")
    if N_FOLDS > 1 and FOLD_KEY[1] not in EXPORT.get(FOLD_KEY[0], {}).get("fields", {}):
        raise ValueError(f"N_FOLDS = {N_FOLDS} needs the event number {'.'.join(FOLD_KEY)} in EXPORT")

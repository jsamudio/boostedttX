"""
Shared pocket-coffea configuration of the SPANet inference step.

Every inference_conf_<group>.py is a two-line wrapper around build_config(<group>);
the groups (which samples, data/MC, ...) are defined in samples.GROUPS and
the SPANet models in spanet_models.py.

    pocket-coffea run --cfg inference_conf_signal.py -o output_signal

Environment overrides (no need to edit any file for these):
    PC_ERAS=2017,2018            eras to process (default: DEFAULT_ERAS below)
    PC_SAMPLES=ttHTobb,TTZToBB   only these samples of the group (quick tests)
    PC_JEC_VARIATION=...         shape variation to run on top of nominal (default: nominal only):
                                   JES_...       one JES source (analysis_years.jes_run_tags), AK4 + AK8
                                                 + type-1 MET jets shifted together -> AK4AK8_JES_<source>Up/Down
                                                 e.g. JES_Regrouped_FlavorQCD, JES_Regrouped_HF_year (per-year
                                                 group, the year of each era), JES_AbsoluteStat (full set)
                                                 JES_FlavorPure<F>: AK4 jets of that flavour only; JES_FlavorQCD_AK8: AK8 only
                                   JER           AK4 in 6 (|eta|, pT) regions -> AK4PFchs_JER_<region>Up/Down,
                                                 AK8 -> AK8PFPuppi_JERUp/Down
                                   JMSJMR        AK8 mass scale/resolution -> JMSUp/Down, JMRUp (Up only)
                                   METUnclust    unclustered energy of the type-1 MET -> METUnclustUp/Down
                                   MuonScale     muon momentum scale (Rochester, RoccoR total uncertainty,
                                                 MC) -> muon_roccorUp/Down; needs the Rochester corrections on
    PC_NO_ROCHESTER=1            muon Rochester corrections off (impact check against the nominal)
    PC_DCTR=0 / 1                DCTR hdamp weights dctr_hdamp_up/down for DCTR_HDAMP['samples'] (5FS ttbar,
                                 dctr.py): default on in nominal runs of groups with those samples; 0 = off,
                                 1 = also in shape-variation runs
"""
import os
import sys

import cloudpickle
from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.columns_manager import ColOut
from pocket_coffea.lib.cut_functions import eventFlags, goldenJson
from pocket_coffea.lib.hist_manager import Axis, HistConf
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.parameters import defaults

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "common"))  # configs/common
import analysis_years
import custom_cut_functions
import samples
import spanet_inference
import spanet_models
import spanet_training
import outvars
import dctr
from analysis_years import xbb_wp_cuts, ERAS, jes_run_tags, jes_source, jes_jet_types
from fatjet_mass_variations import FatJetMassVariations
from jet_variation_splits import JetsCalibratorSplit
from custom_cut_functions import (precut, hlt_cut, event_selection, vetoE, vetoMu,
                                  HEM_veto, btag_mask, genMatch, non_genMatch, get_genTtbarId_100_eq,
                                  trig_event_selection_run2, HLT_PATHS, get_spanet_selection, get_flag_cut)
from pocket_coffea.parameters.cuts import passthrough
from spanet_inference import ZHbbSpanetProcessor
import parton_matching
import event_variables
import spanet_folds
import spanet_training_workflow
from spanet_training_workflow import ZHbbSpanetTrainingProcessor
from met_calibration import CALIBRATORS as MET_CALIBRATORS   # type-1 PF MET for Run 2 (configs/common/met_calibration.py)
from pocket_coffea.lib.correction_cache import load_correction_set

# Default pocket-coffea sequence with the type-1 MET; the jet calibrator extended with the split
# JER and pure-flavour JES variations (jet_variation_splits.py); plus the JMS/JMR variations
CALIBRATORS = [JetsCalibratorSplit if c.name == "jet_calibration" else c for c in MET_CALIBRATORS] + [FatJetMassVariations]

for _module in (spanet_inference, custom_cut_functions, analysis_years, samples, spanet_models,
                spanet_training, spanet_training_workflow, parton_matching, event_variables, dctr, spanet_folds):
    cloudpickle.register_pickle_by_value(_module)


def active_spanet_models():
    """The ACTIVE_MODELS entries of spanet_models.py, checked (k-fold entries: ../common/spanet_folds.py)."""
    models = spanet_models.active_models()
    spanet_folds.check_models(models)
    return models

LOCALDIR = os.path.dirname(os.path.abspath(__file__))

# Eras processed when PC_ERAS is not set
DEFAULT_ERAS = ['2018']

# DCTR hdamp weights dctr_hdamp_up/down: the hdamp (ME-PS matching) shape uncertainty of the 5FS ttbar
# (TTBar in the cards, makeDatacard 'hdamp'). The models are trained on 5FS ttbar and reproduce the
# dedicated 5FS hdamp samples (gen-level check, 2026-11-06); they do not describe the 4FS ttbb (tt_B keeps
# the lnN hdamp_ttbb from its dedicated samples), see review-notes "DCTR hdamp validation (ttbb 2018)".
# On by default in the nominal MC runs of groups with these samples, off in the shape-variation runs
# (dctr_options; PC_DCTR=1 forces it on, PC_DCTR=0 off).
# 13 TeV classifiers of the TOP MLReweighting twiki (CERN login, so downloaded by hand into
# params/dctr/, not in git): https://twiki.cern.ch/twiki/pub/CMS/MLReweighting/<file>
DCTR_DIR = f"{LOCALDIR}/params/dctr"
DCTR_HDAMP = {
    "samples": ["TTToSemiLeptonic", "TTTo2L2Nu", "TTToHadronic"],
    "models": {"up": f"{DCTR_DIR}/mymodel12_hdamp_up_13TeV.onnx",
               "down": f"{DCTR_DIR}/mymodel12_hdamp_down_13TeV.onnx"},
}

# params/<name>.yaml merged on top of the pocket-coffea defaults (overrides only).
# skim_params holds the lepton selection cuts read by object_cleaning_functions.lep_sel / soft_lep_sel.
PARAMETER_FILES = ["object_preselection", "skim_params", "lepton_scale_factors", "jets_calibration",
                   "event_flags", "jet_scale_factors", "met_xy_correction"]

# Jet types whose JES/JER variations are run (AK4CorrT1METJetchs follows AK4PFchs for the type-1 MET)
VARIED_JET_TYPES = ["AK4PFchs", "AK8PFPuppi"]
# For JES: one variation shifts all of these together (pocket-coffea merge_collections_for_variations),
# named AK4AK8_JES_<source>Up/Down. JME: AK4 and AK8 JES fully correlated within a year, the same scheme
# applied to both jet types simultaneously. (Separate AK4 / AK8 variations 2026-12-01 to 2026-12-09.)
# JER keeps the default merging (AK4PFchs with the type-1 MET jets): AK4 and AK8 JER varied separately.
JES_MERGED_NAME = "AK4AK8"
JES_MERGED_JET_TYPES = ["AK4PFchs", "AK4CorrT1METJetchs", "AK8PFPuppi"]

# Kept for reference / parity with the old configs: the pocket-coffea runner takes its run options
# from the command line or a --custom-run-options YAML, not from this dictionary.
RUN_OPTIONS = {
    "executor"       : "dask/lxplus",
    "env"            : "myenv",
    "cores"          : 4,
    "workers"        : 1,
    "scaleout"       : 50,
    "worker_image"   : "/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/cms-analysis/general/pocketcoffea:lxplus-cc7-latest",
    "queue"          : "microcentury",
    "walltime"       : "00:40:00",
    "mem_per_worker" : "4GB",
    "disk_per_worker": "1GB",
    "exclusive"      : False,
    "chunk"          : 400000,
    "retries"        : 50,
    "treereduction"  : 20,
    "adapt"          : False,
}

HISTOGRAMS = {
    "mAK8": HistConf([Axis(coll="FatJetGood", field="particleNet_mass", bins=100, start=0, stop=200, label=r"$M_{pNet}$ [GeV]")]),
    "zhbbtag": HistConf([Axis(coll="FatJetGood", field="particleNetMD_Xbb", bins=40, start=0, stop=1, label=r"$Xbb_{pNet}$", pos=0)]),
    "zhbbtag_sorted": HistConf([Axis(coll="FatJetSorted", field="particleNetMD_Xbb", bins=40, start=0, stop=1, label=r"$Xbb_{pNet}$", pos=0)]),
    "outZH_b1_pt": HistConf([Axis(coll="events", field="outZH_b1_pt", bins=100, start=0, stop=200, label=r"$Xbb_{pNet}$", pos=0)]),
}


def _env_list(name):
    value = os.environ.get(name, "").strip()
    return [v.strip() for v in value.split(",") if v.strip()] if value else None


def check_jes_source(parameters, era, source, jet_types=VARIED_JET_TYPES):
    """Raise if the JES source is missing in the JME file of one of the jet types for this era."""
    for jet_type in jet_types:
        calib = parameters.jets_calibration.jet_types[jet_type][era]
        key = f"{calib.jec_mc}_{source}_{jet_type}"
        if key not in load_correction_set(calib.json_path).keys():
            raise ValueError(f"JES source '{source}' not found for {jet_type} {era}: no '{key}' in {calib.json_path}")


def shape_variation_settings(parameters, eras, variation):
    """Shape calibrator for PC_JEC_VARIATION, and the jet calibrator settings it needs."""
    no_jet_variations = {jet_type: {era: [] for era in ERAS} for jet_type in VARIED_JET_TYPES}
    if not variation or variation.lower() == "nominal":
        return "jet_calibration", no_jet_variations
    if variation == "JMSJMR":
        return "fatjet_mass", no_jet_variations
    if variation == "METUnclust":
        return "met_type1_run2", no_jet_variations
    if variation == "MuonScale":
        # pocket-coffea's MuonsRochesterCalibrator: muon_roccorUp/Down (MC), pt x (SF +/- total RoccoR error)
        off = [era for era in eras if not parameters.lepton_scale_factors.muon_sf.rochester.apply.get(era, False)]
        if off:
            raise ValueError(f"PC_JEC_VARIATION=MuonScale needs the Rochester corrections, off for {off} "
                             f"(PC_NO_ROCHESTER set?)")
        return "muons_rochester", no_jet_variations
    if variation == "JER":
        # default merging (AK4PFchs with the type-1 MET jets): AK4 and AK8 are varied separately;
        # the AK4 JER is split into the JME (|eta|, pT) regions (jet_variation_splits.py)
        return "jet_calibration", {jet_type: {era: ["JER"] for era in ERAS} for jet_type in VARIED_JET_TYPES}
    if variation in jes_run_tags("regrouped") + jes_run_tags("full"):
        jet_types = jes_jet_types(variation)
        for era in eras:
            check_jes_source(parameters, era, jes_source(variation, era), jet_types)
        if len(jet_types) > 1:          # AK4 and AK8 shifted together
            parameters.jets_calibration.merge_collections_for_variations = {
                era: {JES_MERGED_NAME: JES_MERGED_JET_TYPES} for era in ERAS}
        jes = {era: [f"JES_{jes_source(variation, era)}"] for era in ERAS}
        return "jet_calibration", {jet_type: (jes if jet_type in jet_types else no_jet_variations[jet_type])
                                   for jet_type in VARIED_JET_TYPES}
    raise ValueError(f"PC_JEC_VARIATION={variation} not known: use nominal, JER, JMSJMR, METUnclust, MuonScale or a JES tag "
                     f"of analysis_years.jes_run_tags(): {jes_run_tags()}")


def dctr_options(sample_list):
    """Workflow option 'dctr_hdamp' (configs/common/dctr.py): DCTR_HDAMP, or None (off).
    On by default when the group has DCTR_HDAMP samples and the run is nominal (no PC_JEC_VARIATION: the
    cards take hdamp from the nominal pickles only); PC_DCTR=1 forces it on, PC_DCTR=0 off."""
    flag = os.environ.get("PC_DCTR", "")
    if flag == "0":
        return None
    variation = os.environ.get("PC_JEC_VARIATION", "")
    if flag != "1" and (not set(sample_list) & set(DCTR_HDAMP["samples"])
                        or (variation and variation.lower() != "nominal")):
        return None
    missing = [var for var, path in DCTR_HDAMP["models"].items() if not path]
    if missing:
        raise ValueError(f"DCTR hdamp weights on but no DCTR model for {missing}: set DCTR_HDAMP['models'] in inference_common.py")
    absent = [path for path in DCTR_HDAMP["models"].values() if not os.path.exists(path)]
    if absent:
        raise FileNotFoundError(f"DCTR hdamp weights on (PC_DCTR=0 turns them off) but the DCTR model(s) {absent} are missing: download them from "
                                f"https://twiki.cern.ch/twiki/pub/CMS/MLReweighting/ (CERN login) into {DCTR_DIR}/")
    print(f"--> DCTR hdamp weights for {DCTR_HDAMP['samples']}")
    return {"samples": list(DCTR_HDAMP["samples"]), "models": dict(DCTR_HDAMP["models"])}


ROCCOR_BUILD = ("SRC=$(python3 -c \"import os, pocket_coffea; print(os.path.join(os.path.dirname(pocket_coffea.__file__), "
                "'lib/calibrators/legacy'))\") && g++ -O2 -shared -fPIC -std=c++17 -I$SRC -o {so} $SRC/RoccoR_wrap.cc")


def check_roccor(parameters, eras):
    """The Rochester calibrator loads a compiled RoccoR.so (lepton_scale_factors.muon_sf.rochester.so_path),
    which pocket-coffea's install does not ship: fail early, with the build command, if it is missing."""
    roc = parameters.lepton_scale_factors.muon_sf.rochester
    if not any(roc.apply.get(era, False) for era in eras):
        return
    so = str(roc.so_path)
    if not os.path.exists(so):
        raise FileNotFoundError(f"Rochester library {so} missing. Build it once (in the container, from configs/Run2):\n"
                                f"  {ROCCOR_BUILD.format(so=so)}\nor set PC_NO_ROCHESTER=1 to run without Rochester.")


def load_parameters(eras):
    """Default pocket-coffea parameters + params/*.yaml, with the shape variation from the environment."""
    defaults.register_configuration_dir("config_dir", LOCALDIR + "/params")
    parameters = defaults.merge_parameters_from_files(
        defaults.get_default_parameters(),
        *[f"{LOCALDIR}/params/{name}.yaml" for name in PARAMETER_FILES],
        update=True)

    if os.environ.get("PC_NO_ROCHESTER"):
        for era in ERAS:
            parameters.lepton_scale_factors.muon_sf.rochester.apply[era] = False
        print("--> Rochester corrections off")
    check_roccor(parameters, eras)

    variation = os.environ.get("PC_JEC_VARIATION")
    shape_calibrator, jet_variations = shape_variation_settings(parameters, eras, variation)
    # Only the requested variation (or none) is run in this job
    parameters.jets_calibration.variations = jet_variations
    print(f"--> Shape calibrator: {shape_calibrator}, variation: {variation or 'nominal only'}")
    return parameters, [shape_calibrator]


def dataset_jsons(sample_list):
    """Dataset files: the nominal ones, the pending ones (samples.PENDING_DATASET_JSONS) that exist, and
    those of the variation samples that are processed (built from datasets/ttbar_variations_definitions.json,
    so they may not exist yet)."""
    names = list(samples.DATASET_JSONS)
    for name, sample in samples.PENDING_DATASET_JSONS.items():
        if os.path.exists(f"{LOCALDIR}/datasets/{name}.json"):
            names.append(name)
        elif sample in sample_list:
            raise FileNotFoundError(f"datasets/{name}.json (part of sample {sample}) not built: transfer the "
                                    f"dataset, then pocket-coffea build-datasets --cfg datasets/<its definitions>.json")
    for name in samples.TTBAR_VARIATION_SAMPLES:
        if name in sample_list:
            if not os.path.exists(f"{LOCALDIR}/datasets/{name}.json"):
                raise FileNotFoundError(f"datasets/{name}.json not built: pocket-coffea build-datasets "
                                        f"--cfg datasets/ttbar_variations_definitions.json")
            names.append(name)
    return [f"{LOCALDIR}/datasets/{name}.json" for name in names]


def build_subsamples():
    subsamples = {}
    for sample in samples.TTBAR_SAMPLES + samples.TTBAR_VARIATION_SAMPLES:
        subsamples[sample] = {name: [get_genTtbarId_100_eq(ids)] for name, ids in samples.TTBAR_SPLIT.items()}
    for sample in samples.SIGNAL_SAMPLES:
        subsamples[sample] = {"genMatch": [genMatch], "non_genMatch": [non_genMatch]}
    return subsamples


def build_spanet_subsamples():
    subsamples = {}
    for sample, opts in spanet_training.SAMPLES.items():
        subs = opts.get("subsamples")
        if subs == "ttbar":
            subsamples[sample] = {name: [get_genTtbarId_100_eq(ids)] for name, ids in samples.TTBAR_SPLIT.items()}
        elif subs:
            subsamples[sample] = {name: [get_flag_cut(flag)] for name, flag in subs.items()}
    return subsamples


def build_spanet_columns(category):
    """Columns of the SPANet training inputs (spanet_training.EXPORT), MC only."""
    cols = []
    for collection, spec in spanet_training.EXPORT.items():
        fields = spanet_training.exported_fields(collection)
        if spec.get("max") == 1:
            cols.append(ColOut(collection, fields, pos_end=1, store_size=False))
        else:
            cols.append(ColOut(collection, fields, pos_end=spec.get("max")))
    return {"common": {"inclusive": [], "bycategory": {category: cols}}, "bysample": {}}


def build_columns(sample_list, is_data):
    models = spanet_models.ACTIVE_MODELS
    spanet_vars = [c for m in models for c in spanet_models.score_columns(m) + spanet_models.encoder_columns(m)]
    spanet_colouts = [ColOut(f"spanet_output_{m}", ["signal"], flatten=False) for m in models]

    if is_data:
        event_vars = [v for v in outvars.common_vars if v not in outvars.mc_only_vars] + outvars.validation_vars
    else:
        event_vars = outvars.common_vars + outvars.validation_vars + outvars.weight_vars
    event_vars += [v for v in outvars.ele_energy_vars if v not in event_vars]
    event_vars += outvars.event_id_vars

    bysample = {}
    for sample in sample_list:
        extra = {"sig": outvars.sig_vars + outvars.pdf_vars,
                 "bkg": outvars.bkg_vars + outvars.pdf_vars}.get(samples.extra_column_group(sample), [])
        cols = [ColOut("events", extra)] if extra else []
        if sample in samples.EFT_SAMPLES:
            cols.append(ColOut("events", samples.EFT_COLUMNS))
        if cols:
            bysample[sample] = {"inclusive": cols}

    return {
        "common": {
            "inclusive": [],
            "bycategory": {"btag_mask": [ColOut("events", event_vars + spanet_vars)] + spanet_colouts},
        },
        "bysample": bysample,
    }


# HLT paths of all Run 2 eras (without "HLT_"), exported by the trigger-efficiency groups;
# paths that do not exist in an era are filled with False by the processor
TRIGEFF_HLT_COLUMNS = sorted({p.replace("HLT_", "") for era in HLT_PATHS.values()
                              for paths in era.values() for p in paths})


def build_trigeff_columns(sample_list):
    """Columns read by TrigEff.ipynb: lepton kinematics, jet counts and HLT bits for all samples,
    plus the MC weights for the MC samples. The category keeps the name 'btag_mask' for the notebook."""
    common = [ColOut("events", outvars.val_vars_trig + ["n_ak4jets", "n_b_outZH"]),
              ColOut("HLT", TRIGEFF_HLT_COLUMNS)]
    mc_only = [ColOut("events", outvars.weight_vars + outvars.bkg_vars)]
    bysample = {s: {"inclusive": mc_only} for s in sample_list if s not in samples.DATA_SAMPLES}
    return {"common": {"inclusive": [], "bycategory": {"btag_mask": common}}, "bysample": bysample}


def build_config(group, eras=None, sample_list=None):
    """Configurator for one sample group of samples.GROUPS."""
    opts = samples.GROUPS[group]
    eras = eras or _env_list("PC_ERAS") or DEFAULT_ERAS
    sample_list = sample_list or _env_list("PC_SAMPLES") or opts["samples"]
    unknown = [e for e in eras if e not in ERAS]
    if unknown:
        raise ValueError(f"Unknown era(s) {unknown}; choose from {ERAS}")
    is_data = opts.get("is_data", False)
    selection = opts.get("selection", "analysis")
    print(f"--> Inference group '{group}' ({selection}): samples {sample_list}, eras {eras}, "
          f"SPANet models {spanet_models.ACTIVE_MODELS if selection == 'analysis' else 'none'}")

    parameters, shape_calibrators = load_parameters(eras)

    # HEM_veto only acts on 2018 (MC: the HEM-affected lumi fraction, data: run >= 319077)
    workflow = ZHbbSpanetProcessor
    weights = ["genWeight"]
    subsamples = build_subsamples()
    if selection == "trigeff":
        # ttbar e-mu, no trigger requirement (TrigEff.ipynb applies the reference / target triggers)
        skim = [eventFlags, goldenJson, precut]
        preselections = [trig_event_selection_run2, vetoE, vetoMu, HEM_veto]
        categories = {"btag_mask": [passthrough]}
        columns = build_trigeff_columns(sample_list)
    elif selection == "spanet":
        # analysis preselection + the training category of spanet_training.SELECTION
        spanet_training.validate()
        if is_data or any(s in samples.DATA_SAMPLES for s in sample_list):
            raise ValueError("The SPANet training inputs need gen information, not data")
        skim = [eventFlags, goldenJson, precut, hlt_cut]
        preselections = [event_selection, vetoE, vetoMu, HEM_veto]
        categories = {spanet_training.CATEGORY: [get_spanet_selection(spanet_training.SELECTION)]}
        columns = build_spanet_columns(spanet_training.CATEGORY)
        workflow = ZHbbSpanetTrainingProcessor
        weights = list(spanet_training.WEIGHTS)
        subsamples = build_spanet_subsamples()
    else:
        skim = [eventFlags, goldenJson, precut, hlt_cut]
        preselections = [event_selection, vetoE, vetoMu, HEM_veto]
        # The b-tag requirement is a category (not a preselection) so that the processor can
        # accumulate the b-tag SF normalization sums on the events before it.
        categories = {"btag_mask": [btag_mask]}
        columns = build_columns(sample_list, is_data)

    workflow_options = {
        "parton_jet_min_dR": 0.3,
        "parton_jet_min_dR_postfsr": 1.0,
        "sf_dir": LOCALDIR,
        "spanet_models": active_spanet_models() if selection == "analysis" else {},
        "xbb_wp_cuts": {era: xbb_wp_cuts(era) for era in ERAS},
        "btag_calib": not is_data and selection == "analysis",
        "prefilter_btag_mask": selection == "analysis",
        "dctr_hdamp": dctr_options(sample_list) if selection == "analysis" and not is_data else None,
        "trigger_reference_muon": opts.get("reference_muon", False),
        "hlt_columns": TRIGEFF_HLT_COLUMNS if selection == "trigeff" else [],
    }
    if selection == "spanet":
        workflow_options.update({
            "clean_jets": spanet_training.CLEAN_JETS,
            "matching": dict(spanet_training.MATCHING),
            "extra_b_samples": [s for s, o in spanet_training.SAMPLES.items() if o.get("extra_b_as_boson")],
            # plain dicts (the workflow options are saved as JSON); the workflow builds the Cut
            "spanet_selection": dict(spanet_training.SELECTION),
            "event_features": {"btag_wps": list(spanet_training.BTAG_COUNT_WPS),
                               "count_clean": spanet_training.COUNT_CLEAN_JETS},
        })
    if opts.get("dump_dir"):
        workflow_options["dump_columns_as_arrays_per_chunk"] = opts["dump_dir"].format(era="_".join(eras))

    return Configurator(
        parameters=parameters,
        datasets={
            "jsons": dataset_jsons(sample_list),
            "filter": {
                "samples": sample_list,
                "samples_exclude": [],
                "year": eras,
            },
            "subsamples": subsamples,
        },
        workflow=workflow,
        calibrators=CALIBRATORS,
        workflow_options=workflow_options,
        # MET filters (params/event_flags.yaml) and golden JSON (data) are standard pocket-coffea skim cuts
        skim=skim,
        preselections=preselections,
        categories=categories,
        weights_classes=common_weights,
        weights={"common": {"inclusive": weights}},
        variations={
            "weights": {"common": {"inclusive": []}},
            "shape": {"common": {"inclusive": shape_calibrators}},
        },
        variables=HISTOGRAMS,
        columns=columns,
    )

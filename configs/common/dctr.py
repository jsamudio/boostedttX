"""
DCTR reweighting of the ttbar hdamp variation: per-event weights that turn the nominal sample into the
hdamp up / down prediction, from two classifiers (ONNX) per model set.

Model sets (inputs):
  "tt"    5FS ttbar (TOP MLReweighting twiki models, 13 / 13.6 TeV): the gen top and antitop (GenPart,
          pdgId +-6, isFirstCopy), six features each
              log10(pT), rapidity, phi, mass / MAX_MASS, particle id (t 0.1, tbar 0.2), hdamp / mt (nominal)
          stacked as (t, tbar) -> shape (n, 2, 6).
  "ttbb"  4FS ttbb (classifiers trained on the 4FS nominal vs hdamp samples, apply_hdamp_weights.py of their
          author): t, tbar as above, then LHEPart[2] (b), LHEPart[3] (bbar), LHEPart[4] (extra parton, only if
          nLHEPart == 11) -> shape (n, 5, 6); particle id PID2FLOAT; an absent particle (wrong pdgId, pT 0, or
          no extra parton) is a row of zeros; rapidity 0 where undefined.
The weight is p0 / p1 of the classifier output. Events with pT(ttbar) >= MAX_TTBAR_PT, or without exactly
one top and one antitop, get weight 1.

The processors call it for the samples of the workflow option 'dctr_hdamp' (inference_common.DCTR_HDAMP:
{name: {"samples", "models", "inputs"}}), before the skim, so that the sums over ALL generated events can
normalize the variations to the nominal cross section (outputToPkl.dctr_norm):

    output["dctr_sums"][sample][dataset][region][variation] = sum of sign(genWeight) * weight

  variation : nominal (weight 1), dctr_hdamp_up, dctr_hdamp_down
  region    : all, and ttB (genTtbarId % 100 >= 51) for samples with genTtbarId
"""
import os

import awkward as ak
import numpy as np
import vector

vector.register_awkward()

MAX_MASS = 243.95          # top mass normalization of the training
HDAMP_NOMINAL = 1.379      # hdamp / mt of the nominal samples (237.9 GeV / 172.5 GeV)
MAX_TTBAR_PT = 1000.       # GeV, the classifiers are not used above
VARIATIONS = ("dctr_hdamp_up", "dctr_hdamp_down")
# 4FS ttbb classifiers: (LHEPart index, required pdgId; None = extra parton, present if nLHEPart == 11)
LHE_SLOTS = ((2, 5), (3, -5), (4, None))
N_LHE_WITH_EXTRA = 11
PID2FLOAT = {21: 0, 6: .1, -6: .2, 5: .3, -5: .4, 4: .5, -4: .6, 3: .7, -3: .8, 2: .9, -2: 1.0, 1: 1.1, -1: 1.2}

_LOCAL_CACHE = {}


def _session(path):
    """ONNX session, kept on the dask worker (or in the module) between chunks."""
    try:
        from dask.distributed import get_worker
        worker = get_worker()
        if not hasattr(worker, "dctr_cache"):
            worker.dctr_cache = {}
        cache = worker.dctr_cache
    except (ImportError, ValueError):
        cache = _LOCAL_CACHE
    if path not in cache:
        import onnxruntime as ort
        opts = ort.SessionOptions()
        opts.intra_op_num_threads = 1
        opts.inter_op_num_threads = 1
        opts.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
        cache[path] = ort.InferenceSession(path, sess_options=opts, providers=['CPUExecutionProvider'])
    return cache[path]


def _features(top, pid):
    n = len(top)
    return np.stack([np.log10(ak.to_numpy(top.pt)), ak.to_numpy(top.rapidity), ak.to_numpy(top.phi),
                     ak.to_numpy(top.mass) / MAX_MASS, np.full(n, pid), np.full(n, HDAMP_NOMINAL)], axis=-1)


def _ratio(path, inputs):
    sess = _session(path)
    pred = sess.run([sess.get_outputs()[0].name], {sess.get_inputs()[0].name: inputs})[0]
    return pred[:, 0] / pred[:, 1]


def _safe_rapidity(pz, e):
    """Rapidity, 0 where undefined (absent particle), as in apply_hdamp_weights.py."""
    ok = (e + pz > 0) & (e - pz > 0)
    return np.where(ok, 0.5 * np.log(np.where(ok, e + pz, 1) / np.where(ok, e - pz, 1)), 0.0)


def row_4f(pt, eta, phi, m, pid, present, hdamp=HDAMP_NOMINAL):
    """One particle's inputs of the 4FS classifiers (numpy arrays per event); zeros where absent."""
    pt = np.where(present, pt, 1.0)
    px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
    e = np.sqrt(px ** 2 + py ** 2 + pz ** 2 + m ** 2)
    row = np.stack([np.log10(pt), _safe_rapidity(pz, e), phi, m / MAX_MASS, pid, np.full(len(pt), hdamp)], axis=1)
    return np.where(present[:, None], row, 0.0)


def lhe_rows_4f(lhe):
    """Rows of the LHE_SLOTS partons from an LHEPart collection (events already restricted)."""
    n_lhe = ak.to_numpy(ak.num(lhe))
    rows = []
    for i, pdg_needed in LHE_SLOTS:
        col = {v: ak.to_numpy(ak.fill_none(ak.pad_none(lhe[v], i + 1)[:, i], 0)).astype(float)
               for v in ("pt", "eta", "phi", "mass", "pdgId")}
        pdg = col["pdgId"].astype(int)
        present = ((pdg == pdg_needed) if pdg_needed is not None else (n_lhe == N_LHE_WITH_EXTRA)) & (col["pt"] > 0)
        pid = np.array([PID2FLOAT.get(p, 0) for p in pdg], dtype=float)
        rows.append(row_4f(col["pt"], col["eta"], col["phi"], col["mass"], pid, present))
    return rows


def dctr_hdamp_weights(events, models, inputs="tt"):
    """(up, down) per-event weights; models = {"up": onnx path, "down": onnx path}; inputs "tt" (5FS
    ttbar classifiers) or "ttbb" (4FS ttbb classifiers, see the module docstring)."""
    if inputs not in ("tt", "ttbb"):
        raise ValueError(f"DCTR inputs must be 'tt' or 'ttbb', got {inputs!r}")
    up, down = np.ones(len(events)), np.ones(len(events))
    gen = events.GenPart
    first = gen.hasFlags(['isFirstCopy'])
    tops, antitops = gen[(gen.pdgId == 6) & first], gen[(gen.pdgId == -6) & first]
    valid = ak.to_numpy((ak.num(tops) == 1) & (ak.num(antitops) == 1))
    if not valid.any():
        return up, down

    def p4(p):
        return vector.zip({"pt": p.pt, "eta": p.eta, "phi": p.phi, "mass": p.mass})
    t, tbar = p4(tops[valid][:, 0]), p4(antitops[valid][:, 0])
    if inputs == "tt":
        x = np.stack([_features(t, 0.1), _features(tbar, 0.2)], axis=1).astype(np.float32)
    else:
        n = int(valid.sum())
        rows = [row_4f(*(ak.to_numpy(getattr(top, v)).astype(float) for v in ("pt", "eta", "phi", "mass")),
                       np.full(n, pid), np.ones(n, bool)) for top, pid in ((t, 0.1), (tbar, 0.2))]
        x = np.stack(rows + lhe_rows_4f(events.LHEPart[valid]), axis=1).astype(np.float32)
    in_range = ak.to_numpy((t + tbar).pt) < MAX_TTBAR_PT
    up[valid] = np.where(in_range, _ratio(models["up"], x), 1.0)
    down[valid] = np.where(in_range, _ratio(models["down"], x), 1.0)
    return up, down


def fill_dctr_sums(events, weights, output, sample, dataset):
    """Add this chunk's sums to output['dctr_sums'][sample][dataset][region][variation]."""
    sign = np.sign(ak.to_numpy(events.genWeight))
    regions = {"all": np.ones(len(events), dtype=bool)}
    if "genTtbarId" in events.fields:
        regions["ttB"] = ak.to_numpy(events.genTtbarId % 100 >= 51)
    out = output.setdefault("dctr_sums", {}).setdefault(sample, {}).setdefault(dataset, {})
    for region, mask in regions.items():
        sums = out.setdefault(region, {})
        for variation, w in {"nominal": np.ones(len(events)), **weights}.items():
            sums[variation] = sums.get(variation, 0.0) + float(np.sum(sign[mask] * w[mask]))


def model_set_of(options, sample):
    """The model set of options ({name: {"samples", "models", "inputs"}}) that has this sample, or None."""
    matches = [cfg for cfg in (options or {}).values() if sample in cfg["samples"]]
    if len(matches) > 1:
        raise ValueError(f"sample {sample} is in more than one DCTR model set")
    return matches[0] if matches else None


def apply_dctr_hdamp(events, output, sample, dataset, options):
    """Processor hook (before the skim). options = workflow option 'dctr_hdamp' ({name: {"samples",
    "models", "inputs"}}) or None. Sets events['dctr_hdamp_up'/'dctr_hdamp_down'] and the sums for the
    samples of a model set."""
    cfg = model_set_of(options, sample)
    if cfg is None or len(events) == 0:
        return
    weights = dict(zip(VARIATIONS, dctr_hdamp_weights(events, cfg["models"], cfg.get("inputs", "tt"))))
    for name, w in weights.items():
        events[name] = w
    fill_dctr_sums(events, weights, output, sample, dataset)


def set_default_dctr_columns(events):
    """Weight 1 for the samples without DCTR weights, so that the exported columns exist for all MC."""
    for name in VARIATIONS:
        if name not in events.fields:
            events[name] = np.ones(len(events))


def workflow_option(model_sets, sample_list, env=os.environ):
    """Workflow option 'dctr_hdamp' of a group: the model sets of model_sets ({name: {"samples", "models",
    "inputs", "source"}}) with samples in sample_list, or None. On by default in nominal runs (no
    PC_JEC_VARIATION: the cards take hdamp from the nominal pickles only); PC_DCTR=0 off, PC_DCTR=1 also in
    shape-variation runs. Stops if a model file of a selected set is missing."""
    flag = env.get("PC_DCTR", "")
    variation = env.get("PC_JEC_VARIATION", "")
    if flag == "0" or (flag != "1" and variation and variation.lower() != "nominal"):
        return None
    active = {name: cfg for name, cfg in model_sets.items() if set(sample_list) & set(cfg["samples"])}
    if not active:
        return None
    for name, cfg in active.items():
        absent = [path for path in cfg["models"].values() if not path or not os.path.exists(path)]
        if absent:
            raise FileNotFoundError(f"DCTR hdamp weights on (PC_DCTR=0 turns them off) but the {name} model(s) "
                                    f"{absent} are missing: {cfg.get('source', 'see inference_common.DCTR_HDAMP')}")
        print(f"--> DCTR hdamp weights ({name}, inputs {cfg.get('inputs', 'tt')}) for {sorted(set(sample_list) & set(cfg['samples']))}")
    return {name: {"samples": list(cfg["samples"]), "models": dict(cfg["models"]), "inputs": cfg.get("inputs", "tt")}
            for name, cfg in active.items()}


def normalize_columns(df, dctr_sums, sample, dataset):
    """Scale the dctr_hdamp_up/down columns of an exported DataFrame by S_nominal / S_variation (sums of
    sign(genWeight) x weight over ALL generated events of the dataset, output['dctr_sums']), so that each
    variation keeps the inclusive cross section of the sample and only acceptance and shape change.
    sample may be a subsample (<sample>__<name>). Returns the factors applied ({} if none)."""
    sums = (dctr_sums or {}).get(sample.split("__")[0], {}).get(dataset, {}).get("all")
    if not sums:
        varied = [c for c in VARIATIONS if c in df and not np.all(df[c].to_numpy() == 1.0)]
        if varied:
            raise KeyError(f"{sample}/{dataset}: DCTR weights {varied} but no dctr_sums to normalize them")
        return {}
    factors = {}
    for c in VARIATIONS:
        if c in df and sums.get(c):
            factors[c] = sums["nominal"] / sums[c]
            df[c] = df[c].to_numpy() * factors[c]
    return factors

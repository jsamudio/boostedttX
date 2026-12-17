# Run 3 semileptonic boosted ttZ/ttH analysis (2024)

Same structure as `configs/Run2`, with the Run 3 object definitions. The previous 2024 setup
(`configs/SemiLeptonic_2024`) is kept unchanged for comparison until this one is validated.

## Object definitions

| | 2024 |
|---|---|
| Data / MC | NanoAODv15, Summer24 MC, runs C-I (109.82 fb^-1, golden JSON) |
| MET | PUPPI MET; pocket-coffea's MET calibrator recomputes the type-1 PUPPI MET from `RawPuppiMET` with the recommended JECs (data and MC); jets only, the lepton corrections are not propagated (`params/met_calibration.yaml`, `propagate_leptons: false`, JERC recipe; needs pocket-coffea >= 0.10.0) |
| JECs | pocket-coffea defaults: `Summer24Prompt24_V5`, JER `Summer24Prompt24_JRV2`, reapplied to data and MC (AK4 PUPPI, CorrT1METJet, AK8) |
| AK4 b tagging | UParTAK4, medium WP from pocket-coffea's btagging parameters (`object_preselection.btag.wp`); fixed-WP SFs over L/M/T (multi-WP method 1a) |
| AK8 tagger | GloParT XbbVsQCD = Xbb / (Xbb + QCD); the ZH candidate is the leading fatjet in it |
| Fatjet mass | GloParT 2-prong regressed mass (`globalParT3_massCorrX2p` x raw mass), in data and MC, for the mass window, `ZH_M`, the columns and 4-vectors (`custom_scale_factors.set_fatjet_mass`); no nominal JMS/JMR (JMAR, DNN-regressed masses), JMS 2% (Up/Down) / JMR: 10% Gaussian smearing (JMAR study template), scaled in the cards to 0.3 of its shift (`makeDatacard.JET_TEMPLATE_FRACTION`), Up only; Down mirrored or the nominal at card level (`makeDatacard.ONE_SIDED_JET_DOWN`) as the `JMSJMR` variations (`--jec-variations JMSJMR`, `../common/fatjet_mass_variations.py`) |
| Triggers | Ele30_WPTight_Gsf, Ele115_CaloIdVT_GsfTrkIdT / IsoMu24, Mu50, HighPtTkMu100, CascadeMu100; per primary dataset in data (Muon PD: muon paths; EGamma PD: e/gamma paths and no muon path) |
| Leptons | electrons MVA noIso WP90, muons medium ID, mini-isolation (`params/object_preselection.yaml`) |

Process labels come from `samples.PROCESS_LABELS` (ttZ = TTZToQQ incl. Z->bb, TTLL, TTNuNu;
ttH = ttHTobb, ttHToNonbb); ttbar samples are split by genTtbarId.

## Not derived yet (bottom-up)

1. **Trigger SFs** (next): ttbar e-mu without trigger requirement + `TrigEff.ipynb` (orthogonal
   method), two groups as in Run 2:
   1. `trigeff_ele` (MC + Muon data): the reference muon is the MUO trigger-SF denominator (medium ID +
      PF isolation medium, `pfIsoId >= 3`, no sip3d) and gets the MUO muon trigger SF, whatever
      `TRIGGER_SFS` holds; electron cell (`COFFEA_DIR = outputs/nominal/trigeff_ele/`) ->
      `ele_trig_sf_2024.json.gz`
   2. set `TRIGGER_SFS["2024"]["ele"]` to that file; `trigeff_mu` (MC + EGamma data, analysis muon:
      mini-isolation, sip3d); muon cell (`outputs/nominal/trigeff_mu/`) -> `muon_trig_sf_2024.json.gz`
   3. set `"mu"` to that file (`inference_common.TRIGGER_SFS`) for the analysis
   Until then `ele_trig_sf` = 1 and `mu_trig_sf` = MUO reference SF.

       python3 run_pipeline.py inference --backend pbs --groups trigeff_ele
       python3 run_pipeline.py inference --backend pbs --groups trigeff_mu    # after step 2
2. **b-tag SFs**: fixed-WP SFs (BTV `UParTAK4_comb` for b/c, `UParTAK4_light`), multi-WP method 1a
   over the WPs whose information the analysis uses (`analysis_years.BTAG_SF_WPS` = L/M/T: the
   `n_bjets_<WP>` counts and the M requirement), on all `JetGood`, with our MC efficiency maps
   (`custom_scale_factors.sf_btag_multiwp`; a factor with a negative numerator is set to 1, as BTV
   recommends). Maps per process group (`samples.BTAG_EFF_GROUPS`):
   1. `run_pipeline.py inference --groups btageff` (preselection, before the b-tag requirement)
   2. `python3 derive_btag_eff.py --plots plots/btageff` -> `btag_eff_2024.json.gz`
   3. set `inference_common.BTAG_SFS["2024"]["eff"]` to that file
   Columns: `btag_sf` and `btag_sf_{bc,light}_{correlated,uncorrelated}_{up,down}`; `btag_sf` = 1
   until the maps exist. SPANet also uses the continuous `btagB`, which these SFs do not correct.
3. **Xbb working points**: no central GloParT WPs, so they come from the mistag rate of light-flavour
   fatjets (no B/C hadrons) in tt+LF events: 10% / 5% / 1% for LP / MP / HP.
   `run_pipeline.py inference --groups xbbwp`, then `python3 derive_xbb_wps.py --plots plots/xbbwp`
   prints the `analysis_years.XBB_WP_DICT` entry (and the ttH/ttZ(bb) efficiency, pT dependence).
   On the 2024 outputs the light-mistag targets give very loose cuts (LP 0.0026, 99.7% signal
   efficiency), so the WPs are to be chosen by sensitivity instead: `scan_xbb_wp.py` reads the main
   inference output (signal, bkg, minor) and prints the expected sigma(mu) of ttZ / ttH / tt_B (Fisher,
   pT x mass bins) per cut (`cut` mode), and ranks sets of WP categories above a preselection against
   the continuous score (`multiwp` mode, for the SPANet multi-WP Xbb input).
   Then the multi-WP Xbb SFs as in Run 2.
4. **SPANet**: retrained on these definitions (`spanet_models.py`: `run3_refactor`, ONNX in
   `spanet/models/`; the inference runs without SPANet if `ACTIVE_MODELS` is empty), then pickling /
   datacards.
5. **Pickling and datacards**: ported from Run 2 (see below); the 13.6 TeV inputs listed there are
   still placeholders.

## Pickling and datacards (ported from Run 2)

Same chain as Run 2 without `btag_norm.py` (the fixed-WP SFs need no normalization factor):

    python3 run_pipeline.py pickle norms datacard --groups signal bkg minor [--jec-variations JMSJMR ...]

AN figures (SPANet edges, templates, trigger plots, Data/MC 2024): `python3 ../common/make_an_plots.py --runs Run3`
(see `../common/README.md`).

Shape-variation runs (`--jec-variations`, MC only): jet variations (`JES_Total`, `JER`, the JES sources),
`JMSJMR` (fatjet mass), `METUnclust` (PUPPI MET unclustered energy, pocket-coffea's `met_type1_calibration`:
the NanoAOD `PuppiMET_ptUnclusteredUp/Down` shift added to the recomputed MET) and `EleScaleSmear` (electron
scale and smearing, `ele_scaleUp/Down`, `ele_smearUp/Down`). Nuisances per year: `met_unclust_<year>`,
`ele_scale_<year>`, `ele_smear_<year>`. The electron calibrator is `../common/electron_ss_calibrator.py`:
pocket-coffea's, except the MC scale variation, applied to the smeared pt as in the EGM example (pocket-coffea
applies it to the unsmeared pt).

| Script | Run 3 differences from Run 2 |
|---|---|
| `outputToPkl.py` | 13.6 TeV `XSEC_DICT` by dataset name (variation samples: the nominal dataset, `VARIATION_NOMINAL`); no `--btag-norm`; tH SM reweighting as Run 2 (see below); `VV` process |
| `make_process_norms.py`, `theory_norms.py` | ttZ = TTZToQQ (with its Z -> bb events) + TTLL + TTNuNu; ttX sample `TTX`. The processor fills `theory_sums` before the skim (`process_extra_before_skim`) |
| `makeDatacard.py` | hdamp of TTBar: shape from the DCTR weights of the 5FS ttbar (13.6 TeV TOP MLReweighting models, `inference_common.DCTR_HDAMP`, computed in every nominal MC run, normalized per dataset at pickling), as Run 2; `hdamp_ttbb` stays an lnN placeholder (no 13.6 TeV 4FS model); VV pickled but not in the cards (negligible, `../common/minor_process_check.py --process VV`); b-tag nuisances `btag_{bc,light}_correlated` and `btag_{bc,light}_uncorrelated_<year>`; muon ID / iso split into stat (per year) and syst (correlated) as Run 2, no muon reco SF (not needed in Run 3); no Xbb SF, L1 prefiring or PU jet ID; jet nuisances found from the varied pickles (`jet_systematics`: JES correlated, AK4 + AK8 (+ type-1 MET) jets shifted together in one variation `AK4AK8_JES_<source>` -> `jes_<source>` (JME), as Run 2; JER, JMS, JMR per year) |
| `datacard_shapes.py`, `pdf_uncertainty.py`, `TH1.py`, `plot_nn_edges.py` | copies of the Run 2 files |
| `plot_zh_mass.py`, `plot_spanet_roc.py` | copies of the Run 2 files (Z/H mass in the top SPANet bins; ROC and score shapes): 13.6 TeV (`--com`), the backgrounds of the Run 3 cards (no VV, no QCD), ttX legend ttW, tttt, tHW, tHq, tZq; luminosity label in whole fb-1 (2024: 110, as every 2024 figure) |

The processor writes for this: `pdfweight_0..102` (signal and tt+jets), `tt_2b` / `tt_C`
(tt+2b / tt+C cross-section nuisances) and `theory_sums`.

tH SM reweighting: the 2024 THQ / THW ctcvcp samples are generated at kappa_t = -1 with the Run 2
reweight card (SM = `rwgt_12`), but NanoAODv15 has no `LHEReweightingWeight`. The SM weight is taken
from MiniAOD, once, in a CMSSW environment with a grid proxy. The inference does not need it (any time
before the pickling):

    python3 extract_th_sm_weights.py --jobs 16     # per MiniAOD file -> th_sm_weights/<dataset>/ (reruns skip done files)
    python3 extract_th_sm_weights.py --merge       # -> th_sm_weights/THQ_2024.npz, THW_2024.npz (not in git)

`outputToPkl.py` matches the exported (run, lumi, event) to the table (`th_reweighting.th_sm_weights`, fails if
an event is missing), adds `th_sm_weight` (in the nominal weight) and scales the tH normalization by
sum(sign) / sum(sign x w) over all generated events, so the SM cross section is kept. Without the tables:
`outputToPkl.py --th-as-is` (kappa_t = -1 kinematics, for checks only).

4FS ttbb scale choice: the Summer24 TTBB samples are generated at (muR, muF) = (mu0, 2 mu0), but their scale
weights vary both scales around (mu0, mu0). As in Run 2, the analysis nominal is (mu0, mu0): the event weight
gets `ttbb_scale_ref` = LHEScaleWeight[4] (relative to the sample nominal at [5], checked per chunk; the job
stops on samples with another layout) and the scale variations are taken relative to it
(`custom_scale_factors.ttbb_scale_ref` / `scale_ratios`); the normalization keeps the TTbb cross section
(`outputToPkl.get_norm` divides by the sum of sign(genWeight) x `ttbb_scale_ref` in `theory_sums`). The PDF
and PS weights stay relative to the sample nominal. `check_lhe_weights.py TTbb_SemiLeptonic` prints the grid.

`THEORY_LNN` (ttH, ttZ, ttbar scale and PDF, single-top PDF) holds the 13.6 TeV rows of the AN
systematics tables. Placeholders (printed by `makeDatacard.py` at every run, `PLACEHOLDERS`): `TTBAR_MODELLING_LNN` (UE, hdamp, hdamp_ttbb).
V+jets: 13.6 TeV MATRIX W -> l nu (NNLO QCD). Luminosity: 1.6% (`lumi_13p6TeV_2024`, LUM POG 2024 preliminary; 109.82 fb^-1 = brilcalc, eras C-I). `outputToPkl.XSEC_DICT` holds the values of the dataset definitions, to be checked
against their references. `pdf_uncertainty.py` knows the UL PDF sets (103 / 101 members); a Summer24
sample with another set stops the datacard step there. `analysis_years.XBB_WP_DICT` (the LP is the
datacard cut) is provisional: LP 0.25, M / T as the SPANet model.

### EFT scaling
SMEFT samples (2024): `ttHSMEFT` (TTH-1Jet SMEFTsim), `ttbbSMEFT` (private) and `ttZSMEFT` (our NanoAOD of the
central MiniAOD, `TTZ_Central`; `datasets/ttZSMEFT.json` from `../common/build_dataset_local.py`, a pending
dataset until built). The `EFT` group dumps its columns per chunk (`samples.GROUPS['EFT']['dump_dir']`,
`/cms/data/store/user/jsamudio/eftchunks/2024/<dataset>/btag_mask/nominal`); `eft_scaling_ttlf.py` (ported
from Run 2, selection with the 2024 LP of `XBB_WP_DICT`) reads them with the edges written by `makeDatacard.py`:
`--default` (default cards, `combine_scaling_2024.json`, channels Zhpt1..3), `--cut 0.2` (two-step SR + CR,
`combine_scaling_ttlf0p2_2024.json`, channels SR_/CR_Zhpt1..3) or `--argmax`. tt_B is scaled, so the cards need
`--eft-ttbb`. Rerun after every `makeDatacard.py` run.

## SPANet training inputs

Everything that defines the training inputs is in `spanet_training.py`: samples and subsamples,
classes (index = SPANet output position, 0..N-1, as in `spanet_models.SPANET_CLASSES`), the training
category (`SELECTION`), AK4 cleaning, the event-level inputs, gen-matching dR, event weights, the
exported collections / fields (`EXPORT`) and the SPANet inputs (`SPANET_INPUTS`). After editing it:

```bash
python3 run_pipeline.py inference --backend pbs --groups spanet     # ntuples: outputs/nominal/spanet
python3 ../common/make_spanet_configs.py                             # spanet/*.yaml
cd ../spanet_inputs
python3 coffea_to_parquet_script.py -c ../Run3/spanet/features_parquet.yaml \
    -i ../Run3/outputs/nominal/spanet/output_all.coffea -o <dir>/run3.parquet --cat spanet
python3 parquet_to_h5.py -c ../Run3/spanet/features_h5.yaml -i <dir>/run3_*.parquet -o <dir>/run3.h5
```

- Workflow `spanet_training_workflow.py`: the analysis objects, the selection variables (all AK4
  jets, as the analysis), the event-level inputs, then the training category and the gen matching
  (`../common/parton_matching.py`, shared with Run 2). Partons come from the GenPart ancestry, not the
  LHE ordering. AK4 jets carry `matched` / `prov`, and the fatjets are matched to the hard-process H/Z.
- Event-level inputs (`../common/event_variables.py`, SPANet input `Event`): sphericity, aplanarity
  and centrality over the lepton, the candidate fat jet and the AK4 jets outside it; the number of AK4
  jets and of b-tagged jets per working point (`COUNT_CLEAN_JETS`: only jets outside the candidate).
- `make_spanet_configs.py` also writes `spanet/event_info_inputs.yaml` (the INPUTS section of the
  SPANet event-info file), warns if `SPANET_INPUTS` uses inputs the inference does not feed, and prints
  the `spanet_models.py` entry for the trained model.
- Aligned with the Run 2 model `refactor_noOverlap_MultiWP` (2026-11-24): signal = gen-matched
  `ttHTobb` / `TTZToQQ` (`matchedGen_ZHbb_bb`, the Run 2 flag; it also selects Z -> bb in TTZToQQ), AK4
  inputs only outside the candidate (`CLEAN_JETS = True`), fat-jet inputs `xbb_wp_L/M/T`, training cut
  candidate >= L. Intended differences: UParT, PUPPI MET, GloParT, no TTZ->bb sample.
- Training: `make_spanet_configs.py` also writes the complete event-info file `spanet/event_info.yaml`
  (`EVENT_TOPOLOGY`); options `../spanet_inputs/options_files/options_run3.json` (Run 2 hyperparameters,
  no file paths: SPANet's options file would override the command line). Validation = last 5% of the
  training h5 (`train_validation_split`), so the converter's test h5 stays independent for
  `../spanet_inputs/overtraining_check.py` (train vs test and validation vs test, per class).
- Even/odd (k-fold) training, `spanet_training.N_FOLDS = 2`, as in Run 2 (commands in the Run 2 README):
  `parquet_to_h5.py --fold k` for k = 0, 1 (training file `event % 2 != k`, test file `event % 2 == k`),
  one training and one ONNX file per fold; registry entry `"path": ".../<model>_fold{fold}.onnx",
  "n_folds": 2`. The inference scores each event (MC and data) with the model of its fold
  (`../common/spanet_folds.py`), so no template event is scored by a model that saw it.
- `CLASSES` keys are full (sub)sample names: `parquet_to_h5.py` skips (and prints) the files of
  (sub)samples without a key, i.e. the 5FS tt+B and the 4FS tt+C / tt+LF, as in Run 2.
- Xbb working points are not in the export: the parquet keeps the continuous `FatJetSorted.bbtag` and no
  Xbb cut (`SELECTION["min_xbb"] = None`). The training's WPs (`XBB_WPS`, inputs `xbb_wp_L/M/T` =
  bbtag >= cut) and candidate cut (`TRAIN_MIN_XBB`) are applied by `parquet_to_h5.py` (section `xbb` of
  `features_h5.yaml`). Another WP set = edit them, rerun `make_spanet_configs.py` and `parquet_to_h5.py`
  on the same parquet. The model entry records its `xbb_wps`; the inference builds the flags per model.

## Running

```bash
python3 run_pipeline.py inference --backend pbs --groups trigeff_ele btageff
python3 run_pipeline.py inference --backend pbs --groups signal bkg minor data
python3 run_pipeline.py status    --backend pbs --groups trigeff_ele signal bkg minor data
PC_SAMPLES=ttHTobb python3 run_pipeline.py inference --groups signal -- --executor futures --test
```
The PBS tools are shared with Run 2 (`../common`, see `../common/README.md`); the run options of
this analysis are in `run_options_pbs.yaml`.

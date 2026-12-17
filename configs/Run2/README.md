# Run 2 semileptonic boosted ttZ/ttH analysis

## Where things are configured

| What | File |
|---|---|
| Eras, luminosity, Xbb working points, pickle directory, years to make datacards for | `analysis_years.py` |
| Samples, sample groups, subsample splits, which subsamples are pickled | `samples.py` |
| SPANet ONNX models and which ones are active | `spanet_models.py` |
| Inference config (selection, columns, calibrators, workflow options) | `inference_common.py` |
| Inference workflow | `spanet_inference.py` |
| Output columns, weight factors | `outvars.py` |

`inference_conf_{signal,bkg,minor,EFT,data}.py` are two-line wrappers around
`inference_common.build_config(<group>)`.

## Workflow

1. **SPANet training inputs**: `pocket-coffea run --cfg testconf_spanet.py -o spanet_inputs`
   (workflow `zhbbworkflow_spanet.py`), then train and export the ONNX model and add it to
   `spanet_models.py` (set `clean_jets` to match the training inputs).
2. **Inference**, one run per group:
   ```bash
   pocket-coffea run --cfg inference_conf_signal.py -o outputs/nominal/signal
   PC_ERAS=2017,2018 pocket-coffea run --cfg inference_conf_bkg.py -o outputs/nominal/bkg
   PC_JEC_VARIATION=JER pocket-coffea run --cfg inference_conf_minor.py -o outputs/JER/minor
   PC_SAMPLES=ttHTobb pocket-coffea run --cfg inference_conf_signal.py -o test --test   # quick test
   ```
3. **b-tag SF normalization**: `python btag_norm.py -i outputs/nominal/*/merged/*.coffea -o btag_norm.json`
4. **Pickles**: `python outputToPkl.py -i outputs/nominal/*/merged/*.coffea --btag-norm btag_norm.json`
   (jet-variation outputs: add `--variations all --skip-nominal`)
5. **Datacards**: `python makeDatacard.py [--eft-ttbb]`
6. **AN figures**: `python3 ../common/make_an_plots.py` (zh mass, SPANet edges, templates, ROC/score, and the
   DataVsMC / TrigEff notebooks run headless, into `../../an_figures/` with the AN's file names; settings in
   `../common/an_figures.py`, see `../common/README.md`). A notebook alone with parameters:
   `python3 ../common/run_notebook.py TrigEff.ipynb --tags mu --set YEAR=2017 WRITE_SF=0 PLOT_DIR=plots/trigger`

`run_pipeline.py` chains steps 2-5 with the output layout above:
```bash
python run_pipeline.py inference --groups signal bkg minor --eras 2018 --jec-variations JER
python run_pipeline.py btagnorm pickle datacard --jec-variations JER
python run_pipeline.py all --dry-run            # show the commands only
python run_pipeline.py inference -- --executor futures --test   # args after -- go to pocket-coffea
```
(see below for running the inference as PBS jobs)

QCD is its own group (`qcd`, HT 500-inf samples), not in the cards: run it with the other groups when its
negligibility is to be checked (`python3 ../common/minor_process_check.py --process QCD --ttlf-cut 0.2`,
after pickling with `--groups signal bkg minor qcd`).

## SPANet training inputs

Everything that defines the training inputs is in `spanet_training.py`: samples and subsamples,
classes (index = SPANet output position, 0..N-1, as in `spanet_models.SPANET_CLASSES`), the training
category (`SELECTION`), AK4 cleaning, the event-level inputs, gen-matching dR, event weights, the
exported collections / fields (`EXPORT`) and the SPANet inputs (`SPANET_INPUTS`). After editing it:

```bash
python3 run_pipeline.py inference --backend pbs --groups spanet --eras 2016_PreVFP 2016_PostVFP 2017 2018
python3 ../common/make_spanet_configs.py                             # spanet/*.yaml
cd ../spanet_inputs
for f in ../Run2/outputs/nominal/spanet/merged/*.coffea; do      # PBS per-dataset merge
    python3 coffea_to_parquet_script.py -c ../Run2/spanet/features_parquet.yaml \
        -i "$f" -o <dir>/run2_$(basename "$f" .coffea).parquet --cat spanet
done
python3 parquet_to_h5.py -c ../Run2/spanet/features_h5.yaml -i <dir>/run2_*.parquet -o <dir>/run2.h5
```

Training with an independent test set (as Run 3): `parquet_to_h5.py` writes `run2_train_<N>.h5` and
`run2_test_<N>.h5` (`FRAC_TRAIN`); the options `../spanet_inputs/options_files/options_run3.json` (Run 2
hyperparameters, no file keys) take the validation from the last 5% of the training file, so the test
file is never used in the training, the checkpoint choice or the early stopping:

```bash
cd ../../SPANet      # environment with torch and spanet
python3 -m spanet.train -of ../configs/spanet_inputs/options_files/options_run3.json \
    -ef ../configs/Run2/spanet/event_info.yaml -tf <dir>/run2_train_<N>.h5 -l spanet_output -n run2 -g 1
python3 ../configs/spanet_inputs/overtraining_check.py -l spanet_output/run2/version_0 -t <dir>/run2_test_<N>.h5
python3 -m spanet.export spanet_output/run2/version_0 <model>.onnx   # no --input-log-transform: spanet_inference applies log(1+pT)
```

Even/odd (k-fold) training, `spanet_training.N_FOLDS = 2`: with a single model, about 76% of the
semileptonic template events were training events, and the tt+bb training events have a lower disc than
unseen ones (overtraining check, background tail). With the folds, the model of fold k is trained on the
events with `event % 2 != k` and applied only to the events with `event % 2 == k`
(`../common/spanet_folds.py`, data too), so no template event is scored by a model that saw it, and the
full MC stays in the templates. One conversion and one training per fold:

```bash
cd ../spanet_inputs
for k in 0 1; do
    python3 parquet_to_h5.py -c ../Run2/spanet/features_h5.yaml -i <dir>/run2_*.parquet -o <dir>/run2.h5 --fold $k
done                 # run2_fold<k>_train_<N>.h5 (odd/even events), run2_fold<k>_test_<M>.h5 (fold k)
cd ../../SPANet
for k in 0 1; do
    python3 -m spanet.train -of ../configs/spanet_inputs/options_files/options_run3.json \
        -ef ../configs/Run2/spanet/event_info.yaml -tf <dir>/run2_fold${k}_train_<N>.h5 -l spanet_output -n run2_fold$k -g 1
    python3 ../configs/spanet_inputs/overtraining_check.py -l spanet_output/run2_fold$k/version_0 \
        -t <dir>/run2_fold${k}_test_<M>.h5 -o plots/overtraining/run2_fold$k
    python3 -m spanet.export spanet_output/run2_fold$k/version_0 <model>_fold$k.onnx
done
```
Registry entry (printed by `make_spanet_configs.py`): `"path": ".../<model>_fold{fold}.onnx", "n_folds": 2`.
The test file of fold k holds exactly the events the model of fold k is applied to.

`CLASSES` keys are full (sub)sample names. `parquet_to_h5.py` skips the files of (sub)samples without a
key and prints them: the 5FS tt+B (`TTToSemiLeptonic__tt+B`) and the 4FS tt+C / tt+LF
(`TTbb_SemiLeptonic__tt+C/LF`), so `-i <dir>/run2_*.parquet` is safe. `make_spanet_configs.py` lists the
excluded (sub)samples and fails on a key that matches no or several (sub)samples.
Then add the entry printed by `make_spanet_configs.py` to `spanet_models.py` and `ACTIVE_MODELS`.

- Workflow `spanet_training_workflow.py`: the analysis objects, the selection variables (all AK4
  jets, as the analysis), the event-level inputs, then the training category and the gen matching
  (`../common/parton_matching.py`, shared with Run 3). Partons come from the GenPart ancestry, not the
  LHE ordering. AK4 jets carry `matched` / `prov`, and the fatjets are matched to the hard-process H/Z.
- Event-level inputs (`../common/event_variables.py`, SPANet input `Event`): sphericity, aplanarity
  and centrality over the lepton, the candidate fat jet and the AK4 jets outside it; the number of AK4
  jets and of b-tagged jets per working point (`COUNT_CLEAN_JETS`: only jets outside the candidate).
- `make_spanet_configs.py` also writes `spanet/event_info_inputs.yaml` (the INPUTS section of the
  SPANet event-info file) and the complete event-info file `spanet/event_info.yaml` (`EVENT_TOPOLOGY`:
  t1 = q1 q2 b, t2 = b, classification `signal`, as `../spanet_inputs/event_files/trainingfile.yaml`),
  warns if `SPANET_INPUTS` uses inputs the inference does not feed, and prints the `spanet_models.py`
  entry for the trained model.

The old training export (`testconf_spanet.py`, `zhbbworkflow_spanet.py`) is kept for comparison;
the current model `noOverlap_MultiWP` was trained with it.

## Running on the PBS Pro cluster

Each group / jet variation becomes a PBS job array: pocket-coffea splits the files into jobs
(`max-events-per-job` in `run_options_pbs.yaml`), every array subjob runs the futures executor on
8 cores inside the pocketcoffea apptainer image, and a merge array (queued after it) merges the
outputs per dataset into `merged/<dataset>.coffea` (`merge-mode: dataset`; `all` = the old single
`output_all.coffea`). Pass `<outputdir>/merged/*.coffea` to the analysis scripts; `run_pipeline.py`
finds them itself and stops if a dir is only partly merged. Settings (queue, cores, memory, image,
binds, merge mode) are in `run_options_pbs.yaml`.

The jobs need a VOMS proxy. Create it first (inside the apptainer image if `voms-proxy-init` is
not available on the host; it lands in `/tmp/x509up_u<uid>`, visible to both):
```bash
voms-proxy-init -voms cms -rfc --valid 168:0
```
Every `submit` / `resubmit` copies the current proxy to `$HOME` (exported to the jobs as
`X509_USER_PROXY`) and refuses to submit if it has less than 1 h left, so renew it before
resubmitting.

From the host (where `qsub` is available; pocket-coffea is run inside apptainer automatically):
```bash
python run_pipeline.py inference --backend pbs --groups signal bkg minor --eras 2018 --jec-variations JES_ALL JER JMSJMR METUnclust MuonScale
python run_pipeline.py status    --backend pbs --jec-variations JES_ALL JER JMSJMR METUnclust MuonScale     # done/failed/running per group
python run_pipeline.py resubmit  --backend pbs --jec-variations JES_ALL JER JMSJMR METUnclust MuonScale     # failed jobs + new merge
python run_pipeline.py btagnorm pickle datacard --jec-variations JES_ALL JER JMSJMR METUnclust MuonScale    # once everything is merged
```
`resubmit --include-unfinished` also resubmits jobs that never finished (e.g. killed by the batch
system); it refuses while PBS still lists the arrays. Per directory the same is available as
`python ../common/pbs_tools.py submit|status|resubmit|merge <outputdir>`. Job logs: `<outputdir>/job/logs/job_<id>.log`
(first line: the node; a job on a node without CVMFS stops with `CVMFS not available on <node>`).
`python ../common/pbs_tools.py nodes <outputdir>...` groups the failed jobs by node with their last error line,
to tell a bad node from a real failure (node from the log, or from `qstat -x` for older jobs).
The PBS executor and tools are shared with other analyses in `../common` (see `../common/README.md`);
`run_options_pbs.yaml` here holds this analysis' settings.

## pocket-coffea version

The configs target the latest pocket-coffea (0.9.x, calibrator-based). `params/*.yaml` only hold
overrides of the pocket-coffea defaults (correction files come from cvmfs via `${cvmfs:...}`):
muon SF names for the MediumID selection, the UL jet veto maps and the MET filters.
Shape variations are selected per job with `PC_JEC_VARIATION` (`inference_common.py`):
`JES_<source>` (`analysis_years.jes_run_tags`: the 27 individual sources, AK4 + AK8 jets shifted
together, with FlavorQCD replaced by the pure-flavour sources on AK4 jets and FlavorQCD on AK8 jets;
checked against the JME files), `JER` (AK4 in 6 JME (|eta|, pT) regions, AK8 separately,
`jet_variation_splits.py`), `METUnclust` (unclustered MET energy), `MuonScale` (muon momentum scale:
pocket-coffea's Rochester calibrator, `muon_roccorUp/Down` = RoccoR total uncertainty, MC; card nuisance
`muon_scale_<year>`, uncorrelated across years) and `JMSJMR`
(AK8 mass scale/resolution: JMSUp/Down mass x 1.02 / 0.98, JMRUp 10% Gaussian smearing of every jet (the cards take a fraction of its shift, `makeDatacard.JET_TEMPLATE_FRACTION`), no JMRDown; declared by `../common/fatjet_mass_variations.py`, applied in the processor). MET filters and the golden JSON are applied with the
standard `eventFlags` / `goldenJson` skim cuts; JEC/JER and type-1 MET come from the default
calibrator sequence.

## Notes on the inference workflow

* The b-tag requirement (`btag_mask`, >= 2 b jets) is a category, not a preselection: the
  b-tag SF normalization needs the events before it. The processor accumulates the
  normalization sums per jet-multiplicity bin in `output['btag_calib']` (no per-event
  columns), then drops the events failing `btag_mask` before the expensive part
  (ZH candidate variables, control variables, SPANet). `btag_norm.py` reads these sums;
  older outputs with a `btag_calib` column category still work.
* For JES shape variations that shift the AK4 jets (e.g. `AK4AK8_JES_AbsoluteStatUp`) `btag_sf` is the JES-varied BTV
  shape SF (AK8-only variations keep the central SF) (`up_jes*`/`down_jes*`, c jets keep the central SF), and `btag_norm.py` derives the
  normalization separately for every shape variation (`shape_variations` in the JSON).
* Nominal MC weight (`outvars.nominal_weight_factors`) includes `l1prefire_sf` (UL NanoAOD
  `L1PreFiringWeight`, ECAL + muon prefiring) for all years; `l1prefire_<year>` is a datacard shape systematic.
* The 2018 HEM15/16 veto is in the preselection of every group (no effect on other eras).
* hdamp (ME-PS matching): DCTR weights `dctr_hdamp_up/down` (`inference_common.DCTR_HDAMP`, `../common/dctr.py`),
  computed in every nominal MC run (`PC_DCTR=0` off) for two model sets: 5FS ttbar (TTTo*, 13 TeV TOP MLReweighting
  models) and 4FS ttbb (TTbb*, the colleague's 4FS classifiers: t, tbar, LHE b, bbar, extra parton). Models in
  `params/dctr/` (not in git). `outputToPkl.py` normalizes them per dataset to the inclusive cross section
  (`dctr_sums`); `makeDatacard.py` makes the shape nuisances `hdamp` (TTBar) and `hdamp_ttbb` (tt_B), correlated
  across years.
* JECs: the recommended JECs are reapplied to data and MC jets (`params/jets_calibration.yaml`,
  `apply_jec_Data`), as JME requires.
* All MET used (selection, SPANet inputs, `MET_pt`/`MET_phi` columns) is the type-1 PF `MET`,
  recomputed from `RawMET` with the same corrected AK4 jets (`Jet`, `CorrT1METJet`) and the L1 of the
  same payload, for every jet variation, by `../common/met_calibration.py` (replaces pocket-coffea's
  `METCalibrator`, which uses no L1 for CHS jets and returns raw MET in data). Jets only: the lepton
  corrections (Rochester, electron scale) are not propagated to the MET (JERC type-1 recipe, 2026-12-17).
* Fatjet mass: every fatjet mass is the ParticleNet regressed mass, as-is in data and in the nominal
  MC (JMAR: no dedicated JMS/JMR correction for DNN-regressed masses; JMS 2% / JMR 3% as the `JMSJMR`
  variations, `../common/fatjet_mass_variations.py`) (`custom_scale_factors.set_fatjet_mass`): `FatJet.mass` and `FatJet.particleNet_mass` both
  carry it, so the FatJetGood mass window, `ZH_M`, the fatjet mass columns, the ZH candidate
  4-vector and the Xbb SF binning all use the same value.
* Triggers (`custom_cut_functions.hlt_selection`): MC uses the OR of the e/gamma and muon paths;
  data uses the paths of its primary dataset, with SingleMuon events removed from the e/gamma
  dataset, so no data event is counted twice.
* Correction files, efficiency maps and ONNX sessions are cached per dask worker.
* The JMR smearing is seeded per chunk, so it is reproducible. JMR is one-sided (smearing cannot
  narrow the resolution): the cards read JMRUp only (10% smearing), take Up = nominal + f (JMRUp - nominal)
  (`makeDatacard.JET_TEMPLATE_FRACTION`, f = 0.3: the study's "0.3 of 10%") and build Down mirrored
  (2 x nominal - Up) or as the nominal (`makeDatacard.ONE_SIDED_JET_DOWN`). Both need no reprocessing to change.

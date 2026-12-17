# Shared pocket-coffea tools

Analysis-independent pieces used by the analyses in `configs/` (requires the latest
pocket-coffea, 0.9.x with the calibrator system).

| File | What |
|---|---|
| `executors_pbs.py` | pocket-coffea executor for PBS Pro: one batch job per chunk of files, each running the futures executor on all cores of its node inside apptainer |
| `pbs_tools.py` | job array + per-dataset merge submission, status, resubmission, VOMS proxy refresh (stdlib only, runs on the host; PyYAML only to derive the dataset groups of dirs prepared before the per-dataset merge) |
| `merge_group.py` | one per-dataset merge (`merge-outputs -jc` on the dataset's jobs), run by the merge array inside the image |
| `run_options_pbs.yaml` | template run options (queue, cores, memory, image, binds, splitting) |
| `met_calibration.py` | type-1 PF MET for Run 2 UL, consistent in data and MC (replaces pocket-coffea's `METCalibrator`) |
| `fatjet_mass_variations.py` | JMS/JMR of the DNN-regressed fatjet mass (JMAR: no nominal correction; JMSUp/Down mass x 1.02 / 0.98, JMRUp 10% Gaussian smearing of every jet = the JMAR study's template, scaled in the cards by `makeDatacard.JET_TEMPLATE_FRACTION` (0.3 of 10%); no JMRDown: the cards mirror Up or use the nominal, `makeDatacard.ONE_SIDED_JET_DOWN`), the `JMSJMR` calibrator that declares them, per-chunk RNG |
| `datamc.py` | Data/MC comparison and SPANet score plots of both runs (`DataVsMC.ipynb` is a thin wrapper): MC read with the run's `outputToPkl.read_samples`, weight / processes / nuisances of the run's datacards (shape + lnN, years combined with the cards' correlations), every file read once for all years and Xbb selections, in parallel, cached in `<run>/datamc_cache/`. Xbb selections `none`, a WP (`LP`, pass: >= WP as the cards) and `fail<WP>` (`failLP`: no good AK8 jet passes the WP; not blinded for the fit WP); `plot_passfail` / `PLOTS=passfail`: tt+bb and tt+LF/C shapes pass vs fail (`PassFail_<target>_XbbLP.pdf`), composition table in `report` |
| `an_tables.py` | numbers of the AN tables as LaTeX rows (`TABLES.md`, written and printed by `make_an_plots.py`): trigger alpha / uncertainty ranges / eta symmetry (from the TrigEff `AN_numbers_*.json`), bins per channel, Xbb WPs, ttX cross-section uncertainty |
| `an_figures.py` | registry of the analysis-note figures: per AN file the producer commands, inputs and stage (`AN_SETTINGS`: model, years, two-step cut, card flags per run) |
| `make_an_plots.py` | makes the AN figures from the registry into one tree with the AN's `figures/` layout, plus `MANIFEST.md` (command, inputs, model, git commit per file); see "Analysis-note figures" below |
| `run_notebook.py` | runs a notebook's code cells headless (no Jupyter): `--tags` (cell tags, e.g. TrigEff `ele` / `mu`), `--set KEY=VALUE` (notebook parameters) |
| `nb_params.py` | `param("NAME", default)`: notebook parameter from the environment variable `NB_NAME`, else the default written in the notebook |
| `plot_templates.py` | pre-fit datacard templates; `--merge` puts several cards (e.g. the SR and CR of the two-step cards) side by side in one figure; `--com` sets the lumi rounding (`LUMI_DIGITS`: 13 TeV 0.1 fb-1, 13.6 TeV whole fb-1) |
| `minor_process_check.py` | is a process left out of the cards negligible? its yield vs the card background and the signal per datacard bin (default or two-step `--ttlf-cut` regions), from the pickles; run from `configs/Run2` or `configs/Run3` (`--process QCD`, `VV`) |
| `signal_match_check.py` | is the low-score SPANet signal unmatched? gen-level composition of the ttZ / ttH templates (Z/H -> bb with 2 / 1 / 0 b quarks in the candidate jet, lepton or jet not matched, Z/H not -> bb) per datacard bin, from the pickles; run from `configs/Run2` or `configs/Run3` (`--ttlf-cut 0.2`, `--per-year`) |
| `sum_datacards.py` | sums per-year cards into one card + shape file (integrated Run 2 fit) |
| `merge_eft_scaling.py` | merges the EFT scaling JSONs of several runs for a combined card, renaming the channels to the combineCards labels (`JSON:{region}13_{channel}`); `--card` checks every entry against the card |
| `plot_spanet_loss.py` | training and validation loss per epoch (total loss as the mean of the terms, classification loss) from a SPANet TensorBoard log (`version_N`); run in the SPANet environment |

## Analysis-note figures (`make_an_plots.py`)

One command makes every AN figure that a script can make, into `an_figures/` at the repository root
(the AN's `figures/` layout; untracked), from the analysis directory's pickles, edges and cards:
```bash
cd configs/Run2
python3 ../common/make_an_plots.py --list          # per figure: ok / stale / missing / inputs?
python3 ../common/make_an_plots.py                 # all but the combine stage (in the analysis environment)
python3 ../common/make_an_plots.py --only templates --dry-run
python3 ../common/make_an_plots.py --tables        # only rewrite and print TABLES.md
rsync -av --exclude .work --exclude numbers --exclude '*.md' --exclude MANIFEST.json ../../an_figures/ <AN checkout>/figures/
```
What the AN shows is set in `an_figures.AN_SETTINGS` (model, years, two-step cut, datacard flags, notebook
inputs); the AN file names do not contain the model (it is in `an_figures/MANIFEST.md`). New figure: one
`Figure` entry in `an_figures.FIGURES`. Stages:
- `analysis`: plot scripts on pickles, edges and cards (Z/H mass, SPANet edges, templates, ROC/score).
- `notebook`: `DataVsMC.ipynb` (Data/MC appendix per year and summed over the run, and the MC-only SPANet scores; both
  runs through `datamc.py`, one notebook run per analysis run) and `TrigEff.ipynb`
  (trigger efficiencies and SFs; Run 2 per era, 2016 PreVFP / PostVFP separate, as the SFs) of Run 2 and Run 3, run by `run_notebook.py` with their `NB_*` parameters
  (era, Xbb selection, plots, output directory, input directory). TrigEff runs with `WRITE_SF=0`: plots only,
  the trigger SF files read by the analysis are not rewritten. Interactively the notebooks behave as before
  (the defaults are the values written in them). The Run 2 Data/MC pages leave out the SPANet scores (blind).
- `combine`: fits and scans (on hold).

After every run `an_figures/TABLES.md` is rewritten and printed: LaTeX rows for `tab:trigsf_unc`,
`tab:etasym:ele`/`:mu` and the non-prompt fraction (from the `AN_numbers_<Lep>_<era>.json` that TrigEff writes next to
its plots, kept in `an_figures/numbers/<run>/`), `tab:nbins` (edges of the AN model + makeDatacard bins), `tab:xbb_wps`
and the ttX scale / PDF uncertainty (`process_norms_<year>.json`). Tables with missing inputs say what is missing.

Run 3 has the same figures (`--runs Run3`). Figures not in the AN yet are marked so in `--list` (label).

## Running an analysis on PBS

Prerequisites: a recent pocket-coffea config; the analysis' own modules live in its config
directory; input files readable from the compute nodes (under the apptainer binds).

1. Copy `run_options_pbs.yaml` into your config directory and adapt it (mainly
   `max-events-per-job`, `chunksize`, `mem-per-worker`).
2. VOMS proxy (inside the apptainer image if `voms-proxy-init` is not on the host):
   ```bash
   voms-proxy-init -voms cms -rfc --valid 168:0
   ```
3. Prepare the jobs, from your config directory inside the apptainer image:
   ```bash
   pocket-coffea run --cfg <config>.py -o <outputdir> --executor pbs \
       --executor-custom-setup ../common/executors_pbs.py -ro run_options_pbs.yaml
   ```
4. Submit and follow them from the host (where `qsub` is):
   ```bash
   python3 ../common/pbs_tools.py submit   <outputdir>
   python3 ../common/pbs_tools.py status   <outputdir>
   python3 ../common/pbs_tools.py resubmit <outputdir>     # failed jobs + the merges of their datasets
   python3 ../common/pbs_tools.py merge    <outputdir>     # merges whose output is missing (--all: every one)
   python3 ../common/pbs_tools.py nodes    <outputdir>...  # failed jobs per node + last error (bad node / CVMFS?)
   ```
   The merge runs per dataset (`merge-mode: dataset`, default): a PBS array, one `merge_group.py` per
   dataset, writing `<outputdir>/merged/<dataset>.coffea`, each a complete output of its dataset, so a
   merge needs the memory of one dataset (`merge-mem`). `merge-mode: all` gives the old single
   `<outputdir>/output_all.coffea`. `pbs_tools.merged_outputs(<outputdir>)` returns the files to read.
   Dirs prepared before the per-dataset merge have no dataset groups in `pbs_settings.json`: they are
   read from `jobs_config.yaml` (PyYAML) at the first merge, or run `pbs_tools.py groups <outputdir>`
   once inside the image. Job and merge logs are in `<outputdir>/job/logs/`.

What a resubmission picks up: jobs re-import the modules of the analysis directory and of
`configs/common` from disk, but the configuration (and modules registered with
`cloudpickle.register_pickle_by_value`) is frozen when the jobs are prepared. For changes there,
delete `<outputdir>` and prepare again.

## Type-1 MET (`met_calibration.py`)

JME recipe: undo the JECs stored in NanoAOD and reapply the recommended ones in data and MC, and
recompute the type-1 MET (and its JEC variations) from the same corrected AK4 jets; the type-1 MET
stored in NanoAOD must not be combined with jets corrected with a different payload, and only the
AK4 jets entering the type-1 MET are propagated (not AK8).

`METType1Calibrator` recomputes, for data and MC, nominal and every jet variation,
`MET = RawMET - sum[pT(L1L2L3[Res]) - pT(L1)] * (1 - muonSubtrFactor)` over `Jet` and `CorrT1METJet`
as corrected by the JetsCalibrator (corrected pT > 15 GeV, EM fraction < 0.9), with the L1 factor
from the same payload (MC tag, or the data tag of the run era). The lepton scale corrections
(Rochester, electron scale/smearing) and their variations are not propagated (`PROPAGATE_LEPTONS = False`,
2026-12-17: the JERC type-1 recipe propagates jets only; Run 3 sets `propagate_leptons: False` in
pocket-coffea's `METCalibrator`).
pocket-coffea's default `METCalibrator` instead uses an L1 factor of 1 (only right for PUPPI jets)
and returns the raw MET in data when `apply_data` is false.

Use it together with data JEC re-application (`jets_calibration.apply_jec_Data: True` for the
Run 2 eras, see `Run2/params/jets_calibration.yaml`), and pass the sequence to the Configurator:
```python
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "common"))
from met_calibration import CALIBRATORS
cfg = Configurator(..., calibrators=CALIBRATORS, ...)
```

## Notes for new analyses

* Data from several primary datasets: give each data sample a trigger requirement that removes
  the events already contained in the other datasets (see `hlt_selection` in
  `Run2/custom_cut_functions.py` for the single-lepton case), otherwise overlapping events are
  counted more than once.
* Per-sample (`bysample`) columns/weights/variations work with the PBS executor: each job's
  configuration is restricted to the samples it processes.

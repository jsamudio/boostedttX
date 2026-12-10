"""
Registry of the analysis-note figures, read by make_an_plots.py: for every figure of the AN, the files
it puts under the AN's figures/ directory, the commands that make them (run in configs/<run>) and the
inputs they need.

AN_SETTINGS fixes what the AN shows per run (SPANet model, years, two-step cut, datacard flags). The
AN file names do not contain the model: the model is recorded in MANIFEST.md, so a model change is a
change of AN_SETTINGS and a rerun, not an edit of the .tex files.

To add a figure: add a Figure to FIGURES. `outputs`, `commands` and `inputs` are functions of the
Context (settings of the run + the figure's scratch directory `work`). Commands write into ctx.work;
make_an_plots.py copies the listed outputs to their AN paths.

Stages: 'analysis' (scripts on pickles, edges and cards), 'notebook' (DataVsMC and TrigEff, run headless
by run_notebook.py with NB_* parameters; TrigEff with WRITE_SF=0, so the trigger SF files the analysis
reads are not touched), 'combine' (fits and scans in the combine environment; step 3).
An input may be a path, a glob, or a list of alternatives (the first that exists is used).
"""
import os
from dataclasses import dataclass
from typing import Callable, Optional

AN_SETTINGS = {
    "Run2": {
        "model": "refactor_noOverlap_MultiWP",   # SPANet model of the AN (spanet_models.py)
        "years": ["2016", "2017", "2018"],
        "ttlf_cut": 0.2,                          # two-step categorization (None: single region)
        # datacards of makeDatacard.py --eft-ttbb --ttlf-cut C --ttlf-cr: <prefix><ttlf tag>SR_<year>.txt
        "card_prefix": "datacards/datacard_nominal_disc_{model}_eftTTB_",
        "era_label": "Run 2",                     # label of the years together (edges plot)
        "file_label": "Run2",                     # suffix of the AN file names
        "com": 13,
        "lumi_label": "138",                      # fb-1, luminosity label of the summed-years figures
        # notebooks
        "coffea_dir": "outputs/nominal",          # DataVsMC: run_pipeline.py layout <dir>/<group>/merged/*.coffea
        "datamc_xbb": ["none", "LP", "failLP"],   # Data/MC appendix: Xbb selections (one notebook run, NB_XBB_WPS);
                                                  # failLP: candidate below LP (reviewer request), + pass/fail plots
        "datamc_targets": ["2016", "2017", "2018", "Run2"],   # per year and the summed Run 2
        "scores_xbb": "LP",                       # SPANet score plots (MC only) from this selection
        "trigeff_dir": "outputs/trigeff/{year}/nominal/trigeff_{lepton}",   # TrigEff COFFEA_DIR per era
        # trigger SFs are derived and applied per era (ele/muon_trig_sf_<era>.json.gz): one row per era
        "trigger_eras": ["2016_PreVFP", "2016_PostVFP", "2017", "2018"],
    },
    "Run3": {
        "model": "run3_refactor",
        "years": ["2024"],
        "ttlf_cut": 0.2,
        "card_prefix": "datacards/datacard_nominal_disc_{model}_eftTTB_",
        "era_label": "2024",
        "file_label": "2024",
        "com": 13.6,
        "lumi_label": "110",                      # whole fb-1 on every 2024 figure
        "coffea_dir": "outputs/nominal",
        "datamc_xbb": ["none", "LP", "failLP"],   # no cut, the loose WP (analysis_years.XBB_WP_DICT, = training cut), fail
        "datamc_targets": ["2024"],
        "scores_xbb": "LP",
        "datamc_channel": "all",
        "trigeff_dir": "outputs/nominal/trigeff_{lepton}",
    },
}

CONFIGS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COMMON = os.path.join(CONFIGS, "common")


@dataclass
class Context:
    run: str
    work: str                      # scratch directory of the figure (absolute)
    model: str
    years: list
    ttlf_cut: Optional[float]
    card_prefix: str
    era_label: str
    file_label: str
    com: float
    lumi: float                    # sum of the years' luminosities (analysis_years.LUMI_FB)
    pickle_dir: str                # analysis_years.PICKLE_DIR ('{year}' placeholder)
    python: str                    # interpreter of the commands
    settings: dict                 # all AN_SETTINGS of the run (notebook settings etc.)

    @property
    def run_dir(self):
        return os.path.join(CONFIGS, self.run)

    @property
    def ttlf_tag(self):
        return f"ttlf{self.ttlf_cut:g}".replace(".", "p") if self.ttlf_cut is not None else ""

    @property
    def edges(self):
        """SPANet bin edges of the cards (makeDatacard.py), relative to the run directory."""
        suffix = f"_{self.ttlf_tag}" if self.ttlf_cut is not None else ""
        return f"nn_edges_disc_{self.model}{suffix}.json"

    def card(self, year, region=""):
        """Datacard of a year; region 'SR' / 'CR' with the two-step cut."""
        tag = f"{self.ttlf_tag}{region}_" if self.ttlf_cut is not None else ""
        return f"{self.card_prefix.format(model=self.model)}{tag}{year}.txt"

    def pickles(self):
        return [self.pickle_dir.format(year=y) for y in self.years]

    @property
    def lumi_label(self):
        """Luminosity label [fb-1] of the years together (AN_SETTINGS lumi_label, else 3 digits)."""
        return self.settings.get("lumi_label") or f"{self.lumi:.3g}"

    @property
    def trigger_eras(self):
        """Eras of the trigger figures (AN_SETTINGS trigger_eras, else the years)."""
        return list(self.settings.get("trigger_eras") or self.years)

    def w(self, name):
        return os.path.join(self.work, name)

    def notebook(self, name, *settings, tags=None):
        """Command running a notebook of the run directory headless (run_notebook.py), NB_<KEY>=VALUE."""
        cmd = [self.python, os.path.join(COMMON, "run_notebook.py"), name]
        if tags:
            cmd += ["--tags", *tags]
        return cmd + ["--set", *settings]


def coffea_inputs(directory):
    """Merged pocket-coffea outputs of a run_pipeline.py output directory (per-dataset or output_all)."""
    return [os.path.join(directory, "*", "merged", "*.coffea"), os.path.join(directory, "*", "output_all.coffea")]


def trigeff_inputs(directory):
    return [os.path.join(directory, "merged", "*.coffea"), os.path.join(directory, "*.coffea")]


def xbb_tag(xbb):
    """Output tag of the DataVsMC notebooks: NoXbb, XbbLP, Xbb0p5, XbbFailLP (as datamc.xbb_tag)."""
    if xbb in (None, "none"):
        return "NoXbb"
    if xbb.startswith("fail"):
        return f"XbbFail{xbb[4:]}".replace(".", "p")
    return f"Xbb{xbb}".replace(".", "p")


def _passfail_wps(xbbs):
    """Working points of the Data/MC selections that have their fail selection too (pass / fail plots)."""
    return [x for x in xbbs if f"fail{x}" in xbbs]


@dataclass
class Figure:
    key: str                                   # name for --only
    label: str                                 # \label of the AN figure
    run: str
    stage: str                                 # analysis | notebook | combine
    outputs: Callable[[Context], dict]         # {AN path under figures/: file written in ctx.work}
    commands: Callable[[Context], list]        # [[argv], ...], run in configs/<run>
    inputs: Callable[[Context], list]          # files / directories (relative to configs/<run>)
    note: str = ""
    # numbers for the AN tables: {path under <out>/numbers/: file written in ctx.work} (an_tables.py)
    numbers: Optional[Callable[[Context], dict]] = None


# ---------------------------------------------------------------- analysis stage
def _zh_mass_outputs(c):
    stem = f"zh_mass_{c.model}_{c.ttlf_tag}SR" if c.ttlf_cut is not None else f"zh_mass_{c.model}"
    return {f"mass/zh_mass_top2_Zhpt{i}_{c.file_label}.pdf": f"{stem}_top2_Zhpt{i}.pdf" for i in (1, 2, 3)}


def _zh_mass_commands(c):
    cmd = [c.python, "plot_zh_mass.py", "--model", c.model, "--years", *c.years, "--edges", c.edges,
           "--com", f"{c.com:g}", "-o", c.work]
    if c.ttlf_cut is not None:
        cmd += ["--ttlf-cut", f"{c.ttlf_cut:g}"]
    return [cmd]


def _edges_commands(c):
    title = ("SPANet bin edges, signal-enriched region" if c.ttlf_cut is not None
             else "Analysis quantile-defined SPANet bins")
    return [[c.python, "plot_nn_edges.py", c.edges, "--collapse", c.era_label, "--title", title,
             "--com", f"{c.com:g}", "-o", c.w("nn_edges.pdf")]]


def _template_cards(c):
    regions = ["SR", "CR"] if c.ttlf_cut is not None else [""]
    return {r: [c.card(y, r) for y in c.years] for r in regions}


def _templates_commands(c):
    """Per region: the years' cards summed (sum_datacards.py; a single year is used as is), then one
    figure of all regions side by side, MC statistical uncertainty only (as the AN caption)."""
    commands, summed = [], []
    for region, cards in _template_cards(c).items():
        if len(cards) == 1:
            summed.append(cards[0])
            continue
        out = c.w(f"{region or 'all'}_{c.file_label}")
        commands.append([c.python, os.path.join(COMMON, "sum_datacards.py"), *cards, "-o", out])
        summed.append(out + ".txt")
    cmd = [c.python, os.path.join(COMMON, "plot_templates.py"), *summed, "--merge",
           "--lumi", c.lumi_label, "--com", f"{c.com:g}", "--stat-only", "--out", c.w("templates.pdf")]
    if c.ttlf_cut is not None:
        cmd += ["--edges", c.edges, "-", "--region-labels", "Signal-enriched region",
                "$t\\bar{t}$+LF/C-\nenriched region"]
    else:
        cmd += ["--edges", c.edges]
    commands.append(cmd)
    return commands


def _performance_outputs(c):
    """plot_spanet_roc.py names: <name>_<model>_<year>, all years together <name>_<model>_<run>."""
    tag = c.years[0] if len(c.years) == 1 else c.run
    return {f"spanet/roc_{c.file_label}.pdf": f"roc_{c.model}_{tag}.pdf",
            f"spanet/score_{c.file_label}.pdf": f"score_{c.model}_{tag}.pdf"}


def _not_in_an(run):
    return " (Run 3: not in the AN yet)" if run == "Run3" else ""


FIGURES = [
    *[Figure(
        key="zh_mass", label="fig:zh_mass" + _not_in_an(run), run=run, stage="analysis",
        outputs=_zh_mass_outputs,
        commands=_zh_mass_commands,
        inputs=lambda c: [c.edges, *c.pickles()],
        note="Z/H mass in the two highest SPANet bins of the signal-enriched region, per pT channel") for run in ("Run2", "Run3")],
    *[Figure(
        key="nn_edges", label="fig:spanet_bin_edges" + _not_in_an(run),
        run=run, stage="analysis",
        outputs=lambda c: {f"spanet/nn_edges_{c.file_label}.pdf": "nn_edges.pdf"},
        commands=_edges_commands,
        inputs=lambda c: [c.edges],
        note="SPANet bin edges of the signal-enriched region (common binning: drawn once)") for run in ("Run2", "Run3")],
    *[Figure(
        key="templates", label="fig:templates" + _not_in_an(run),
        run=run, stage="analysis",
        outputs=lambda c: {f"templates/templates_{c.file_label}.pdf": "templates.pdf"},
        commands=_templates_commands,
        inputs=lambda c: [c.edges, *(card for cards in _template_cards(c).values() for card in cards)],
        note="pre-fit templates of both regions (several years: summed with sum_datacards.py)") for run in ("Run2", "Run3")],
    *[Figure(
        key="spanet_performance", label="fig:spanet_performance" + _not_in_an(run), run=run, stage="analysis",
        outputs=_performance_outputs,
        commands=lambda c: [[c.python, "plot_spanet_roc.py", "--model", c.model, "--years", *c.years,
                             "--com", f"{c.com:g}", "--outdir", c.work]],
        inputs=lambda c: c.pickles(),
        note="ROC curves and score shapes, all years together, datacard selection") for run in ("Run2", "Run3")],
]


# ---------------------------------------------------------------- notebook stage
def _trigger_figure(run, lepton, Lep):
    def directory(c, year):
        return c.settings["trigeff_dir"].format(year=year, lepton=lepton)

    def outputs(c):
        out = {}
        for y in c.trigger_eras:
            out[f"trigger/MC_{Lep}_Eff_{y}.pdf"] = f"MC_{Lep}_Eff_{y}.pdf"
            out[f"trigger/Data_{Lep}_Eff_{y}.pdf"] = f"Data_{Lep}_Eff_{y}.pdf"
            out[f"trigger/{Lep}_Sf_{y}.pdf"] = f"{Lep}_SF_{y}.pdf"       # the AN spells it _Sf
        return out

    return Figure(
        key=f"trigger_{lepton}", run=run, stage="notebook", outputs=outputs,
        label=f"fig:trigger:{lepton}eff{{mc,data}}, fig:trigger:{lepton}sf" + _not_in_an(run),
        commands=lambda c: [c.notebook("TrigEff.ipynb", f"YEAR={y}", f"COFFEA_DIR={directory(c, y)}",
                                       f"PLOT_DIR={c.work}", "WRITE_SF=0", tags=[lepton]) for y in c.trigger_eras],
        inputs=lambda c: [trigeff_inputs(directory(c, y)) for y in c.trigger_eras],
        note=f"{Lep} trigger efficiencies (data, MC) and SFs per era (TrigEff.ipynb, plots only)",
        numbers=lambda c: {f"{c.run}/AN_numbers_{Lep}_{y}.json": f"AN_numbers_{Lep}_{y}.json" for y in c.trigger_eras})


def _datamc_figure(run):
    """One DataVsMC.ipynb run per analysis run (common/datamc.py): every output file read once for all targets
    (years, summed run) and Xbb selections; the SPANet scores (MC only) of every target from scores_xbb."""
    def stem(c, target, x):
        channel = c.settings.get("datamc_channel")
        return "_".join([target] + ([channel] if channel else []) + [xbb_tag(x)])

    def outputs(c):
        out = {}
        for t in c.settings["datamc_targets"]:
            for x in c.settings["datamc_xbb"]:
                out[f"baseline/Data_MC_WeightSys_{stem(c, t, x)}.pdf"] = f"Data_MC_WeightSys_{stem(c, t, x)}.pdf"
            if c.settings.get("scores_xbb"):
                x = c.settings["scores_xbb"]
                out[f"spanet/SPANet_scores_{stem(c, t, x)}.pdf"] = f"SPANet_scores_{stem(c, t, x)}.pdf"
            for x in _passfail_wps(c.settings["datamc_xbb"]):
                out[f"baseline/PassFail_{stem(c, t, x)}.pdf"] = f"PassFail_{stem(c, t, x)}.pdf"
        return out

    def commands(c):
        plots = (["datamc"] + (["scores"] if c.settings.get("scores_xbb") else [])
                 + (["passfail"] if _passfail_wps(c.settings["datamc_xbb"]) else []))
        settings = [f"TARGET_ERAS={','.join(c.settings['datamc_targets'])}",
                    f"XBB_WPS={','.join(c.settings['datamc_xbb'])}", f"PLOTS={','.join(plots)}",
                    f"SCORES_XBB={c.settings.get('scores_xbb') or 'LP'}", f"PLOT_DIR={c.work}",
                    f"COFFEA_DIR={c.settings['coffea_dir']}", f"SPANET_MODEL={c.model}", "SHOW_DATA=1"]
        if c.settings.get("datamc_channel"):
            settings += [f"CHANNEL={c.settings['datamc_channel']}"]
        return [c.notebook("DataVsMC.ipynb", *settings)]

    def inputs(c):
        years = sorted({y for t in c.settings["datamc_targets"] for y in (c.years if t == run else [t])})
        extra = ["btag_norm.json"] if run == "Run2" else []
        return [coffea_inputs(c.settings["coffea_dir"])] + extra + [f"process_norms/process_norms_{y}.json"
                                                                    for y in years]

    labels = "fig:datamc:*, fig:spanet_scores_years" + _not_in_an(run)
    return Figure(key="datamc", label=labels, run=run, stage="notebook", outputs=outputs,
                  commands=commands, inputs=inputs,
                  note="Data/MC appendix (per year and summed; pass, fail), pass/fail tt+bb and tt+LF/C shapes, and SPANet "
                       "scores, MC only (DataVsMC.ipynb, datamc.py)")


FIGURES += [
    _trigger_figure("Run2", "ele", "Ele"),
    _trigger_figure("Run2", "mu", "Mu"),
    _trigger_figure("Run3", "ele", "Ele"),
    _trigger_figure("Run3", "mu", "Mu"),
    _datamc_figure("Run2"),
    _datamc_figure("Run3"),
]

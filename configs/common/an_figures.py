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

Stages: 'analysis' (scripts on pickles, edges and cards), 'notebook' (DataVsMC, TrigEff; step 2),
'combine' (fits and scans in the combine environment; step 3).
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

    def w(self, name):
        return os.path.join(self.work, name)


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


# ---------------------------------------------------------------- Run 2, analysis stage
def _zh_mass_outputs(c):
    stem = f"zh_mass_{c.model}_{c.ttlf_tag}SR" if c.ttlf_cut is not None else f"zh_mass_{c.model}"
    return {f"mass/zh_mass_top2_Zhpt{i}_{c.file_label}.pdf": f"{stem}_top2_Zhpt{i}.pdf" for i in (1, 2, 3)}


def _zh_mass_commands(c):
    cmd = [c.python, "plot_zh_mass.py", "--model", c.model, "--years", *c.years, "--edges", c.edges, "-o", c.work]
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
           "--lumi", f"{c.lumi:.3g}", "--com", f"{c.com:g}", "--stat-only", "--out", c.w("templates.pdf")]
    if c.ttlf_cut is not None:
        cmd += ["--edges", c.edges, "-", "--region-labels", "Signal-enriched region",
                "$t\\bar{t}$+LF/C-\nenriched region"]
    else:
        cmd += ["--edges", c.edges]
    commands.append(cmd)
    return commands


FIGURES = [
    Figure(
        key="zh_mass", label="fig:zh_mass", run="Run2", stage="analysis",
        outputs=_zh_mass_outputs,
        commands=_zh_mass_commands,
        inputs=lambda c: [c.edges, *c.pickles()],
        note="Z/H mass in the two highest SPANet bins of the signal-enriched region, per pT channel"),
    Figure(
        key="nn_edges", label="fig:spanet_bin_edges", run="Run2", stage="analysis",
        outputs=lambda c: {f"spanet/nn_edges_{c.file_label}.pdf": "nn_edges.pdf"},
        commands=_edges_commands,
        inputs=lambda c: [c.edges],
        note="SPANet bin edges of the signal-enriched region (common binning: drawn once)"),
    Figure(
        key="templates", label="fig:templates", run="Run2", stage="analysis",
        outputs=lambda c: {f"templates/templates_{c.file_label}.pdf": "templates.pdf"},
        commands=_templates_commands,
        inputs=lambda c: [c.edges, *(card for cards in _template_cards(c).values() for card in cards)],
        note="pre-fit templates of both regions, years summed (sum_datacards.py)"),
    Figure(
        key="spanet_performance", label="fig:spanet_performance", run="Run2", stage="analysis",
        outputs=lambda c: {f"spanet/roc_{c.file_label}.pdf": f"roc_{c.model}_Run2.pdf",
                           f"spanet/score_{c.file_label}.pdf": f"score_{c.model}_Run2.pdf"},
        commands=lambda c: [[c.python, "plot_spanet_roc.py", "--model", c.model, "--years", *c.years,
                             "--outdir", c.work]],
        inputs=lambda c: c.pickles(),
        note="ROC curves and score shapes, all years together, datacard selection"),
]

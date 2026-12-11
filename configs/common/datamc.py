#!/usr/bin/env python3
"""
Data/MC comparison of the baseline selection (AN App. C) and the SPANet score distributions, shared by
configs/Run2/DataVsMC.ipynb and configs/Run3/DataVsMC.ipynb so that both runs are treated the same way.
Used from the run directory (the notebooks' working directory): the run's own outputToPkl, makeDatacard,
datacard_shapes, analysis_years, samples and pdf_uncertainty are imported from there.

MC as in the datacards:
  * events read with outputToPkl.OutputToPkl.read_samples (the pickling reader): per-dataset normalization
    (get_norm: lumi x xsec / sum sign(genWeight), tH SM reweighting, Run 3 4FS ttbb reference scale), the
    Run 2 b-tag shape SF normalization, samples.DROPPED_DATASETS, the processor's process labels
    (outputToPkl.RELABEL; TTZToQQ Z->bb = old_ttZbb, not used); event weight datacard_shapes.getZhbbWeight;
  * processes: ttZ, ttH and makeDatacard.BACKGROUNDS (QCD / VV only with INCLUDE: not in the cards);
    tt+B scaled by TTB_SCALE (1.318, baseline plots only: the fit floats it), with a ratio-panel envelope
    of the tt+B factor over TTB_K_RANGE;
  * uncertainty band = MC statistical (+) every nuisance of the cards that does not need the separately
    processed jet variations (not used by the cards either, USE_JET_VARIATIONS = False): the weight-based
    shape nuisances (per-year and correlated lepton / pileup / Xbb / jet PU ID / prefiring SFs, b tagging per
    source, top pT, ISR/FSR, muR/muF with the process norms, tt+2b / tt+C, PDF and alpha_s) and the lnN rate
    uncertainties (luminosity, lepton phase space, cross sections, ttX, V+jets, UE, hdamp). Per nuisance the
    processes are added linearly and the larger of the up/down shifts is taken; the nuisances are added in
    quadrature. Several years together (e.g. Run 2): a nuisance correlated across years (one name in the
    cards) is added linearly over the years, a per-year one in quadrature. The floating tt+B normalization
    is not in the band (envelope instead). Theory weights are clipped per dataset (the cards: per process
    and year).

Speed: every output file is read once for all selections (Xbb) and targets (years and the whole run), in
parallel (n_workers processes); histograms are filled from bin indices with np.bincount; the filled
histograms are cached (<run dir>/datamc_cache/<run>.pkl) and reused while no input or code changed.

    S = datamc.setup("Run2", coffea_dir="outputs/nominal", targets=["2016", "2017", "2018", "Run2"],
                     xbb_wps=["none", "LP"], plot_dir="plots", spanet_model="refactor_noOverlap_MultiWP")
    H = datamc.fill(S)
    datamc.report(S, H)
    datamc.plot_datamc(S, H, "Run2", "LP")       # Data_MC_WeightSys_Run2_XbbLP.pdf
    datamc.plot_scores(S, H, "Run2", "LP")       # SPANet_scores_Run2_XbbLP.pdf (MC only while blind)

Fail region (reviewer request, App. C): the selection 'fail<WP>' (e.g. 'failLP') is the baseline with the Z/H
candidate below the working point. The candidate is the good AK8 jet with the highest XbbVsQCD score, so this
is "no good AK8 jet passes the WP". Pass ('LP') and fail ('failLP') split the 'none' selection exactly
(pass >= WP as the datacards, fail < WP). The fail region of the fit WP (FIT_WP, loose) is orthogonal to the
fit and is not blinded. With both 'LP' and 'failLP' in xbb_wps:
    datamc.plot_datamc(S, H, "Run2", "failLP")   # Data_MC_WeightSys_Run2_XbbFailLP.pdf (data vs MC in the fail region)
    datamc.plot_passfail(S, H, "Run2", "LP")     # PassFail_Run2_XbbLP.pdf: tt+bb and tt+LF/C shapes, pass vs fail
and report() prints the process composition of the pass and fail selections.
"""
import collections
import hashlib
import inspect
import json
import multiprocessing as mp
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

import numpy as np

COMMON = os.path.dirname(os.path.abspath(__file__))
SIGNALS = ['ttZ', 'ttH']
DATA = 'data_obs'
# Signals are filled per generator-level Z/H pT bin as in the datacards (makeDatacard.process_sig: genZHpt edges
# 200, 300, 450 -> ttH0..ttH3, ttZ0..ttZ3), so that the process norms, PDF envelopes and lnN of each bin are those
# of the cards; they are summed per signal for drawing.
GEN_PT_EDGES = [200, 300, 450]
SIGNAL_BINS = [f'{s}{i}' for s in SIGNALS for i in range(len(GEN_PT_EDGES) + 1)]


def base_process(proc):
    """'ttH2' -> 'ttH' (a signal gen-pT bin -> its signal); other processes unchanged."""
    return proc[:-1] if proc[:-1] in SIGNALS and proc[-1].isdigit() else proc


def _applies(procs, proc):
    """Whether a nuisance with these processes ('ALL', or names: a signal name covers all its gen-pT bins)
    applies to a filled process."""
    return procs == 'ALL' or proc in procs or base_process(proc) in procs

# ---------------------------------------------------------------- variables, pages, labels
# One PDF page per entry (3 x 3 grid), the same in both runs
PAGES = [
    ['nPV', 'MET_pt', 'MET_phi', 'lep_pt', 'ele_pt', 'muon_pt', 'lep_eta', 'ele_eta', 'muon_eta'],
    ['n_ak4', 'n_bjet', 'n_ak8', 'jet1_pt', 'jet2_pt', 'bjet1_pt', 'jet1_eta', 'jet2_eta', 'bjet1_eta'],
    ['jet1_btag', 'jet2_btag', 'bjet1_btag', 'fatjet1_pt', 'fatjet1_eta', 'fatjet1_mass', 'ZH_pt', 'ZH_M',
     'ZH_bbvLscore'],
]
EXTRA_VARS = ['nPVGood']                       # pileup plot only
# Pass / fail comparison (plot_passfail): shapes of these processes in these variables (one 3 x 3 page)
PASSFAIL_PROCS = ['tt_B', 'TTBar']
PASSFAIL_VARS = ['ZH_M', 'ZH_pt', 'fatjet1_mass', 'fatjet1_pt', 'n_ak4', 'n_bjet', 'jet1_btag', 'bjet1_btag',
                 'MET_pt']
CUT_VARS = ['ZH_bbvLscore', 'ZH_M', 'ZH_pt', 'n_b_outZH', 'n_ak4jets', 'MET_pt', 'ele_pt', 'muon_pt']
BINNING = {
    'nPV': (40, 0, 80), 'nPVGood': (40, 0, 80),
    'MET_pt': (40, 0, 500), 'MET_phi': (30, -3.14, 3.14),
    'lep_pt': (40, 0, 500), 'ele_pt': (40, 0, 500), 'muon_pt': (40, 0, 500),
    'lep_eta': (30, -2.5, 2.5), 'ele_eta': (30, -2.5, 2.5), 'muon_eta': (30, -2.4, 2.4),
    'n_ak4': (15, 0, 15), 'n_bjet': (10, 0, 10), 'n_ak8': (5, 0, 5),
    'jet1_pt': (40, 0, 500), 'jet2_pt': (40, 0, 500), 'bjet1_pt': (40, 0, 500),
    'jet1_eta': (30, -2.5, 2.5), 'jet2_eta': (30, -2.5, 2.5), 'bjet1_eta': (30, -2.5, 2.5),
    'jet1_btag': (20, 0, 1), 'jet2_btag': (20, 0, 1), 'bjet1_btag': (20, 0, 1),
    'fatjet1_pt': (40, 200, 600), 'fatjet1_eta': (30, -2.5, 2.5), 'fatjet1_mass': (40, 0, 200),
    'ZH_pt': (40, 200, 600), 'ZH_M': (30, 50, 200), 'ZH_bbvLscore': (30, 0, 1),
}
SCORE_BINNING = (20, 0, 1)
BTAG_TAGGER = {'Run2': 'DeepJet', 'Run3': 'UParT'}
XBB_TAGGER = {'Run2': 'ParticleNet XbbVsQCD', 'Run3': 'GloParT XbbVsQCD'}
COM = {'Run2': 13, 'Run3': 13.6}


def axis_label(var, run):
    btag, xbb = BTAG_TAGGER[run], XBB_TAGGER[run]
    labels = {
        'nPV': 'Number of primary vertices', 'nPVGood': 'Number of good primary vertices',
        'MET_pt': r'$p_{T}^{miss}$ [GeV]', 'MET_phi': r'$\phi$ of $\vec{p}_{T}^{\,miss}$',
        'lep_pt': r'Lepton $p_{T}$ [GeV]', 'ele_pt': r'Electron $p_{T}$ [GeV]', 'muon_pt': r'Muon $p_{T}$ [GeV]',
        'lep_eta': r'Lepton $\eta$', 'ele_eta': r'Electron $\eta$', 'muon_eta': r'Muon $\eta$',
        'n_ak4': 'Number of AK4 jets', 'n_bjet': 'Number of b-tagged AK4 jets', 'n_ak8': 'Number of AK8 jets',
        'jet1_pt': r'Leading AK4 jet $p_{T}$ [GeV]', 'jet2_pt': r'Subleading AK4 jet $p_{T}$ [GeV]',
        'bjet1_pt': r'Leading b-tagged jet $p_{T}$ [GeV]',
        'jet1_eta': r'Leading AK4 jet $\eta$', 'jet2_eta': r'Subleading AK4 jet $\eta$',
        'bjet1_eta': r'Leading b-tagged jet $\eta$',
        'jet1_btag': f'Leading AK4 jet {btag} score', 'jet2_btag': f'Subleading AK4 jet {btag} score',
        'bjet1_btag': f'Leading b-tagged jet {btag} score',
        'fatjet1_pt': r'Leading AK8 jet $p_{T}$ [GeV]', 'fatjet1_eta': r'Leading AK8 jet $\eta$',
        'fatjet1_mass': 'Leading AK8 jet mass [GeV]',
        'ZH_pt': r'Z/H candidate $p_{T}$ [GeV]', 'ZH_M': 'Z/H candidate regressed mass [GeV]',
        'ZH_bbvLscore': f'Z/H candidate {xbb}',
    }
    if var.startswith('sig_score_'):
        return 'SPANet score'
    return labels.get(var, var)


COLORS = {'VJets': '#3f90da', 'QCD': '#ffa90e', 'tt_B': '#bd1f01', 'TTBar': '#94a4a2', 'SingleTop': '#e76300',
          'ttX': '#b9ac70', 'VV': '#717581', 'ttZ': '#832db6', 'ttH': '#a96b59'}
PROCESS_LABELS = {'VJets': 'V+jets', 'QCD': 'QCD', 'tt_B': r'$t\bar{t}+b\bar{b}$',
                  'TTBar': r'$t\bar{t}$+LF, $t\bar{t}+c\bar{c}$', 'SingleTop': 'Single top',
                  'ttX': r'$t\bar{t}W$, $t\bar{t}t\bar{t}$, tHW, tHq, tZq', 'VV': 'VV',
                  'ttZ': r'$t\bar{t}Z$', 'ttH': r'$t\bar{t}H$', DATA: 'Data'}
SIGNAL_TRUTH_FLAG = {'ttH': 'Hbb', 'ttZ': 'Zbb'}


# ---------------------------------------------------------------- setup
@dataclass
class ShapeNuisance:
    name: str                  # card name, '{y}' = per year (uncorrelated across years)
    procs: list
    up: str
    down: str
    nominal: str = None        # divided out (ratio); None = standalone factor (theory weights)
    norm: bool = False         # x process norm of the column (makeDatacard.norm_factor)
    symmetrize: bool = False   # Down = mirror of Up (top pT)


@dataclass
class Setup:
    run: str
    coffea_dir: str
    targets: list
    xbb_wps: list
    plot_dir: str
    spanet_model: str
    channel: str
    show_data: bool
    scores_show_data: bool
    ttb_scale: float
    ttb_k_range: tuple
    include_pdf: bool
    n_workers: int
    use_cache: bool
    cache_dir: str
    ratio_range: tuple
    blind: dict
    mc_processes: list         # drawn: backgrounds, ttZ, ttH
    fill_processes: list       # filled: backgrounds, ttZ0..3, ttH0..3
    groups: list
    eras: list                 # eras of all targets
    target_eras: dict          # target -> eras
    lumi_fb: dict
    era_to_year: dict
    xbb_wp_dict: dict
    shape_nuisances: list
    lnn: list                  # (name, {proc: value spec}) evaluated per year in _lnn_factors
    extra: dict = field(default_factory=dict)   # run modules (not pickled to the workers' cache key)

    @property
    def plot_vars(self):
        return [v for page in PAGES for v in page]

    @property
    def score_var(self):
        return f'sig_score_{self.spanet_model}' if self.spanet_model else None

    def hist_vars(self, data=False):
        out = self.plot_vars + EXTRA_VARS
        if self.score_var and (not data or self.scores_show_data):
            out.append(self.score_var)
        return out


_S = None          # the setup, inherited by the worker processes (fork)


def _run_modules(run, btag_norm, th_as_is):
    """The run's own modules, imported from the working directory (configs/<run>)."""
    sys.path.insert(0, os.getcwd())
    sys.path.insert(0, COMMON)
    import analysis_years
    import datacard_shapes
    import makeDatacard
    import outputToPkl
    import pdf_uncertainty
    import pbs_tools
    import samples
    params = inspect.signature(outputToPkl.OutputToPkl.__init__).parameters
    kwargs = {}
    if 'btag_norm' in params:
        if btag_norm and not os.path.exists(btag_norm):
            raise FileNotFoundError(f"{btag_norm} not found: run run_pipeline.py btagnorm (b-tag SF normalization)")
        kwargs['btag_norm'] = btag_norm
    if 'th_as_is' in params:
        kwargs['th_as_is'] = th_as_is
    o2p = outputToPkl.OutputToPkl([], **kwargs)
    return dict(ay=analysis_years, ds=datacard_shapes, md=makeDatacard, o2p_mod=outputToPkl, o2p=o2p,
                o2p_kwargs=kwargs, pdf=pdf_uncertainty, pbs=pbs_tools, samples=samples)


def _shape_nuisances(run, md):
    """The weight-based shape nuisances of makeDatacard.add_Systematics (the same names and treatment)."""
    tth, ttz, ttbar = ['ttH'], ['ttZ'], ['TTBar', 'tt_B']
    all_mc = 'ALL'
    N = [ShapeNuisance('ele_id_sf_{y}', all_mc, 'ele_id_sfup', 'ele_id_sfdown', 'ele_id_sf'),
         ShapeNuisance('ele_reco_sf_{y}', all_mc, 'ele_reco_sfup', 'ele_reco_sfdown', 'ele_reco_sf'),
         ShapeNuisance('ele_trig_sf_{y}', all_mc, 'ele_trig_sfup', 'ele_trig_sfdown', 'ele_trig_sf')]
    N += [ShapeNuisance(f'mu_{k}_sf_stat_{{y}}', all_mc, f'mu_{k}_sfstatup', f'mu_{k}_sfstatdown', f'mu_{k}_sf')
          for k in md.MUON_SF_KEYS]
    N += [ShapeNuisance('mu_trig_sf_{y}', all_mc, 'mu_trig_sfup', 'mu_trig_sfdown', 'mu_trig_sf')]
    if run == 'Run2':
        N += [ShapeNuisance('xbb_sf_{y}', all_mc, 'xbb_sfup', 'xbb_sfdown', 'xbb_sf')]
    N += [ShapeNuisance('pu_{y}', all_mc, 'puWeight_up', 'puWeight_down', 'puWeight')]
    if run == 'Run2':
        N += [ShapeNuisance('jet_puid_{y}', all_mc, 'jet_puId_sfup', 'jet_puId_sfdown', 'jet_puId_sf'),
              ShapeNuisance('l1prefire_{y}', all_mc, 'l1prefire_sfup', 'l1prefire_sfdown', 'l1prefire_sf')]
    N += [ShapeNuisance(f'mu_{k}_sf_syst', all_mc, f'mu_{k}_sfsystup', f'mu_{k}_sfsystdown', f'mu_{k}_sf')
          for k in md.MUON_SF_KEYS]
    # b tagging per source: Run 2 shape SFs btag_sf<src>_up, Run 3 fixed-WP SFs btag_sf_<src>_up
    sep = '' if run == 'Run2' else '_'
    btag_nom = (lambda src: 'btag_sf') if getattr(md, 'BTAG_DENOMINATOR', 'total') == 'total' else \
        (lambda src: f'btag_sf{src}')
    N += [ShapeNuisance(f'btag_{src}', all_mc, f'btag_sf{sep}{src}_up', f'btag_sf{sep}{src}_down', btag_nom(src))
          for src in md.BTAG_SOURCES_CORRELATED]
    N += [ShapeNuisance(f'btag_{src}_{{y}}', all_mc, f'btag_sf{sep}{src}_up', f'btag_sf{sep}{src}_down',
                        btag_nom(src)) for src in md.BTAG_SOURCES_UNCORRELATED]
    # modelling
    N += [ShapeNuisance(name, [process], f'{name}_up', f'{name}_down')
          for name, (_, process, _, _) in md.TT_CATEGORY_XSEC_UNC.items()]
    N += [ShapeNuisance('toppt', ttbar, 'topptWeight_Up', 'topptWeight_Down', 'topptWeight', symmetrize=True)]
    for ps in ('isr', 'fsr'):
        N += [ShapeNuisance(f'{ps}_tt', ['TTBar'], f'{ps}_up', f'{ps}_down'),                   # 'ps': no norm
              ShapeNuisance(f'{ps}_ttbb', ['tt_B'], f'{ps}_up', f'{ps}_down', norm=True),
              ShapeNuisance(f'{ps}_tth', tth, f'{ps}_up', f'{ps}_down', norm=True),
              ShapeNuisance(f'{ps}_ttz', ttz, f'{ps}_up', f'{ps}_down', norm=True)]
    for sc in ('mu_r', 'mu_f'):
        N += [ShapeNuisance(f'{sc}_tt', ['TTBar'], f'{sc}_up', f'{sc}_down', norm=True),
              ShapeNuisance(f'{sc}_tth', tth, f'{sc}_up', f'{sc}_down', norm=True),
              ShapeNuisance(f'{sc}_ttz', ttz, f'{sc}_up', f'{sc}_down', norm=True),
              ShapeNuisance(f'{sc}_ttbb', ['tt_B'], f'{sc}_up', f'{sc}_down', norm=True)]
    return N


def _lnn_nuisances(run, md):
    """The lnN rate nuisances of makeDatacard.add_Systematics: (name, procs, spec); spec(year, proc) -> (up, down)
    is resolved in _lnn_factors (ttX from the process norms)."""
    th = {k: (v if isinstance(v, tuple) else (v,)) for k, v in md.THEORY_LNN.items()}
    L = [(name, 'ALL', ('per_year', per_year)) for name, per_year in md.LUMI_UNCERTAINTIES.items()]
    L += [('lep_phasespace', 'ALL', ('const', (md.LEPTON_PHASESPACE_UNC,))),
          ('tth_ggpdf', ['ttH'], ('const', th['tth_ggpdf'])), ('ttz_ggpdf', ['ttZ'], ('const', th['ttz_ggpdf'])),
          ('tth_qsc', ['ttH'], ('const', th['tth_qsc'])), ('ttz_qsc', ['ttZ'], ('const', th['ttz_qsc'])),
          ('tth_ggpdf0', ['ttH0'], ('const', th['tth_ggpdf'])), ('ttz_ggpdf0', ['ttZ0'], ('const', th['ttz_ggpdf'])),
          ('tth_qsc0', ['ttH0'], ('const', th['tth_qsc'])), ('ttz_qsc0', ['ttZ0'], ('const', th['ttz_qsc'])),
          ('ggpdf', ['TTBar', 'tt_B'], ('const', th['ggpdf'])), ('tt_qsc', ['TTBar', 'tt_B'], ('const', th['tt_qsc'])),
          ('st_qsc', ['SingleTop'], ('const', th['st_qsc'])), ('qgpdf', ['SingleTop'], ('const', th['qgpdf']))]
    L += [(f'{p.lower()}_xsec', [p], ('const', (v,) if not isinstance(v, tuple) else v))
          for p, v in md.BKG_XSEC_UNC.items()]
    L += [('ttx_qsc', ['ttX'], ('ttx', 'scale')),
          ('v_qsc', ['VJets'], ('const', md.VJETS_SCALE_UNC)),
          ('qqpdf', ['ttX', 'VJets'], ('qqpdf', md.VJETS_PDF_UNC))]
    modelling = getattr(md, 'TTBAR_MODELLING_LNN', None)
    if modelling is None:        # Run 2 writes them inline in add_Systematics
        modelling = {'UE': ('TTBar', 1.01, 0.99), 'hdamp': ('TTBar', 1.049, 0.954),
                     'hdamp_ttbb': ('tt_B', 1.027, 0.974)}
    L += [(name, [proc], ('const', (up, down))) for name, (proc, up, down) in modelling.items()]
    return L


def setup(run, coffea_dir='outputs/nominal', targets=None, xbb_wps=('none',), plot_dir='.', spanet_model=None,
          channel=None, show_data=True, scores_show_data=False, ttb_scale=1.318, ttb_k_range=(0.5, 2.0),
          include=(), include_pdf=True, n_workers=4, use_cache=True, btag_norm=None, th_as_is=False,
          ratio_range=(0.5, 1.5), blind=None, cache_dir='datamc_cache'):
    """Configuration of one run (from its run directory). targets: years ('2016', '2024'), eras, or the run
    name ('Run2': all years together); xbb_wps: 'none', a working point name (analysis_years.XBB_WP_DICT) or
    a cut value; include: extra processes not in the cards ('QCD', 'VV')."""
    global _S
    mods = _run_modules(run, btag_norm, th_as_is)
    ay, md = mods['ay'], mods['md']
    years = list(ay.YEARS)
    era_to_year = {e: ay.ERA_TO_YEAR.get(e, e) for e in ay.LUMI_FB}
    targets = list(targets or years)
    target_eras = {}
    for t in targets:
        if t == run:
            eras = [e for e in ay.LUMI_FB if era_to_year[e] in years]
        elif t in years:
            eras = [e for e in ay.LUMI_FB if era_to_year[e] == t]
        elif t in ay.LUMI_FB:
            eras = [t]
        else:
            raise ValueError(f"Unknown target '{t}': a year of {years}, an era of {list(ay.LUMI_FB)} or '{run}'")
        target_eras[t] = eras
    for wp in xbb_wps:
        cut = fail_of(wp) if fail_of(wp) is not None else wp
        if fail_of(wp) is not None and cut in ('', 'none'):
            raise ValueError(f"Xbb selection '{wp}': a fail selection needs a working point or cut (e.g. failLP)")
        if cut not in ('none', None) and not _is_number(cut):
            for e in {e for eras in target_eras.values() for e in eras}:
                if cut not in ay.XBB_WP_DICT.get(e, {}):
                    raise ValueError(f"No Xbb working point {cut} for {e} (analysis_years.XBB_WP_DICT)")
    mc_processes = list(md.BACKGROUNDS) + [p for p in include if p not in md.BACKGROUNDS] + SIGNALS
    groups = ['signal', 'bkg', 'minor'] + (['data'] if show_data else []) + (['qcd'] if 'QCD' in include else [])
    _S = Setup(run=run, coffea_dir=coffea_dir, targets=targets, xbb_wps=['none' if w in (None, 'none') else str(w)
               for w in xbb_wps], plot_dir=plot_dir, spanet_model=spanet_model, channel=channel,
               show_data=show_data, scores_show_data=scores_show_data, ttb_scale=float(ttb_scale),
               ttb_k_range=tuple(ttb_k_range) if ttb_k_range else None, include_pdf=include_pdf,
               n_workers=int(n_workers), use_cache=use_cache, cache_dir=cache_dir, ratio_range=tuple(ratio_range),
               blind=dict(blind if blind is not None else BLIND),
               mc_processes=mc_processes, fill_processes=[p for p in mc_processes if p not in SIGNALS] + SIGNAL_BINS,
               groups=groups,
               eras=sorted({e for eras in target_eras.values() for e in eras}), target_eras=target_eras,
               lumi_fb=dict(ay.LUMI_FB), era_to_year=era_to_year, xbb_wp_dict=dict(ay.XBB_WP_DICT),
               shape_nuisances=_shape_nuisances(run, md), lnn=_lnn_nuisances(run, md), extra=mods)
    _check_against_cards(_S)
    os.makedirs(plot_dir, exist_ok=True)
    print(f"Data/MC {run}: targets {targets} ({target_eras}), Xbb {_S.xbb_wps}, processes {mc_processes}, "
          f"{len(_S.shape_nuisances)} shape + {len(_S.lnn)} lnN nuisance definitions, PDF {include_pdf}, "
          f"tt+B x {ttb_scale}")
    return _S


def _check_against_cards(S):
    """Warn when makeDatacard.add_Systematics has nuisances this module does not know (kept by hand in line)."""
    import re
    src = inspect.getsource(S.extra['md'].MakeDataCard.add_Systematics)
    in_cards = set(re.findall(r"weight_shape\(f?'([^']+)'", src))
    in_cards = {re.sub(r"\{[^}]*\}", "{}", n) for n in in_cards}
    known = {re.sub(r"\{[^}]*\}", "{}", n.name) for n in S.shape_nuisances}
    known |= {re.sub(r"\{[^}]*\}", "{}", n) for n in ('mu_{key}_sf_stat_{y}', 'mu_{key}_sf_syst', 'btag_{src}',
                                                     'btag_{src}_{y}', '{name}')}
    unknown = sorted(in_cards - known)
    if unknown:
        print(f"[WARNING] makeDatacard has weight_shape nuisances not in datamc._shape_nuisances: {unknown}")


def _is_number(x):
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


FAIL_PREFIX = 'fail'
FIT_WP = 'LP'          # Xbb working point of the fit selection: its fail region is orthogonal to the fit (not blinded)
# Data hidden above these values in the plot of that variable (setup(blind=...) overrides): the Xbb score above 0.8
# and the Z/H candidate and leading AK8 jet pT above 350 GeV (the high-pT region of the fit). Only the plot of the
# variable itself.
BLIND = {'ZH_bbvLscore': 0.8, 'ZH_pt': 350.0, 'fatjet1_pt': 350.0}


def fail_of(sel):
    """Working point of a fail selection ('failLP' -> 'LP'), None for the other selections."""
    return sel[len(FAIL_PREFIX):] if isinstance(sel, str) and sel.startswith(FAIL_PREFIX) else None


def xbb_tag(wp):
    """File tag of an Xbb selection: NoXbb, XbbLP, Xbb0p5, XbbFailLP."""
    if wp in (None, 'none'):
        return 'NoXbb'
    fail = fail_of(wp)
    return (f'XbbFail{fail}' if fail is not None else f'Xbb{wp}').replace('.', 'p')


# ---------------------------------------------------------------- histograms
def edges_of(var):
    n, lo, hi = SCORE_BINNING if var.startswith('sig_score_') else BINNING.get(var, (40, 0, 500))
    return np.linspace(lo, hi, n + 1)


def _bincount(idx, weights=None, nbins=0):
    """np.bincount as float64 (np.bincount returns integers for an empty selection, even with float weights)."""
    return np.bincount(idx, weights, nbins).astype(np.float64)


def _bin_index(var, x):
    """Bin index per event (overflow into the last bin, underflow / undefined (-999) -> -1)."""
    e = edges_of(var)
    x = np.asarray(x, dtype=float)
    idx = np.searchsorted(e, np.minimum(x, e[-1] - 1e-9), side='right') - 1
    idx[~np.isfinite(x) | (x <= -998) | (x < e[0])] = -1
    return idx


class Hists:
    """entries[(sel, era, var, proc)] = {'nom', 'err2', 'var': {nuisance: [up, down]}, 'pdf': members x bins};
    counts[(sel, era, proc)] = [weighted, raw]; signal[(sel, era, proc, dataset, cat)] = [weighted, raw]."""

    def __init__(self):
        self.entries, self.counts, self.signal = {}, collections.defaultdict(lambda: np.zeros(2)), \
            collections.defaultdict(lambda: np.zeros(2))
        self.missing = set()

    def entry(self, key, nbins):
        e = self.entries.get(key)
        if e is None:
            e = self.entries[key] = {'nom': np.zeros(nbins), 'err2': np.zeros(nbins), 'var': {}, 'pdf': None}
        return e

    def merge(self, other):
        for key, o in other.entries.items():
            e = self.entries.get(key)
            if e is None:
                self.entries[key] = o
                continue
            e['nom'] += o['nom']
            e['err2'] += o['err2']
            for name, ud in o['var'].items():
                if name in e['var']:
                    e['var'][name] += ud
                else:
                    e['var'][name] = ud
            if o['pdf'] is not None:
                if e['pdf'] is None:
                    e['pdf'] = o['pdf']
                elif e['pdf'].shape == o['pdf'].shape:
                    e['pdf'] += o['pdf']
                else:
                    raise ValueError(f"{key}: datasets with different numbers of PDF members")
        for k, v in other.counts.items():
            self.counts[k] += v
        for k, v in other.signal.items():
            self.signal[k] += v
        self.missing |= other.missing

    def __getstate__(self):
        return {'entries': self.entries, 'counts': dict(self.counts), 'signal': dict(self.signal),
                'missing': self.missing}

    def __setstate__(self, state):
        self.entries, self.missing = state['entries'], state['missing']
        self.counts = collections.defaultdict(lambda: np.zeros(2), state['counts'])
        self.signal = collections.defaultdict(lambda: np.zeros(2), state['signal'])


def _selections(S, cols, era):
    """{Xbb selection: mask} of the validation selection (on top of the btag_mask category)."""
    base = ((cols['n_ak4jets'] >= 5) & (cols['n_b_outZH'] >= 2) & (cols['ZH_pt'] >= 200)
            & (cols['ZH_M'] >= 50) & (cols['ZH_M'] <= 200))
    if S.channel == 'ele':
        base &= cols['ele_pt'] > 0
    elif S.channel == 'mu':
        base &= cols['muon_pt'] > 0
    out = {}
    for wp in S.xbb_wps:
        if wp == 'none':
            out[wp] = base
            continue
        fail = fail_of(wp)
        cut = fail if fail is not None else wp
        thr = float(cut) if _is_number(cut) else S.xbb_wp_dict[era][cut]
        # pass >= WP as the datacards (makeDatacard.cuts); fail < WP: the complement within the baseline
        out[wp] = base & ((cols['ZH_bbvLscore'] < thr) if fail is not None else (cols['ZH_bbvLscore'] >= thr))
    return out


_NORMS = {}


def process_norms(year):
    """process_norms/process_norms_<year>.json (make_process_norms.py), as read by makeDatacard."""
    if year not in _NORMS:
        path = f'process_norms/process_norms_{year}.json'
        if not os.path.exists(path):
            raise FileNotFoundError(f"{path} not found: run make_process_norms.py (run_pipeline.py norms); the "
                                    f"theory variations of the band are normalized as in the datacards")
        _NORMS[year] = json.load(open(path))[year]
    return _NORMS[year]


def norm_factor(year, proc, column):
    """Process-norm factor of a theory variation, as makeDatacard.norm_factor (tt_B stored as 'ttbb')."""
    key = 'ttbb' if proc == 'tt_B' else proc
    try:
        return process_norms(year)[key][column]
    except KeyError:
        raise KeyError(f"No process norm for {year}/{key}/{column} in process_norms_{year}.json (it has "
                       f"{sorted(process_norms(year))}): rerun make_process_norms.py if the key should be there") from None


def _variation_weights(S, df, w, proc, year, H):
    """[(nuisance name, up weights, down weights)] of one process (the shape nuisances it has)."""
    out = []
    for n in S.shape_nuisances:
        if not _applies(n.procs, proc):
            continue
        cols = [n.up, n.down] + ([n.nominal] if n.nominal else [])
        if any(c not in df for c in cols):
            H.missing.add(f'{n.name} ({proc}: {[c for c in cols if c not in df]})')
            continue
        if n.nominal:
            nom = df[n.nominal].to_numpy(dtype=float)
            safe = np.where(nom == 0, np.nan, nom)
            up = np.nan_to_num(w * df[n.up].to_numpy(dtype=float) / safe)
            dn = np.nan_to_num(w * df[n.down].to_numpy(dtype=float) / safe)
        else:
            up = w * df[n.up].to_numpy(dtype=float)
            dn = w * df[n.down].to_numpy(dtype=float)
        if n.norm:
            up = up * norm_factor(year, proc, n.up)
            dn = dn * norm_factor(year, proc, n.down)
        if n.symmetrize:                      # one-sided (top pT on/off): Down mirrors Up
            dn = 2 * w - up
        out.append((n.name.format(y=year), up, dn))
    return out


def _pdf_members(S, df, w, proc):
    """Member weights (members x events) of a process with PDF weights (signal, tt+jets), else None."""
    if not S.include_pdf or base_process(proc) not in SIGNALS + ['TTBar', 'tt_B']:
        return None
    cols = [c for c in S.extra['md'].pdf_vars if c in df and df[c].notna().any()]
    if not cols:
        return None
    return w[None, :] * np.nan_to_num(df[cols].to_numpy(dtype=float).T, nan=1.0)


def _fill_mc(S, H, df):
    md = S.extra['md']
    era = df['era'].iloc[0]
    if era not in S.eras:
        return
    year = S.era_to_year[era]
    procs = df['process'].replace(S.extra['o2p_mod'].RELABEL).to_numpy().astype(object)
    is_sig = np.isin(procs, SIGNALS)
    if is_sig.any():                      # signal -> its generator-level Z/H pT bin, as the cards
        if 'genZHpt' not in df:
            raise KeyError(f"{df['dataset'].iloc[0]}: no genZHpt column (needed for the signal gen-pT bins)")
        gen_bin = np.digitize(df['genZHpt'].to_numpy(dtype=float), GEN_PT_EDGES)
        procs[is_sig] = [f'{p}{b}' for p, b in zip(procs[is_sig], gen_bin[is_sig])]
    keep = np.isin(procs, S.fill_processes)
    if not keep.any():
        return
    cols = {c: df[c].to_numpy() for c in CUT_VARS if c in df}
    sels = _selections(S, cols, era)
    union = keep & np.logical_or.reduce(list(sels.values()))
    if not union.any():
        return
    import pandas as pd
    df = df[union]
    procs = procs[union]
    sels = {s: m[union] for s, m in sels.items()}
    # theory weights clipped (the cards: per process and year) and the tt+2b / tt+C factors, as makeDatacard
    new = {}
    for col in [c for c in md.THEORY_CLIP_COLUMNS + list(md.pdf_vars) if c in df and df[c].notna().any()]:
        x = df[col].to_numpy(dtype=float)
        lo, hi = np.nanpercentile(x, md.THEORY_CLIP_PERCENTILES)
        new[col] = np.clip(x, lo, hi)
    for name, (flag, _, up, down) in md.TT_CATEGORY_XSEC_UNC.items():
        if flag in df:
            cat = (df[flag] == True).to_numpy()   # noqa: E712
            new[f'{name}_up'] = np.where(cat, up, 1.0)
            new[f'{name}_down'] = np.where(cat, down, 1.0)
    df = pd.concat([df.drop(columns=[c for c in new if c in df]), pd.DataFrame(new, index=df.index)], axis=1)
    w_all = np.asarray(S.extra['ds'].getZhbbWeight(df), dtype=float)
    idx = {v: _bin_index(v, df[v].to_numpy()) for v in S.hist_vars() if v in df}
    H.missing |= {v for v in S.hist_vars() if v not in df}
    dataset = df['dataset'].iloc[0] if 'dataset' in df else '?'
    for proc in np.unique(procs):
        pm = procs == proc
        sub = df[pm]
        w = w_all[pm] * (S.ttb_scale if proc == 'tt_B' else 1.0)
        variations = _variation_weights(S, sub, w, proc, year, H)
        members = _pdf_members(S, sub, w, proc)
        for s, m_all in sels.items():
            m = m_all[pm]
            H.counts[(s, era, proc)] += [w[m].sum(), m.sum()]
            if base_process(proc) in SIGNAL_TRUTH_FLAG:
                _signal_check(S, H, sub[m], w[m], s, era, base_process(proc), year)
            for var, ix_all in idx.items():
                ix = ix_all[pm]
                ok = m & (ix >= 0)
                nb = len(edges_of(var)) - 1
                e = H.entry((s, era, var, proc), nb)
                i = ix[ok]
                e['nom'] += _bincount(i, w[ok], nb)
                e['err2'] += _bincount(i, w[ok] ** 2, nb)
                for name, up, dn in variations:
                    ud = np.stack([_bincount(i, up[ok], nb), _bincount(i, dn[ok], nb)])
                    if name in e['var']:
                        e['var'][name] += ud
                    else:
                        e['var'][name] = ud
                if members is not None:
                    nm = members.shape[0]
                    flat = (np.arange(nm)[:, None] * nb + i[None, :]).ravel()
                    h = _bincount(flat, members[:, ok].ravel(), nm * nb).reshape(nm, nb)
                    if e['pdf'] is None:
                        e['pdf'] = h
                    elif e['pdf'].shape == h.shape:
                        e['pdf'] += h
                    else:
                        raise ValueError(f"{proc} {era}: datasets with different numbers of PDF members")


def _signal_check(S, H, sub, w, sel, era, proc, year):
    """Weighted bb / non-bb signal yields per dataset, in the selection and in the datacard selection."""
    flag = SIGNAL_TRUTH_FLAG[proc]
    ds = sub['dataset'].to_numpy() if 'dataset' in sub else np.full(len(sub), '?')
    if flag in sub:
        cat = np.where(sub[flag].fillna(False).to_numpy(dtype=bool), 'bb', 'non-bb')
    else:
        cat = np.full(len(sub), 'unknown')
    dc = np.asarray(S.extra['md'].cuts(sub, year), dtype=bool) if len(sub) else np.zeros(0, bool)
    for which, mask in (('selection', np.ones(len(sub), bool)), ('datacard', dc)):
        for d, c in set(zip(ds[mask], cat[mask])):
            mm = mask & (ds == d) & (cat == c)
            H.signal[(sel, era, proc, which, d, c)] += [w[mm].sum(), mm.sum()]


def _fill_data(S, H, cols, era):
    sels = _selections(S, cols, era)
    for var in S.hist_vars(data=True):
        if var not in cols:
            continue
        ix = _bin_index(var, cols[var])
        nb = len(edges_of(var)) - 1
        for s, m in sels.items():
            ok = m & (ix >= 0)
            e = H.entry((s, era, var, DATA), nb)
            e['nom'] += _bincount(ix[ok], None, nb)
            e['err2'] += _bincount(ix[ok], None, nb)
    for s, m in sels.items():
        H.counts[(s, era, DATA)] += [m.sum(), m.sum()]


def _fill_file(path):
    import pandas as pd
    from coffea.util import load
    S = _S
    t0 = time.time()
    filein = load(path)
    H = Hists()
    gw = pd.DataFrame.from_dict(filein.get('sum_signOf_genweights', {}), orient='index')
    o2p = S.extra['o2p']
    for samples, base_vars in ((S.extra['samples'].PICKLE_SIGNAL, o2p.sig_vars),
                               (S.extra['samples'].PICKLE_BACKGROUND, o2p.bkg_vars)):
        present = [s for s in samples if s in filein['columns']]
        if not present:
            continue
        variables = list(dict.fromkeys(base_vars + S.hist_vars() + CUT_VARS + list(SIGNAL_TRUTH_FLAG.values())))
        for sample in present:
            for dataset, cats in filein['columns'][sample].items():
                try:
                    if S.extra['ay'].find_era(dataset) not in S.eras:
                        continue
                except ValueError:
                    pass                          # read_samples raises with the dataset name
                # one dataset at a time: read_samples does not keep the dataset name
                one = {'columns': {sample: {dataset: cats}}, 'theory_sums': filein.get('theory_sums')}
                for df in o2p.read_samples(one, gw, [sample], variables):
                    if len(df):
                        df['dataset'] = dataset
                        _fill_mc(S, H, df)
    if S.show_data:
        for sample, datasets in filein['columns'].items():
            if not sample.startswith('DATA'):
                continue
            for dataset, cats in datasets.items():
                try:
                    era = S.extra['ay'].find_era(dataset)
                except ValueError:
                    print(f"  [WARNING] no era in data dataset {dataset}: skipped")
                    continue
                if era not in S.eras:
                    continue
                cols = cats.get('btag_mask', {}).get('nominal')
                if not cols:
                    continue
                arrays = {v: np.asarray(cols[f'events_{v}'].value, dtype=float)
                          for v in set(S.hist_vars(data=True) + CUT_VARS) if f'events_{v}' in cols}
                _fill_data(S, H, arrays, era)
    del filein
    print(f"  filled {os.path.basename(path)} in {time.time() - t0:.0f} s")
    return H


def input_files(S):
    files = []
    for group in S.groups:
        d = os.path.join(S.coffea_dir, group)
        found = S.extra['pbs'].merged_outputs(d) if os.path.isdir(d) else []
        if not found:
            print(f"[WARNING] no merged output in {d} (merged/*.coffea or output_all.coffea): skipped")
        files += found
    return sorted(dict.fromkeys(os.path.realpath(f) for f in files))


def _cache_key(S, files):
    """Inputs and code the histograms depend on: changing any refills them."""
    h = hashlib.sha1()
    for f in files:
        st = os.stat(f)
        h.update(f"{f}:{st.st_size}:{st.st_mtime_ns}".encode())
    code = [os.path.abspath(__file__)] + [inspect.getfile(S.extra[k]) for k in ('ds', 'o2p_mod', 'md', 'samples')]
    code += [inspect.getfile(m) for m in (sys.modules.get('btag_norm'), sys.modules.get('th_reweighting')) if m]
    btag = getattr(S.extra['o2p'], 'btag_norm', None)
    for f in code + [p for p in [f'process_norms/process_norms_{y}.json' for y in
                                 sorted({S.era_to_year[e] for e in S.eras})] if os.path.exists(p)]:
        h.update(open(f, 'rb').read())
    h.update(json.dumps(btag, sort_keys=True, default=str).encode())
    cfg = {k: getattr(S, k) for k in ('run', 'eras', 'xbb_wps', 'channel', 'show_data', 'scores_show_data',
                                      'ttb_scale', 'include_pdf', 'mc_processes', 'spanet_model')}
    cfg['vars'] = S.hist_vars()
    cfg['o2p_kwargs'] = S.extra.get('o2p_kwargs', {})       # e.g. th_as_is (Run 3): changes the tH weights
    cfg['binning'] = BINNING
    h.update(json.dumps(cfg, sort_keys=True, default=str).encode())
    return h.hexdigest()


def fill(S=None, files=None):
    """Histograms of all selections and eras, from every output file read once (in parallel); cached."""
    S = S or _S
    files = files if files is not None else input_files(S)
    if not files:
        raise RuntimeError(f"No merged outputs under {S.coffea_dir} ({S.groups})")
    os.makedirs(S.cache_dir, exist_ok=True)
    cache = os.path.join(S.cache_dir, f'{S.run}.pkl')
    key = _cache_key(S, files)
    if S.use_cache and os.path.exists(cache):
        with open(cache, 'rb') as f:
            stored = pickle.load(f)
        if stored.get('key') == key:
            print(f"Histograms from {cache} (no input changed)")
            return stored['hists']
    t0 = time.time()
    H = Hists()
    workers = max(1, min(S.n_workers, len(files)))
    print(f"Reading {len(files)} files with {workers} worker(s)")
    if workers == 1:
        for path in files:
            H.merge(_fill_file(path))
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
            for part in pool.map(_fill_file, files):
                H.merge(part)
    print(f"Filled in {time.time() - t0:.0f} s")
    if H.missing:
        print(f"[WARNING] not in the outputs (skipped): {sorted(H.missing)}")
    with open(cache, 'wb') as f:
        pickle.dump({'key': key, 'hists': H}, f)
    return H


# ---------------------------------------------------------------- band
def _lnn_factors(S, spec, year, proc):
    kind, val = spec
    if kind == 'const':
        up = val[0]
        return up, (val[1] if len(val) > 1 else 1 / up)
    if kind == 'per_year':
        if year not in val:
            return None
        v = val[year]
        return (v[0], v[1]) if isinstance(v, (list, tuple)) else (v, 1 / v)
    if kind == 'ttx':
        u = _ttx_unc(year)
        return (u['scale_up'], u['scale_down']) if u else None
    if kind == 'qqpdf':
        if proc == 'VJets':
            return val, 1 / val
        u = _ttx_unc(year)
        return (u['pdf_alphas'], 1 / u['pdf_alphas']) if u and 'pdf_alphas' in u else None
    raise ValueError(kind)


def _ttx_unc(year):
    return process_norms(year).get('ttX_xsec_unc')


def stack(S, H, sel, target, var):
    """Nominal per process, data, stat^2 and syst^2 of the band (see the module docstring)."""
    with np.errstate(divide='ignore', invalid='ignore'):          # empty bins in the PDF envelopes
        return _stack(S, H, sel, target, var)


def _stack(S, H, sel, target, var):
    eras = S.target_eras[target]
    nb = len(edges_of(var)) - 1
    nominal = {p: np.zeros(nb) for p in S.mc_processes}
    stat2, shifts = np.zeros(nb), collections.defaultdict(lambda: np.zeros((2, nb)))
    data = np.zeros(nb)
    pdf = S.extra['pdf']
    for era in eras:
        year = S.era_to_year[era]
        d = H.entries.get((sel, era, var, DATA))
        if d is not None:
            data += d['nom']
        for p in S.fill_processes:
            e = H.entries.get((sel, era, var, p))
            if e is None:
                continue
            nom = e['nom']
            nominal[base_process(p)] += nom
            stat2 += e['err2']
            for name, ud in e['var'].items():
                shifts[name] += ud - nom
            if e['pdf'] is not None:
                members = e['pdf']
                kind = 'pdf' if pdf.has_alphas(len(members)) else 'pdf_ttbb'
                up, dn = pdf.pdf_up_down(members)
                shifts[kind] += np.stack([up * norm_factor(year, p, 'pdf_up') - nom,
                                          dn * norm_factor(year, p, 'pdf_down') - nom])
                if kind == 'pdf':
                    up, dn = pdf.alphas_up_down(members)
                    shifts['alphas'] += np.stack([up * norm_factor(year, p, 'alphas_up') - nom,
                                                  dn * norm_factor(year, p, 'alphas_down') - nom])
            for name, procs, spec in S.lnn:
                if not _applies(procs, p):
                    continue
                k = _lnn_factors(S, spec, year, base_process(p))
                if k is not None:
                    shifts[name] += np.stack([nom * (k[0] - 1), nom * (k[1] - 1)])
    syst2 = sum((np.max(np.abs(np.nan_to_num(s)), axis=0) ** 2 for s in shifts.values()), np.zeros(nb))
    return nominal, data, stat2, syst2, shifts


def lumi_label(S, target):
    fb = sum(S.lumi_fb[e] for e in S.target_eras[target])
    whole = S.run == 'Run3' or target == S.run      # Run 3 and whole runs in whole fb-1 (2024: 110, Run 2: 138)
    return int(round(fb)) if whole else round(fb, 1)


# ---------------------------------------------------------------- plots
def _draw(S, H, ax, rax, sel, target, var, show_data):
    import mplhep as hep
    edges = edges_of(var)
    centers = 0.5 * (edges[1:] + edges[:-1])
    nominal, data, stat2, syst2, _ = stack(S, H, sel, target, var)
    procs = [p for p in S.mc_processes if nominal[p].any()]
    total = sum((nominal[p] for p in procs), np.zeros(len(centers)))
    err = np.sqrt(stat2 + syst2)
    if procs:
        hep.histplot([nominal[p] for p in procs], bins=edges, ax=ax, stack=True, histtype='fill',
                     label=[f"{PROCESS_LABELS.get(p, p)} ({nominal[p].sum():.1f})" for p in procs],
                     color=[COLORS.get(p, '#cccccc') for p in procs], sort='yield')
    ax.stairs(total + err, edges, baseline=np.clip(total - err, 0, None), fill=True, hatch='////',
              edgecolor='red', facecolor='none', linewidth=0, label=r'Stat $\oplus$ syst. unc.')
    data = data.astype(float)
    if var in S.blind and fail_of(sel) != FIT_WP:     # the fail region of the fit WP is not in the fit
        data[edges[1:] > S.blind[var] + 1e-6] = np.nan   # every bin reaching above the threshold
    has_data = show_data and np.nansum(data) > 0
    if has_data:
        hep.histplot(data, bins=edges, ax=ax, histtype='errorbar', color='black', yerr=np.sqrt(data),
                     label=f"Data ({np.nansum(data):.0f})")
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = np.where(total > 0, err / total, 0.0)
        ratio = np.where(total > 0, data / total, np.nan)
        rerr = np.where(total > 0, np.sqrt(data) / total, np.nan)
    rax.stairs(1 + rel, edges, baseline=np.clip(1 - rel, 0, None), fill=True, hatch='////', edgecolor='red',
               facecolor='none', linewidth=0)
    if S.ttb_k_range and nominal.get('tt_B') is not None and nominal['tt_B'].any():
        with np.errstate(divide='ignore', invalid='ignore'):
            f = np.where(total > 0, nominal['tt_B'] / total, 0.0)
        shifted = [1 + f * (k / S.ttb_scale - 1) for k in S.ttb_k_range]
        rax.stairs(np.maximum(*shifted), edges, baseline=np.minimum(*shifted), fill=True, color='#832db6',
                   alpha=0.3, linewidth=0, label=rf'$t\bar{{t}}+b\bar{{b}}$ factor {min(S.ttb_k_range):g}$-$'
                                                 rf'{max(S.ttb_k_range):g} (nominal {S.ttb_scale:g})')
        rax.legend(loc='upper left', fontsize=9, frameon=False)
    if has_data:
        ok = np.isfinite(ratio) & (ratio > 0)
        rax.errorbar(centers[ok], ratio[ok], yerr=[np.minimum(rerr[ok], ratio[ok]), rerr[ok]], fmt='ko',
                     markersize=3)
    rax.axhline(1, color='black', linestyle='--', linewidth=1)
    ax.set_ylabel('Events')
    ax.set_yscale('log')
    top = max(total.max() if len(total) else 0, np.nanmax(data) if has_data else 0)
    ax.set_ylim(0.1, top * 100 if top > 0 else 100)
    ax.legend(loc='upper right', ncol=2, fontsize=9)
    rax.set_ylim(*S.ratio_range)
    rax.set_ylabel('Data / MC' if has_data else 'Unc. / MC')
    rax.set_xlabel(axis_label(var, S.run))
    rax.set_xlim(edges[0], edges[-1])
    hep.cms.label('Preliminary', data=has_data, lumi=lumi_label(S, target), com=COM[S.run], ax=ax, fontsize=12)


def _pages_pdf(S, H, pages, sel, target, out, show_data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.backends.backend_pdf import PdfPages
    hep.style.use(hep.style.CMS)
    with PdfPages(out) as pdf:
        for page in pages:
            ncol = min(3, len(page))
            nrow = int(np.ceil(len(page) / ncol))
            fig = plt.figure(figsize=(8 * ncol, 8 * nrow))
            grid = fig.add_gridspec(nrow, ncol, wspace=0.3, hspace=0.3)
            for k, var in enumerate(page):
                inner = grid[k // ncol, k % ncol].subgridspec(2, 1, height_ratios=[4, 1], hspace=0.0)
                ax = fig.add_subplot(inner[0])
                rax = fig.add_subplot(inner[1], sharex=ax)
                ax.tick_params(labelbottom=False)
                _draw(S, H, ax, rax, sel, target, var, show_data)
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)
    print(f"Saved {out}")
    return out


def output_tag(S, target, sel):
    return '_'.join([target] + ([S.channel] if S.channel else []) + [xbb_tag(sel)])


def plot_datamc(S, H, target, sel):
    """Data_MC_WeightSys_<target>[_<channel>]_<Xbb tag>.pdf: the PAGES (SPANet score left out: blind)."""
    out = os.path.join(S.plot_dir, f"Data_MC_WeightSys_{output_tag(S, target, sel)}.pdf")
    return _pages_pdf(S, H, PAGES, sel, target, out, S.show_data)


def plot_scores(S, H, target, sel):
    """SPANet_scores_<target>[_<channel>]_<Xbb tag>.pdf: the SPANet signal score, MC only unless scores_show_data."""
    var = S.score_var
    if not var or not any(H.entries.get((sel, e, var, p)) is not None for e in S.target_eras[target]
                          for p in SIGNAL_BINS):
        raise RuntimeError(f"No SPANet score {var} in the outputs: inference run without the model, "
                           f"or no SPANET_MODEL")
    out = os.path.join(S.plot_dir, f"SPANet_scores_{output_tag(S, target, sel)}.pdf")
    return _pages_pdf(S, H, [[var]], sel, target, out, S.scores_show_data)


def _process_hist(S, H, sel, target, var, proc):
    """Nominal and stat^2 of one drawn process (signals: the sum of their gen-pT bins) in one selection."""
    nb = len(edges_of(var)) - 1
    nom, err2 = np.zeros(nb), np.zeros(nb)
    for era in S.target_eras[target]:
        for p in S.fill_processes:
            if base_process(p) != proc:
                continue
            e = H.entries.get((sel, era, var, p))
            if e is not None:
                nom += e['nom']
                err2 += e['err2']
    return nom, err2


def passfail_yields(S, H, target, wp=FIT_WP):
    """{process: (pass, fail)} weighted MC yields (data: fail only, the pass selection is blind)."""
    fail = f'{FAIL_PREFIX}{wp}'
    if wp not in S.xbb_wps or fail not in S.xbb_wps:
        raise ValueError(f"Pass / fail needs both '{wp}' and '{fail}' in xbb_wps (have {S.xbb_wps})")
    eras = S.target_eras[target]
    out = {}
    for p in S.mc_processes + ([DATA] if S.show_data else []):
        y = [sum(v[0] for (s, e, q), v in H.counts.items() if s == sel and e in eras and base_process(q) == p)
             for sel in (wp, fail)]
        out[p] = (np.nan if p == DATA else y[0], y[1])
    return out


def print_passfail(S, H, target, wp=FIT_WP):
    """Process composition of the pass (Xbb >= wp) and fail (< wp) selections."""
    y = passfail_yields(S, H, target, wp)
    mc = [p for p in S.mc_processes if p in y]
    tot_p, tot_f = sum(y[p][0] for p in mc), sum(y[p][1] for p in mc)
    print(f"\n=== {target}: pass ({xbb_tag(wp)}) / fail ({xbb_tag(FAIL_PREFIX + wp)}) composition")
    print(f"  {'process':<10} {'pass':>12} {'fail':>12} {'pass/(p+f)':>11} {'frac pass':>10} {'frac fail':>10}")
    for p in mc:
        ps, fl = y[p]
        eff = ps / (ps + fl) if ps + fl else np.nan
        print(f"  {p:<10} {ps:12.1f} {fl:12.1f} {eff:11.3f} {ps / tot_p if tot_p else np.nan:10.3f} "
              f"{fl / tot_f if tot_f else np.nan:10.3f}")
    print(f"  {'total MC':<10} {tot_p:12.1f} {tot_f:12.1f} {tot_p / (tot_p + tot_f) if tot_p + tot_f else np.nan:11.3f}")
    if DATA in y:
        print(f"  {'data':<10} {'(blind)':>12} {y[DATA][1]:12.0f}   data/MC fail {y[DATA][1] / tot_f if tot_f else np.nan:.3f}")
    return y


def plot_passfail(S, H, target, wp=FIT_WP, procs=None, variables=None):
    """PassFail_<target>[_<channel>]_<Xbb tag>.pdf: shapes (unit area) of tt+bb and tt+LF/C (PASSFAIL_PROCS) in
    the pass (Xbb >= wp) and fail (< wp) selections, with the pass / fail shape ratio (MC stat. unc.)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.backends.backend_pdf import PdfPages
    hep.style.use(hep.style.CMS)
    fail = f'{FAIL_PREFIX}{wp}'
    y = passfail_yields(S, H, target, wp)         # checks that both selections are filled
    procs = [p for p in (procs or PASSFAIL_PROCS) if p in S.mc_processes]
    variables = [v for v in (variables or PASSFAIL_VARS) if v in S.hist_vars()]
    out = os.path.join(S.plot_dir, f"PassFail_{output_tag(S, target, wp)}.pdf")
    with PdfPages(out) as pdf:
        ncol = 3
        nrow = int(np.ceil(len(variables) / ncol))
        fig = plt.figure(figsize=(8 * ncol, 8 * nrow))
        grid = fig.add_gridspec(nrow, ncol, wspace=0.3, hspace=0.3)
        for k, var in enumerate(variables):
            edges = edges_of(var)
            centers = 0.5 * (edges[1:] + edges[:-1])
            inner = grid[k // ncol, k % ncol].subgridspec(2, 1, height_ratios=[3, 1], hspace=0.0)
            ax = fig.add_subplot(inner[0])
            rax = fig.add_subplot(inner[1], sharex=ax)
            ax.tick_params(labelbottom=False)
            top = 0
            for p in procs:
                shapes = {}
                for sel, style, name in ((wp, '-', 'pass'), (fail, '--', 'fail')):
                    nom, err2 = _process_hist(S, H, sel, target, var, p)
                    tot = nom.sum()
                    if tot <= 0:
                        continue
                    shapes[name] = (nom / tot, np.sqrt(err2) / tot)
                    ax.stairs(nom / tot, edges, color=COLORS.get(p, 'black'), linestyle=style, linewidth=2,
                              label=f"{PROCESS_LABELS.get(p, p)} {name} ({y[p][0 if name == 'pass' else 1]:.1f})")
                    top = max(top, (nom / tot).max())
                if len(shapes) == 2:
                    (sp, ep), (sf, ef) = shapes['pass'], shapes['fail']
                    with np.errstate(divide='ignore', invalid='ignore'):
                        r = np.where(sf > 0, sp / sf, np.nan)
                        re = r * np.sqrt(np.where(sp > 0, (ep / sp) ** 2, 0) + np.where(sf > 0, (ef / sf) ** 2, 0))
                    ok = np.isfinite(r)
                    rax.errorbar(centers[ok], r[ok], yerr=re[ok], fmt='o', markersize=3, color=COLORS.get(p, 'black'))
            rax.axhline(1, color='black', linestyle='--', linewidth=1)
            rax.set_ylim(0, 2)
            rax.set_ylabel('Pass / fail')
            rax.set_xlabel(axis_label(var, S.run))
            rax.set_xlim(edges[0], edges[-1])
            ax.set_ylabel('Fraction of events')
            ax.set_ylim(0, 1.5 * top if top > 0 else 1)
            ax.legend(loc='upper right', fontsize=9)
            hep.cms.label('Preliminary', data=False, lumi=lumi_label(S, target), com=COM[S.run], ax=ax, fontsize=12)
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)
    print(f"Saved {out}")
    return out


def plot_pileup(S, H, target, sel='none'):
    """Pileup variation (pu_<year>) of the total MC for nPV / nPVGood."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.backends.backend_pdf import PdfPages
    out = os.path.join(S.plot_dir, f"Pileup_Variations_{output_tag(S, target, sel)}.pdf")
    with PdfPages(out) as pdf:
        for var in ('nPV', 'nPVGood'):
            edges = edges_of(var)
            nominal, _, _, _, shifts = stack(S, H, sel, target, var)
            total = sum(nominal.values())
            if not np.any(total):
                continue
            pu = sum((s for name, s in shifts.items() if name.startswith('pu_')), np.zeros((2, len(total))))
            fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05),
                                          sharex=True)
            for vals, lab, col in ((total, 'Nominal', 'black'), (total + pu[0], 'PU up', 'red'),
                                   (total + pu[1], 'PU down', 'blue')):
                hep.histplot(vals, bins=edges, ax=ax, histtype='step', color=col, linewidth=2,
                             label=f"{lab} ({vals.sum():.1f})")
                with np.errstate(divide='ignore', invalid='ignore'):
                    rax.stairs(np.where(total > 0, vals / total, 1), edges, color=col)
            ax.legend(fontsize=14)
            ax.set_ylabel('Events')
            rax.set_ylim(0.8, 1.2)
            rax.set_ylabel('Var. / nom.')
            rax.set_xlabel(axis_label(var, S.run))
            hep.cms.label('Preliminary', data=False, lumi=lumi_label(S, target), com=COM[S.run], ax=ax)
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)
    print(f"Saved {out}")


_H = None


def _plot_task(task):
    kind, target, sel = task
    if kind == 'datamc':
        return plot_datamc(_S, _H, target, sel)
    if kind == 'scores':
        return plot_scores(_S, _H, target, sel)
    if kind == 'passfail':
        return plot_passfail(_S, _H, target, sel)
    return plot_pileup(_S, _H, target, sel)


def plot_all(S, H, plots=('datamc', 'scores'), scores_xbb='LP'):
    """Every requested plot of every target, drawn in parallel (S.n_workers processes). plots: datamc (every Xbb
    selection, incl. fail), scores, pileup, passfail (every WP with its fail selection in xbb_wps)."""
    global _H
    _H = H
    tasks = []
    for target in S.targets:
        if 'datamc' in plots:
            tasks += [('datamc', target, sel) for sel in S.xbb_wps]
        if 'scores' in plots:
            tasks.append(('scores', target, scores_xbb))
        if 'pileup' in plots:
            tasks.append(('pileup', target, 'none' if 'none' in S.xbb_wps else S.xbb_wps[0]))
        if 'passfail' in plots:
            pairs = [wp for wp in S.xbb_wps if f'{FAIL_PREFIX}{wp}' in S.xbb_wps]
            if not pairs:
                print(f"[WARNING] passfail: no working point with its fail selection in xbb_wps {S.xbb_wps}")
            tasks += [('passfail', target, wp) for wp in pairs]
    workers = max(1, min(S.n_workers, len(tasks)))
    if workers == 1:
        return [_plot_task(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('fork')) as pool:
        return list(pool.map(_plot_task, tasks))


def report(S, H):
    """Raw and weighted yields per target, selection and process, and the bb / non-bb signal check."""
    for target, eras in S.target_eras.items():
        for sel in S.xbb_wps:
            print(f"\n=== {target}, {xbb_tag(sel)}: yields (weighted / raw events)")
            for p in S.mc_processes + ([DATA] if S.show_data else []):
                w = sum((v for (s, e, q), v in H.counts.items() if s == sel and e in eras and base_process(q) == p),
                        np.zeros(2))
                print(f"  {p:<10} {w[0]:14.1f} {int(w[1]):12,d}")
            for proc in SIGNALS:
                for which in ('selection', 'datacard'):
                    rows = collections.defaultdict(lambda: collections.Counter())
                    for (s, e, p, wh, d, c), v in H.signal.items():
                        if s == sel and e in eras and p == proc and wh == which:
                            rows[d][c] += v[0]
                    if not rows:
                        continue
                    tot = collections.Counter()
                    for r in rows.values():
                        tot.update(r)
                    allw = sum(tot.values())
                    frac = tot['non-bb'] / allw if allw else 0
                    print(f"  {proc} non-bb check ({which}): bb {tot['bb']:.2f}, non-bb {tot['non-bb']:.2f} "
                          f"({frac:.1%}), unknown {tot['unknown']:.2f}")
        for wp in [w for w in S.xbb_wps if f'{FAIL_PREFIX}{w}' in S.xbb_wps]:
            print_passfail(S, H, target, wp)

"""
AK8 jet mass scale and resolution (JMS, JMR) of the DNN-regressed fatjet mass (Run 2: ParticleNet,
Run 3: GloParT 2-prong), shared by the Run 2 and Run 3 analyses.

JMAR recommendation for DNN-regressed masses: no dedicated JMS or JMR correction (nominal: the regressed
mass as is, in data and MC), and conservative uncertainties of 2% (JMS) and 3% (JMR). The supporting
Run 2 study (JMAR meeting, 22 April 2024) is a ParticleNetSF tag-and-probe fit with two templates: a 5%
mass scale shift and a 10% Gaussian smearing of every jet's mass ("10% gaussian smearing up / same
template down"). The fitted values are quoted as fractions of those templates (jmr 0.3 "of 10%",
quoted as 3%; jms -0.3 "of 5%" = -1.5%). No Run 3 study exists, so the same values are used for Run 3.

  JMSUp / JMSDown   mass x 1.02 / 0.98, every jet
  JMRUp             mass x N(1, 0.10) per jet, every jet: the 10% smearing template of the study. The
                    cards take a fraction f of its shift, Up = nominal + f (JMRUp - nominal)
                    (makeDatacard.JET_TEMPLATE_FRACTION; f = 0.3 is the study's "0.3 of 10%"; f = 0.09
                    has the variance of a 3% smearing but not exactly its bin shifts)
  (no JMRDown)      smearing cannot narrow the resolution ("negative smearing doesn't make sense");
                    the cards build Down from the nominal and Up (makeDatacard.ONE_SIDED_JET_DOWN:
                    mirrored, 2 x nominal - Up, or the nominal as in the study)

pocket-coffea runs one pass of the processor per shape variation that a calibrator declares. The
jet mass is not varied by a pocket-coffea calibrator: the processors apply JMS/JMR to the regressed
mass themselves (apply_object_preselection), reading the name of the current variation ("JMSUp", ...)
through jms_jmr_sfs. FatJetMassVariations only declares those three variations, so that pocket-coffea
runs them; it changes no collection. Select it with PC_JEC_VARIATION=JMSJMR.
"""
import zlib

import awkward as ak
import numpy as np
from pocket_coffea.lib.calibrators.calibrator import Calibrator

FATJET_MASS_VARIATIONS = ["JMSUp", "JMSDown", "JMRUp"]

# JMAR: 2% JMS (scale factor); JMR: the study's 10% Gaussian smearing template (relative width), scaled
# to the 3% recommendation in the cards (makeDatacard.JET_TEMPLATE_FRACTION); no nominal correction
JMS_SF = {"JMSUp": 1.02, "JMSDown": 0.98}
JMR_SMEAR = {"JMRUp": 0.10}


class FatJetMassVariations(Calibrator):
    name = "fatjet_mass"
    has_variations = True
    isMC_only = True
    calibrated_collections = []

    def __init__(self, params, metadata, do_variations=True, **kwargs):
        super().__init__(params, metadata, do_variations, **kwargs)
        self._variations = list(FATJET_MASS_VARIATIONS)

    def initialize(self, events):
        pass

    def calibrate(self, events, orig_colls, variation, already_applied_calibrators=None):
        return {}


def jms_jmr_sfs(variation):
    """(JMS factor, JMR smearing width) of a shape variation: (1, 0) for the nominal and every other
    variation, i.e. the mass unchanged."""
    return JMS_SF.get(variation, 1.0), JMR_SMEAR.get(variation, 0.0)


def chunk_rng(events):
    """Random generator seeded by the chunk (file + entry range): reproducible between runs."""
    md = events.metadata
    key = f"{md.get('filename', '')}:{md.get('entrystart', 0)}:{md.get('entrystop', 0)}"
    return np.random.default_rng(zlib.crc32(key.encode()))


def apply_jms_jmr(fatjets, jms_sf, jmr_smear, rng=None, mass=None):
    """
    JMS and JMR applied to the regressed mass `mass` of `fatjets` (default: fatjets.particleNet_mass):
    mass x jms_sf, then x N(1, jmr_smear) per jet (every jet). With jms_sf = 1 and jmr_smear = 0 the
    mass is returned unchanged and no random number is drawn.
    rng: numpy Generator for the smearing (see chunk_rng); global numpy RNG if None.
    """
    if mass is None:
        mass = fatjets.particleNet_mass
    if jms_sf != 1.0:
        mass = mass * jms_sf
    if jmr_smear > 0:
        counts = ak.num(mass)
        n = int(ak.sum(counts))
        gauss = rng.standard_normal(n) if rng is not None else np.random.standard_normal(n)
        mass = mass * (1.0 + jmr_smear * ak.unflatten(gauss, counts))
    return mass

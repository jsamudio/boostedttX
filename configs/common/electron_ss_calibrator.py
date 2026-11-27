"""
Electron scale and smearing with the MC scale variation as in the EGM example.

pocket-coffea's ElectronsScaleCalibrator (common.py; leptons.get_ele_scaled_etdependent) applies the MC
scale uncertainty to the ORIGINAL electron pt (and energyErr), while the nominal is the smeared pt, so its
ele_scaleUp/Down also remove the smearing. The EGM example (egmScaleAndSmearingExample.py, Et-dependent
corrections) evaluates the uncertainty on the original MC pt, r9 and ScEta but applies it to the smeared pt:

    pt_scale_up/down        = (1 +/- escale) * pt_smeared
    energyErr_scale_up/down = (1 +/- escale) * energyErr_smeared

This subclass keeps everything else of pocket-coffea's calibrator (data scale, MC smearing and its up/down
with the same random numbers, the name 'electron_scale_and_smearing', the variation names) and only
replaces the MC scale variations of the Et-dependent corrections (2024). It replaces ElectronsScaleCalibrator
in the calibrator sequence (Run3/inference_common.CALIBRATORS); drop it once pocket-coffea is fixed.
"""
import awkward as ak
import numpy as np
from pocket_coffea.lib.calibrators.common.common import ElectronsScaleCalibrator
from pocket_coffea.lib.correction_cache import load_correction_set


class ElectronsScaleSmearCalibrator(ElectronsScaleCalibrator):
    name = ElectronsScaleCalibrator.name          # 'electron_scale_and_smearing'

    def initialize(self, events):
        super().initialize(events)
        if not getattr(self, "enabled", False) or not self.isMC or not getattr(self, "et_dependent", False):
            return
        ele = self.electrons                       # etaSC and pt_original set by the parent
        counts = ak.num(ele["pt_original"])
        evaluator = load_correction_set(self.ssfile)[self.correction_name.smear]
        escale = evaluator.evaluate("escale",
                                    ak.to_numpy(ak.flatten(ele["pt_original"])),
                                    ak.to_numpy(ak.flatten(ele["r9"])),
                                    ak.to_numpy(ak.flatten(ele["etaSC"])))
        escale = ak.unflatten(escale, counts)
        pt_nom = self.smeared_pt["pt"]["nominal"]
        err_nom = self.smeared_pt["energyErr"]["nominal"]
        self.scaled_pt = {
            "pt": {"up": pt_nom * (1 + escale), "down": pt_nom * (1 - escale)},
            "energyErr": {"up": err_nom * (1 + escale), "down": err_nom * (1 - escale)},
        }

"""
Type-1 PF MET for Run 2 UL, recomputed from the recommended JECs (JME recipe).

JME: the type-1 MET stored in NanoAOD was computed with the JEC payload used at production and
must not be combined with AK4 jets corrected with a different payload. When the recommended JECs
are reapplied, the central type-1 MET and its JEC variations are recomputed from the same
corrected AK4 jets; only the AK4 jets entering the type-1 MET are propagated (not AK8).

METType1Calibrator therefore recomputes, for data and MC, nominal and every jet variation:

    MET = RawMET - sum_jets [ pT(L1L2L3[Res]) - pT(L1) ] * (1 - muonSubtrFactor)

over the AK4 type-1 jets, `Jet` and the low-pT `CorrT1METJet`, as corrected (and in MC smeared /
varied) by pocket-coffea's JetsCalibrator, with corrected pT (muon subtracted) > 15 GeV and, for
`Jet`, EM fraction < 0.9. The L1 factor comes from the same JEC payload (tag of the chunk: MC tag,
or the data tag of the run era).

Lepton corrections (PROPAGATE_LEPTONS, False since 2026-12-17): the JERC type-1 recipe propagates jets
only, so the lepton scale corrections of the calibrators before it (Rochester, electron scale/smearing)
and their variations (MuonScale) are not propagated to the MET. Run 3 does the same with pocket-coffea's
METCalibrator (met_calibration.<year>.propagate_leptons: False). True restores the previous behaviour
(every Electron / Muon row, without identification or isolation).

Unclustered energy (MC, variations METUnclustUp/Down, PC_JEC_VARIATION=METUnclust): the recomputed
MET is shifted by +/- the NanoAOD unclustered-energy shift (MET_MetUnclustEnUpDeltaX/Y; the down
variation is the mirror image), on top of the nominal jets.

It replaces pocket-coffea's METCalibrator, which also starts from RawMET but uses an L1 factor of 1
(correct only for PUPPI jets) and returns the raw MET in data when apply_data is false.

Requires the recommended JECs to be reapplied to data as well (jets_calibration.apply_jec_Data),
so that `Jet` and `CorrT1METJet` carry the recommended payload in data and MC.

MET phi (XY) correction (JME, Run 2 UL): if params.met_xy_correction.apply and a file is given for the
year, the final type-1 MET (nominal and every variation) is corrected with the jsonpog corrections
{pt,phi}_metphicorr_pfmet_{data,mc}(met_pt, met_phi, npvs = PV_npvs, run). The correction removes the
phi modulation of the MET; it is a shift of the MET x/y components depending on the number of
primary vertices (and the run period in data), applied after the type-1 recomputation.

CALIBRATORS is the calibrator sequence to pass to the Configurator.
"""
import awkward as ak
import numpy as np

from pocket_coffea.lib.calibrators.calibrator import Calibrator
from pocket_coffea.lib.calibrators.common.common import JetsCalibrator, ElectronsScaleCalibrator
from pocket_coffea.lib.calibrators.legacy.legacy_calibrators import MuonsRochesterCalibrator
from pocket_coffea.lib.correction_cache import load_correction_set
from pocket_coffea.lib.jets import get_rho
from pocket_coffea.utils.utils import get_nano_version

T1_JET_PT_MIN = 15.0
T1_JET_EM_MAX = 0.9
T1_JET_TYPE = "AK4PFchs"                         # JEC payload of the type-1 jets (Run 2)
T1_COLLECTIONS = ("Jet", "CorrT1METJet")         # AK4 jets entering the type-1 MET
MET_UNCLUST_VARIATIONS = {"METUnclustUp": 1.0, "METUnclustDown": -1.0}   # sign of the NanoAOD shift
PROPAGATE_LEPTONS = False                        # lepton scale corrections in the MET (JERC recipe: no)


def _evaluate(corr, jets_flat, pt_raw_flat, rho_flat, run_flat):
    # "run": the Run 2 data JECs are one correction per year, binned in run number
    inputs = {"JetA": jets_flat.area, "JetEta": jets_flat.eta, "JetPt": pt_raw_flat, "Rho": rho_flat,
              "run": run_flat}
    return corr.evaluate(*[np.asarray(inputs[i.name], dtype=np.float64) for i in corr.inputs])


def _sum_xy(pt, phi, mask):
    px = ak.sum(ak.where(mask, pt * np.cos(phi), 0.0), axis=1)
    py = ak.sum(ak.where(mask, pt * np.sin(phi), 0.0), axis=1)
    return px, py


class METType1Calibrator(Calibrator):
    name = "met_type1_run2"
    has_variations = True
    isMC_only = False
    # Only existing fields: the CalibratorsManager cannot store originals of new fields
    calibrated_collections = ["MET.pt", "MET.phi"]

    def __init__(self, params, metadata, do_variations=True, **kwargs):
        super().__init__(params, metadata, do_variations, **kwargs)
        is_mc = str(metadata.get("isMC", False)).lower() in ("true", "1")
        # unclustered-energy variations only when requested (PC_JEC_VARIATION=METUnclust), MC only
        self._variations = list(MET_UNCLUST_VARIATIONS) if (do_variations and is_mc) else []

    def initialize(self, events):
        calib = self.params.jets_calibration.jet_types[T1_JET_TYPE][self.year]
        if self.isMC:
            tag = calib.jec_mc
        else:
            tag = calib.jec_data if isinstance(calib.jec_data, str) else calib.jec_data[self.metadata["era"]]
        cset = load_correction_set(calib.json_path)
        self.l1 = cset[f"{tag}_L1FastJet_{T1_JET_TYPE}"]
        full = f"{tag}_{calib.level}_{T1_JET_TYPE}"          # only for jets the JetsCalibrator did not touch
        self.l123 = cset.compound[full] if full in cset.compound.keys() else cset[full]
        self.rho = get_rho(events, get_nano_version(events, self.params, self.year))
        self.run = events.run
        self.xy_pt = self.xy_phi = None
        xy = self.params.get("met_xy_correction", None)
        if xy is not None and xy.get("apply", False) and self.year in xy.files:
            kind = "mc" if self.isMC else "data"
            xy_cset = load_correction_set(xy.files[self.year])
            self.xy_pt = xy_cset[f"pt_metphicorr_pfmet_{kind}"]
            self.xy_phi = xy_cset[f"phi_metphicorr_pfmet_{kind}"]
            self.npvs = np.asarray(ak.to_numpy(events.PV.npvs), dtype=np.float64)

    def type1_sum(self, jets):
        """sum over type-1 jets of (pT_L1L2L3 - pT_L1) * (1 - muonSubtrFactor), as (px, py)."""
        counts = ak.num(jets)
        flat = ak.flatten(jets)
        rho = ak.flatten(ak.broadcast_arrays(self.rho, jets.eta)[0])
        run = ak.flatten(ak.broadcast_arrays(self.run, jets.eta)[0])
        if "pt" in jets.fields and "rawFactor" in jets.fields:   # corrected by the JetsCalibrator
            pt_corr = jets.pt
            pt_raw = jets.pt * (1.0 - jets.rawFactor)
        else:                                                     # e.g. CorrT1METJet left uncalibrated
            pt_raw = jets.rawPt
            pt_corr = pt_raw * ak.unflatten(_evaluate(self.l123, flat, ak.flatten(pt_raw), rho, run), counts)
        l1 = ak.unflatten(_evaluate(self.l1, flat, ak.flatten(pt_raw), rho, run), counts)
        nomu = 1.0 - jets.muonSubtrFactor
        pt_corr_nomu = pt_corr * nomu
        delta = pt_corr_nomu - pt_raw * l1 * nomu
        mask = pt_corr_nomu > T1_JET_PT_MIN
        if "chEmEF" in jets.fields and "neEmEF" in jets.fields:
            mask = mask & ((jets.chEmEF + jets.neEmEF) < T1_JET_EM_MAX)
        return _sum_xy(delta, jets.phi, mask)

    def xy_correct(self, pt, phi):
        """MET phi (XY) correction of the type-1 MET (pt, phi), per event."""
        pt = np.minimum(np.asarray(ak.to_numpy(pt), dtype=np.float64), 6499.0)    # inside the input range
        phi = np.clip(np.asarray(ak.to_numpy(phi), dtype=np.float64), -3.1499, 3.1499)
        run = np.asarray(ak.to_numpy(self.run), dtype=np.float64)
        args = (pt, phi, self.npvs, run)
        return self.xy_pt.evaluate(*args), self.xy_phi.evaluate(*args)

    def calibrate(self, events, orig_colls, variation, already_applied_calibrators=None):
        raw = events["RawMET"]
        mx = raw.pt * np.cos(raw.phi)
        my = raw.pt * np.sin(raw.phi)
        for coll in T1_COLLECTIONS:
            if coll in events.fields:
                dx, dy = self.type1_sum(events[coll])
                mx, my = mx - dx, my - dy
        for coll in ("Electron", "Muon") if PROPAGATE_LEPTONS else ():   # lepton scale corrections
            key = f"{coll}.pt"
            if key in orig_colls:
                lep = events[coll]
                dx, dy = _sum_xy(lep.pt - orig_colls[key], lep.phi, ak.ones_like(lep.pt, dtype=bool))
                mx, my = mx - dx, my - dy
        sign = MET_UNCLUST_VARIATIONS.get(variation)
        if sign is not None:                                     # unclustered energy, +/- the NanoAOD shift
            met = events["MET"]
            mx = mx + sign * met.MetUnclustEnUpDeltaX
            my = my + sign * met.MetUnclustEnUpDeltaY
        pt, phi = np.hypot(mx, my), np.arctan2(my, mx)
        if self.xy_pt is not None:                               # MET phi (XY) correction, last
            pt, phi = self.xy_correct(pt, phi)
        return {"MET.pt": pt, "MET.phi": phi}


# Default pocket-coffea sequence with the Run 2 type-1 MET recomputation in place of METCalibrator,
# and the Rochester corrections (UL) in place of the Run 3 muon scale/resolution, which is off for Run 2
CALIBRATORS = [JetsCalibrator, ElectronsScaleCalibrator, MuonsRochesterCalibrator, METType1Calibrator]

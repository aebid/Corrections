"""MuonEnergyScaleProducer.getP4Variations in its two modes, on a small NanoAOD-like dataframe.

Default: one combined source ScaRe; corrections.muScaRe.split_scale_resolution: true gives MuScale
and MuRes. Checked through the Python/RDF wiring the analyses use (the vector getES, the JIT enum
names, the nano and the beam-spot-constrained (VXBS) inputs), for MC and data: the registered
sources, the shifted columns, ScaRe = MuScale + MuRes per muon, muons that fail the ID left
unchanged, and no NaN for a muon with pt = 0. Needs the analysis environment (ROOT, correctionlib,
FLAF_PATH).
"""

import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

# The producer finds its JSON files and FLAF's headers under ANALYSIS_PATH. A temporary
# ANALYSIS_PATH with Corrections -> this repository and FLAF -> FLAF_PATH makes the test use this
# repository's code and data, whatever analysis checkout the environment points at.
repo = os.path.dirname(os.path.abspath(__file__))
_tmp_ana = tempfile.mkdtemp(prefix="muscare_producer_test_")
os.symlink(repo, os.path.join(_tmp_ana, "Corrections"))
os.symlink(os.environ["FLAF_PATH"], os.path.join(_tmp_ana, "FLAF"))
_analysis_path = os.environ.get("ANALYSIS_PATH")
os.environ["ANALYSIS_PATH"] = _tmp_ana
_sys_path = list(sys.path)
sys.path = [p for p in sys.path if os.path.abspath(p or ".") != repo]
sys.path.insert(0, _tmp_ana)

import ROOT

from Corrections.CorrectionsCore import (
    campaign_names,
    central,
    getScales,
    getSystName,
    nano,
)
from Corrections.MuonEnergyScale_corr import MuonEnergyScaleProducer

sys.path = _sys_path

CAMPAIGN = campaign_names["Run3_2022EE"]
N_EVENTS = 40
LV = "ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<double>>"
BSC = "bsConstrainedPt"
# per muon: pt (nano), eta, phi, charge, nTrackerLayers, looseId. The third muon fails the ID;
# the fourth is below the 20 GeV threshold of the corrections. pt grows with the event number, so
# every event tests other values (and other random numbers of the smearing).
MUONS = [
    (45.0, 0.43, 0.31, 1, 12, True),
    (31.0, -1.57, 2.47, -1, 10, True),
    (60.0, 1.10, -0.70, 1, 13, False),
    (12.0, 0.82, 0.05, -1, 12, True),
]
_REL = 1e-6


def _setup_root():
    for flag in subprocess.run(
        ["correction", "config", "--cflags"], capture_output=True, text=True, check=True
    ).stdout.split():
        if flag.startswith("-I"):
            ROOT.gInterpreter.AddIncludePath(flag[2:])
    # the provider relies on the FLAF types, declared before it as in the analyses
    ROOT.gInterpreter.Declare(
        f'#include "{os.environ["FLAF_PATH"]}/include/AnalysisTools.h"'
    )


def _rvec(values, ctype):
    return f"ROOT::VecOps::RVec<{ctype}>{{ {', '.join(values)} }}"


def _frame(is_data):
    df = ROOT.RDataFrame(N_EVENTS)
    df = df.Define("event", "(ULong64_t)(1000 + 37 * rdfentry_)")
    df = df.Define("luminosityBlock", "(UInt_t)(11 + rdfentry_)")
    df = df.Define("isData", "true" if is_data else "false")
    nano_p4, bsc_p4 = [], []
    for i, (pt, eta, phi, _, _, _) in enumerate(MUONS):
        pt_expr = f"({pt} + 0.37 * rdfentry_)"
        nano_p4.append(f"{LV}({pt_expr}, {eta}, {phi}, 0.10566)")
        # the beam-spot-constrained pt is a little different; for the first muon of every fifth
        # event the fit failed (pt = 0) although the muon passes the ID
        bsc_pt = (
            f"(rdfentry_ % 5 == 0 ? 0. : {pt_expr} * 1.003)"
            if i == 0
            else f"({pt_expr} * 1.003)"
        )
        bsc_p4.append(f"{LV}({bsc_pt}, {eta}, {phi}, 0.10566)")
    df = df.Define(f"Muon_p4_{nano}", _rvec(nano_p4, LV))
    df = df.Define(f"Muon_p4_{BSC}", _rvec(bsc_p4, LV))
    df = df.Define("Muon_charge", _rvec([str(m[3]) for m in MUONS], "int"))
    df = df.Define(
        "Muon_nTrackerLayers", _rvec([str(m[4]) for m in MUONS], "unsigned char")
    )
    df = df.Define(
        "Muon_looseId", _rvec(["true" if m[5] else "false" for m in MUONS], "bool")
    )
    return df


def _pts(df, column):
    return [
        [p4.pt() for p4 in event]
        for event in df.Take[f"ROOT::VecOps::RVec<{LV}>"](column)
    ]


class TestMuonScaReProducer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _setup_root()
        cls.results = {}
        for split in (False, True):
            for is_data in (False, True):
                producer = MuonEnergyScaleProducer(
                    CAMPAIGN,
                    is_data,
                    nano,
                    apply_fsr_recovery=False,
                    split_scale_resolution=split,
                )
                df, source_dict = producer.getP4Variations(_frame(is_data), {})
                columns = {str(c) for c in df.GetColumnNames()}
                pts = {}
                for source in source_dict:
                    for scale in getScales(source):
                        syst = getSystName(source, scale)
                        pts[(syst, nano)] = _pts(df, f"Muon_p4_{syst}")
                        pts[(syst, BSC)] = _pts(df, f"Muon_p4_{syst}_{BSC}")
                cls.results[(split, is_data)] = (producer, source_dict, columns, pts)
                # the provider must outlive the dataframe it was used in: kept in results
        cls.inputs = {
            nano: _pts(_frame(False), f"Muon_p4_{nano}"),
            BSC: _pts(_frame(False), f"Muon_p4_{BSC}"),
        }

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(_tmp_ana, ignore_errors=True)
        if _analysis_path is not None:
            os.environ["ANALYSIS_PATH"] = _analysis_path

    def test_registered_sources(self):
        expected = {
            (False, False): [central, "ScaRe"],
            (True, False): [central, "MuScale", "MuRes"],
            (False, True): [central],
            (True, True): [central],
        }
        for key, sources in expected.items():
            _, source_dict, columns, _ = self.results[key]
            self.assertEqual(list(source_dict), sources, key)
            for source in sources:
                self.assertEqual(source_dict[source], ["Muon"])
                for scale in getScales(source):
                    syst = getSystName(source, scale)
                    for name in (
                        f"Muon_p4_{syst}",
                        f"Muon_p4_{syst}_delta",
                        f"Muon_p4_{syst}_{BSC}",
                    ):
                        self.assertIn(name, columns, key)

    def test_combined_is_the_sum_of_scale_and_resolution(self):
        combined = self.results[(False, False)][3]
        split = self.results[(True, False)][3]
        shifted, total = 0, 0
        for suffix in (nano, BSC):
            nominal = combined[(central, suffix)]
            self.assertEqual(nominal, split[(central, suffix)])
            for scale in ("Up", "Down"):
                for evt in range(N_EVENTS):
                    for i, nom in enumerate(nominal[evt]):
                        d_scale = split[(f"MuScale{scale}", suffix)][evt][i] - nom
                        d_resol = split[(f"MuRes{scale}", suffix)][evt][i] - nom
                        d_comb = combined[(f"ScaRe{scale}", suffix)][evt][i] - nom
                        self.assertAlmostEqual(
                            d_comb, d_scale + d_resol, delta=_REL * max(nom, 1.0)
                        )
                        if MUONS[i][5] and nom > 0:
                            total += 1
                            if abs(d_comb) > _REL * nom:
                                shifted += 1
        self.assertGreater(
            shifted, 0.8 * total, "the combined variation is not applied"
        )

    def test_muons_failing_the_id_are_unchanged(self):
        for key, (_, source_dict, _, pts) in self.results.items():
            for (syst, suffix), values in pts.items():
                for evt in range(N_EVENTS):
                    # unchanged up to the float of the provider's input (NanoAOD pt is a float)
                    ref = self.inputs[suffix][evt][2]
                    self.assertAlmostEqual(
                        values[evt][2], ref, delta=_REL * ref, msg=key
                    )

    def test_no_nan_and_zero_pt_stays_zero(self):
        for key, (_, _, _, pts) in self.results.items():
            for (syst, suffix), values in pts.items():
                for evt in range(N_EVENTS):
                    for i, pt in enumerate(values[evt]):
                        self.assertFalse(math.isnan(pt), (key, syst, suffix, evt, i))
                    if suffix == BSC and evt % 5 == 0:
                        self.assertEqual(values[evt][0], 0.0, (key, syst, evt))

    def test_data_is_scale_corrected_and_never_varied(self):
        for split in (False, True):
            _, source_dict, _, pts = self.results[(split, True)]
            self.assertEqual(list(source_dict), [central])
            for suffix in (nano, BSC):
                corrected = pts[(central, suffix)]
                changed = sum(
                    abs(corrected[evt][0] - self.inputs[suffix][evt][0]) > _REL
                    for evt in range(N_EVENTS)
                    if self.inputs[suffix][evt][0] > 0
                )
                self.assertGreater(
                    changed, 0, "the data scale correction is not applied"
                )


if __name__ == "__main__":
    unittest.main()

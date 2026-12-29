import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import ROOT


REPO_ROOT = Path(__file__).resolve().parents[1]
TEST_DATA_DIR = REPO_ROOT / "unitTests" / "test_files"
PYTHON2_FILE = TEST_DATA_DIR / "kin_disttest_mcme6A_local_localtest_py2_MAD_0.root"


class LocalSelectionTestConfig:
    def __init__(self, output_dir):
        self.analysis = "CCAntiNuE"
        self.playlist = "me6A_p8"
        self.ntuple_tag = "MAD"
        self.selection_tag = "localtest"
        self.output_dir = Path(output_dir)
        self.selection_script = REPO_ROOT / "selection" / "eventSelection.py"
        self.HISTS_TO_MAKE = [
            "Biased Neutrino Energy",
            "Reco Energy vs L/E",
        ]
        self.SELECTION_CUTS = {
            "Signal": [
                "NoCut",
                "HasNoBackExitingTracks",
                "HasTracks",
                "Vertex_Z",
                "Vertex_Apothem",
                "EMLikeTrackScore",
                "DSCalVisE",
                "ODCalVisE",
                "DeadTime",
                "Afterpulsing",
                "NonMIPClusFrac",
                "TransverseGapScore",
                "HasNoVertexMismatch",
                "StartPointVertexMultiplicity",
                "VertexTrackMultiplicity",
                "Etheta",
                "Eavail",
                "Pt",
                "MeanFrontdEdX",
            ],
            "dEdX": [
                "NoCut",
                "HasNoBackExitingTracks",
                "HasTracks",
                "Vertex_Z",
                "Vertex_Apothem",
                "EMLikeTrackScore",
                "DSCalVisE",
                "ODCalVisE",
                "DeadTime",
                "Afterpulsing",
                "NonMIPClusFrac",
                "TransverseGapScore",
                "HasNoVertexMismatch",
                "StartPointVertexMultiplicity",
                "VertexTrackMultiplicity",
                "Etheta",
                "Eavail",
                "Pt",
                "InverseMeanFrontdEdX",
            ],
        }
        self.KINEMATICS_CUTS = ["LeptonAngle"]

    @property
    def output_file(self):
        filename = "kin_disttest_mc{}_{}_{}_0.root".format(
            self.playlist, self.selection_tag, self.ntuple_tag
        )
        return self.output_dir / filename

    def run_selection(self):
        config = {
            "selection_script": str(self.selection_script),
            "selection_args": [
                "--playlist",
                self.playlist,
                "--mc_only",
                "--test",
                "--ntuple_tag",
                self.ntuple_tag,
                "--selection_tag",
                self.selection_tag,
                "--output",
                str(self.output_dir),
            ],
            "hists_to_make": self.HISTS_TO_MAKE,
            "selection_cuts": self.SELECTION_CUTS,
            "kinematics_cuts": self.KINEMATICS_CUTS,
        }
        bootstrap = """
import json
import os
import runpy
import sys

settings = json.loads(os.environ["CCNUE_SELECTION_TEST_CONFIG"])
import config.CutConfig as cut_config
import config.PlotConfig as plot_config

cut_config.SAMPLE_CUTS = settings["selection_cuts"]
cut_config.KINEMATICS_CUTS = settings["kinematics_cuts"]
plot_config.HISTS_TO_MAKE = settings["hists_to_make"]
sys.argv = [settings["selection_script"], *settings["selection_args"]]
runpy.run_path(settings["selection_script"], run_name="__main__")
"""
        environment = os.environ.copy()
        config_dir = REPO_ROOT / "configs" / self.analysis
        environment["CCNUEROOT"] = str(REPO_ROOT)
        environment["CCNuEConfig"] = self.analysis
        environment["CONFIGPATH"] = str(config_dir)
        environment["PYTHONPATH"] = os.pathsep.join(
            [str(config_dir), str(REPO_ROOT), environment.get("PYTHONPATH", "")]
        )
        environment["CCNUE_SELECTION_TEST_CONFIG"] = json.dumps(config)
        subprocess.run(
            [sys.executable, "-c", bootstrap],
            cwd=str(REPO_ROOT),
            env=environment,
            check=True,
        )
        return self.output_file


def _histograms_in(directory, prefix=""):
    histograms = {}
    for key in directory.GetListOfKeys():
        obj = key.ReadObj()
        name = "/".join(part for part in (prefix, key.GetName()) if part)
        if obj.InheritsFrom("TDirectory"):
            histograms.update(_histograms_in(obj, name))
        elif obj.InheritsFrom("TH1"):
            histograms[name] = obj
    return histograms


def _same_binning(left, right):
    if left.GetDimension() != right.GetDimension():
        return False
    axes = (
        (left.GetXaxis(), right.GetXaxis()),
        (left.GetYaxis(), right.GetYaxis()),
        (left.GetZaxis(), right.GetZaxis()),
    )[: left.GetDimension()]
    for left_axis, right_axis in axes:
        if left_axis.GetNbins() != right_axis.GetNbins():
            return False
        if left_axis.GetXmin() != right_axis.GetXmin():
            return False
        if left_axis.GetXmax() != right_axis.GetXmax():
            return False
        for bin_number in range(1, left_axis.GetNbins() + 1):
            if left_axis.GetBinLowEdge(bin_number) != right_axis.GetBinLowEdge(bin_number):
                return False
    return left.GetNcells() == right.GetNcells()


def _record_mismatch(summary, detail):
    summary[0] += 1
    if len(summary[1]) < 8:
        summary[1].append(detail)


class TestLocalSelectionHistograms(unittest.TestCase):
    def open_root_file(self, path):
        self.assertTrue(path.is_file(), "Missing ROOT file: {}".format(path))
        root_file = ROOT.TFile.Open(str(path), "READ")
        self.assertIsNotNone(root_file, "Could not open ROOT file: {}".format(path))
        self.assertFalse(root_file.IsZombie(), "Invalid ROOT file: {}".format(path))
        self.addCleanup(root_file.Close)
        return root_file

    def _assert_common_histogram_integrals_match(self):
        mismatches = [0, []]
        for name in self.common_histogram_names:
            left = self.py3_histograms[name]
            right = self.py2_histograms[name]
            left_integral = left.Integral()
            right_integral = right.Integral()
            if left_integral != right_integral:
                _record_mismatch(
                    mismatches,
                    "{}: {} != {}".format(name, left_integral, right_integral),
                )
        self.assertEqual(
            mismatches[0],
            0,
            "{} histogram integrals differ (examples: {})".format(
                mismatches[0], mismatches[1]
            ),
        )

    def _assert_common_histogram_bin_contents_match(self):
        mismatches = [0, []]
        for name in self.common_histogram_names:
            left = self.py3_histograms[name]
            right = self.py2_histograms[name]
            if not _same_binning(left, right):
                _record_mismatch(mismatches, "{}: binning differs".format(name))
                continue
            for bin_number in range(left.GetNcells()):
                left_content = left.GetBinContent(bin_number)
                right_content = right.GetBinContent(bin_number)
                if left_content != right_content:
                    _record_mismatch(
                        mismatches,
                        "{} bin {}: {} != {}".format(
                            name, bin_number, left_content, right_content
                        ),
                    )
        self.assertEqual(
            mismatches[0],
            0,
            "{} histogram bins differ (examples: {})".format(
                mismatches[0], mismatches[1]
            ),
        )

    def _assert_common_histogram_vertical_error_bands_match(self):
        mismatches = [0, []]
        for name in self.common_histogram_names:
            left = self.py3_histograms[name]
            right = self.py2_histograms[name]
            left_names = set(str(band) for band in left.GetVertErrorBandNames())
            right_names = set(str(band) for band in right.GetVertErrorBandNames())
            if left_names != right_names:
                _record_mismatch(
                    mismatches,
                    "{} vertical bands differ: Python 3 only={}, Python 2 only={}".format(
                        name,
                        sorted(left_names - right_names)[:5],
                        sorted(right_names - left_names)[:5],
                    ),
                )
            for band_name in sorted(left_names & right_names):
                left_band = left.GetVertErrorBand(band_name)
                right_band = right.GetVertErrorBand(band_name)
                left_count = left_band.GetNHists()
                right_count = right_band.GetNHists()
                if left_count != right_count:
                    _record_mismatch(
                        mismatches,
                        "{} {} universe counts: {} != {}".format(
                            name, band_name, left_count, right_count
                        ),
                    )
                for universe in range(min(left_count, right_count)):
                    left_hist = left_band.GetHist(universe)
                    right_hist = right_band.GetHist(universe)
                    if not _same_binning(left_hist, right_hist):
                        _record_mismatch(
                            mismatches,
                            "{} {} universe {} binning differs".format(
                                name, band_name, universe
                            ),
                        )
                        continue
                    for bin_number in range(left_hist.GetNcells()):
                        left_content = left_hist.GetBinContent(bin_number)
                        right_content = right_hist.GetBinContent(bin_number)
                        if left_content != right_content:
                            _record_mismatch(
                                mismatches,
                                "{} {} universe {} bin {}: {} != {}".format(
                                    name,
                                    band_name,
                                    universe,
                                    bin_number,
                                    left_content,
                                    right_content,
                                ),
                            )
        self.assertEqual(
            mismatches[0],
            0,
            "{} vertical error-band differences (examples: {})".format(
                mismatches[0], mismatches[1]
            ),
        )

    def test_selection_histograms_match_python2_regression(self):
        output_dir = tempfile.TemporaryDirectory()
        self.addCleanup(output_dir.cleanup)
        selection = LocalSelectionTestConfig(output_dir.name)
        generated_file = selection.run_selection()
        self.assertTrue(
            generated_file.is_file(),
            "Selection did not create ROOT file: {}".format(generated_file),
        )

        py3_file = self.open_root_file(generated_file)
        py2_file = self.open_root_file(PYTHON2_FILE)
        self.py3_histograms = _histograms_in(py3_file)
        self.py2_histograms = _histograms_in(py2_file)
        self.common_histogram_names = sorted(
            set(self.py3_histograms) & set(self.py2_histograms)
        )
        self.assertTrue(
            self.common_histogram_names,
            "No common histograms found between generated selection and regression",
        )

        comparisons = (
            ("integrals", self._assert_common_histogram_integrals_match),
            ("bin contents", self._assert_common_histogram_bin_contents_match),
            (
                "vertical error bands",
                self._assert_common_histogram_vertical_error_bands_match,
            ),
        )
        for name, compare in comparisons:
            with self.subTest(comparison=name):
                compare()


if __name__ == "__main__":
    unittest.main(verbosity=2)

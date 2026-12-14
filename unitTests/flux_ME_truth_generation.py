import unittest
import contextlib
import argparse
import sys
import flux_studies.compute_flux as compute_flux
import ROOT
import os
from unitTests.ContextCapture import capture_c_output

# import PyCintex
import PlotUtils.LoadPlotUtilsLib

ROOT.TH1.AddDirectory(False)
REPO_PATH = os.getenv("CCNUEROOT") + "/"
FLUX_PATH = "/cvmfs/minerva.opensciencegrid.org/minerva/CentralizedFluxAndReweightFiles/MATFluxAndReweightFiles/flux/"


class TestFluxGeneration(unittest.TestCase):
    def generateME5AFlux(self, flavor, particleType, test=False):
        # Capture setup and calculation output so it cannot disrupt unittest's progress line.
        # with capture_c_output():
        calculator = compute_flux.FluxCalculator(
            hc=compute_flux.HornCurrent.RHC,
            chan=compute_flux.InteractionChannel.Tot,
            nucleus=compute_flux.TargetNucleus.C12,
            nucleon=None,
            testing=test,
            nu_flavor=flavor,
            nu_helicity=particleType,
            playlist="me5A",
            filelist=REPO_PATH + "file_option/playlist_mcme5Ap8.txt",
            use_meta_tree=True,
            max_pot_testing=1e19,
            calc_errors=True,
            n_universes=1000,
            use_ppfx=True,
            beam_universe_offset=677,
            source_pot_csv=REPO_PATH + "flux_studies/assets/LE_pulls.csv",
            common_me_pot_csv=REPO_PATH + "flux_studies/assets/ME_pulls.csv",
            source_pot_response=0.02,
            target_pot_response=0.02,
        )
        ROOT.gROOT.SetBatch(True)
        calculator.CalculateFlux()

        return calculator.histos["flux_E_cvweighted"]

    # Test the generation of the ME5A nue flux.
    def test_01_ME5A_production_nue_flux_generation(self):
        for particleType in [
            compute_flux.NeutrinoHelicity.PARTICLE,
            compute_flux.NeutrinoHelicity.ANTIPARTICLE,
        ]:
            with self.subTest(particleType=particleType):
                pdg = 12
                sign = (
                    "-"
                    if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE
                    else ""
                )
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A.root"

                mnvh1_truth_flux = FLUX_PATH + fname
                self.assertTrue(os.path.exists(mnvh1_truth_flux))

                mnvh1_truth_flux_hist = ROOT.TFile.Open(mnvh1_truth_flux).Get(
                    "flux_E_cvweighted"
                )

                self.assertTrue(mnvh1_truth_flux_hist.GetEntries() > 0)
                self.assertTrue(
                    mnvh1_truth_flux_hist.HasVertErrorBand("Flux_BeamFocus")
                )

                mnvh1_test_flux = self.generateME5AFlux(
                    compute_flux.NeutrinoFlavor.e, particleType, test=False
                )

                self.assertIsNotNone(mnvh1_test_flux)

                self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
                self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))

                self.assertEqual(
                    mnvh1_test_flux.GetNbinsX(), mnvh1_truth_flux_hist.GetNbinsX()
                )

                for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetBinContent(i),
                            mnvh1_truth_flux_hist.GetBinContent(i),
                        )

                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                            mnvh1_truth_flux_hist.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                        )

    # Test the generation of the ME5A numu flux.
    def test_02_ME5A_production_numu_flux_generation(self):
        for particleType in [
            compute_flux.NeutrinoHelicity.PARTICLE,
            compute_flux.NeutrinoHelicity.ANTIPARTICLE,
        ]:
            with self.subTest(particleType=particleType):
                pdg = 14
                sign = (
                    "-"
                    if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE
                    else ""
                )
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A.root"

                mnvh1_truth_flux = FLUX_PATH + fname
                self.assertTrue(os.path.exists(mnvh1_truth_flux))

                mnvh1_truth_flux_hist = ROOT.TFile.Open(mnvh1_truth_flux).Get(
                    "flux_E_cvweighted"
                )

                self.assertTrue(mnvh1_truth_flux_hist.GetEntries() > 0)
                self.assertTrue(
                    mnvh1_truth_flux_hist.HasVertErrorBand("Flux_BeamFocus")
                )

                mnvh1_test_flux = self.generateME5AFlux(
                    compute_flux.NeutrinoFlavor.mu, particleType, test=False
                )

                self.assertIsNotNone(mnvh1_test_flux)

                self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
                self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))

                self.assertEqual(
                    mnvh1_test_flux.GetNbinsX(), mnvh1_truth_flux_hist.GetNbinsX()
                )

                for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetBinContent(i),
                            mnvh1_truth_flux_hist.GetBinContent(i),
                        )

                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                            mnvh1_truth_flux_hist.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                        )


if __name__ == "__main__":
    unittest.main(verbosity=2)

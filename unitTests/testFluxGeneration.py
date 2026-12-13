import unittest
import contextlib
import argparse
import sys
import flux_studies.compute_flux as compute_flux
import ROOT
import os
from unitTests.ContextCapture import capture_c_output

ROOT.gSystem.Load("libFluxLoop.so")
# import PyCintex
import PlotUtils.LoadPlotUtilsLib

ROOT.TH1.AddDirectory(False)
REPO_PATH = os.getenv("CCNUEROOT")+"/"
FLUX_PATH = "/cvmfs/minerva.opensciencegrid.org/minerva/CentralizedFluxAndReweightFiles/MATFluxAndReweightFiles/flux/"
SKIP_SLOW = False
SKIP_REGRESSION = True

class TestME5AFluxGeneration(unittest.TestCase):
    def generateRHCFlux(self,flavor,particleType,test=False):
        # Capture setup and calculation output so it cannot disrupt unittest's progress line.
        #with capture_c_output():
        calculator = compute_flux.FluxCalculator(
            hc=compute_flux.HornCurrent.RHC,
            chan=compute_flux.InteractionChannel.Tot,
            nucleus=compute_flux.TargetNucleus.C12,
            nucleon=None,
            testing=test,
            nu_flavor=flavor,
            nu_helicity=particleType,
            playlist="me5A",
            filelist=REPO_PATH+"file_option/playlist_mcme5Ap8.txt",
            use_meta_tree=True,
            max_pot_testing=1e19,
            calc_errors=True,
            n_universes=1000,
            use_ppfx=True,
            beam_universe_offset=677,
            flat_beamfocus_csv=REPO_PATH+"flux_studies/flat_beamfocus_outputs_FV/RHC/flat_beamfocus_RHC.csv",
            beamfocus_response_file=REPO_PATH+"flux_studies/LE_BeamFocus_universes_nue.root",
            source_pot_csv=REPO_PATH+"flux_studies/LE_BeamFocus_dial_pulls_1000.csv",
            common_me_pot_csv=REPO_PATH+"flux_studies/ME_BeamFocus_dial_pulls_1000.csv",
            source_pot_response=0.02,
            target_pot_response=0.02
        )
        ROOT.gROOT.SetBatch(True)
        calculator.CalculateFlux()

        return calculator.histos["flux_E_cvweighted"]

    # Test that the truth flux files exist and have entries. '01' indicates this is the first test in the suite. 
    # This test is only used to verify the presence of the truth flux files, which are only used for reference in tests for 
    # full flux generation, which are very slow.
    @unittest.skipIf(SKIP_SLOW, "Skipped because --skip-slow was passed")
    def test_01_truth_flux_files(self):
        for particleType in [compute_flux.NeutrinoHelicity.PARTICLE, compute_flux.NeutrinoHelicity.ANTIPARTICLE]:
            for flavor in [compute_flux.NeutrinoFlavor.e, compute_flux.NeutrinoFlavor.mu]:
                pdg = 12 if flavor == compute_flux.NeutrinoFlavor.e else 14
                sign = '-' if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE else ''
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A.root"

                mnvh1_truth_flux = FLUX_PATH + fname
                with self.subTest(fname=fname):
                    self.assertTrue(os.path.exists(mnvh1_truth_flux))
                    mnvh1_truth_flux_hist = ROOT.TFile.Open(mnvh1_truth_flux).Get("flux_E_cvweighted")
                    self.assertTrue(mnvh1_truth_flux_hist.GetEntries() > 0)

    # Test a fast generation of the ME5A nue flux against a known working reference. '02' indicates this is the second test in the suite.
    @unittest.skipIf(SKIP_REGRESSION, "Skipped because --run-regression was not passed")
    def test_02_ME5A_regression_nue_flux_generation(self):
        for particleType in [compute_flux.NeutrinoHelicity.PARTICLE, compute_flux.NeutrinoHelicity.ANTIPARTICLE]:
            with self.subTest(particleType=particleType):
                pdg = 12
                sign = '-' if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE else ''
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A_regression.root"

                self.assertTrue(os.path.exists(fname))
                mnvh1_regression_flux = ROOT.TFile.Open(fname).Get("flux_E_cvweighted")
                mnvh1_test_flux = self.generateRHCFlux(compute_flux.NeutrinoFlavor.e, particleType, test=True)

                self.assertIsNotNone(mnvh1_test_flux)
                self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
                with self.subTest(fname=fname):
                    self.assertEqual(mnvh1_test_flux.GetEntries(), mnvh1_regression_flux.GetEntries())

                self.assertEqual(mnvh1_test_flux.GetNbinsX(), mnvh1_regression_flux.GetNbinsX())
                self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))
                self.assertTrue(mnvh1_regression_flux.HasVertErrorBand("Flux_BeamFocus"))

                for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
                    with self.subTest(i=i):
                        self.assertEqual(mnvh1_test_flux.GetBinContent(i), mnvh1_regression_flux.GetBinContent(i))

                    with self.subTest(i=i):
                        self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i),
                            mnvh1_regression_flux.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i))

                    with self.subTest(i=i):
                        self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists(),
                            mnvh1_regression_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists())
    
                    for h in range(0, mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists()):
                        with self.subTest(i=i, h=h):
                            self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetHistogram(h).GetBinContent(i),
                                mnvh1_regression_flux.GetVertErrorBand("Flux_BeamFocus").GetHistogram(h).GetBinContent(i))

    # Test the generation of the ME5A nue flux. '02' indicates this is the second test in the suite.
    @unittest.skipIf(SKIP_SLOW, "Skipped because --skip-slow was passed")
    def test_03_ME5A_production_nue_flux_generation(self):
        for particleType in [compute_flux.NeutrinoHelicity.PARTICLE, compute_flux.NeutrinoHelicity.ANTIPARTICLE]:
            with self.subTest(particleType=particleType):
                pdg = 12
                sign = '-' if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE else ''
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A.root"

                mnvh1_truth_flux = FLUX_PATH + fname
                mnvh1_truth_flux_hist = ROOT.TFile.Open(mnvh1_truth_flux).Get("flux_E_cvweighted")

                mnvh1_test_flux = self.generateRHCFlux(compute_flux.NeutrinoFlavor.e, particleType,test=False)

                self.assertIsNotNone(mnvh1_test_flux)
                self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
                with self.subTest(fname=fname):
                    self.assertEqual(mnvh1_test_flux.GetEntries(), mnvh1_truth_flux_hist.GetEntries())

                self.assertEqual(mnvh1_test_flux.GetNbinsX(), mnvh1_truth_flux_hist.GetNbinsX())
                self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))
                self.assertTrue(mnvh1_truth_flux_hist.HasVertErrorBand("Flux_BeamFocus"))

                for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
                    with self.subTest(i=i):
                        self.assertEqual(mnvh1_test_flux.GetBinContent(i), mnvh1_truth_flux_hist.GetBinContent(i))

                    # with self.subTest(i=i):
                    #     self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i),
                    #         mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i))

                    with self.subTest(i=i):
                        self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists(),
                            mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetNHists())
    
                    # for h in range(0, mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists()):
                    #     with self.subTest(i=i, h=h):
                    #         self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetHist(h).GetBinContent(i),
                    #             mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetHist(h).GetBinContent(i))

    # Test the generation of the ME5A numu flux. '03' indicates this is the third test in the suite.
    # @unittest.skipIf(SKIP_SLOW, "Skipped because --skip-slow was passed")
    # def test_04_ME5A_production_numu_flux_generation(self):
    #     for particleType in [compute_flux.NeutrinoHelicity.PARTICLE, compute_flux.NeutrinoHelicity.ANTIPARTICLE]:
    #         with self.subTest(particleType=particleType):
    #             pdg = 14
    #             sign = '-' if particleType == compute_flux.NeutrinoHelicity.ANTIPARTICLE else ''
    #             fname = f"flux-gen2thin-pdg{sign}{pdg}-minervame5A.root"

    #             mnvh1_truth_flux = FLUX_PATH + fname
    #             mnvh1_truth_flux_hist = ROOT.TFile.Open(mnvh1_truth_flux).Get("flux_E_cvweighted")

    #             mnvh1_test_flux = self.generateRHCFlux(compute_flux.NeutrinoFlavor.mu, particleType)

    #             self.assertIsNotNone(mnvh1_test_flux)
    #             self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
    #             with self.subTest(fname=fname):
    #                 self.assertEqual(mnvh1_test_flux.GetEntries(), mnvh1_truth_flux_hist.GetEntries())

    #             self.assertEqual(mnvh1_test_flux.GetNbinsX(), mnvh1_truth_flux_hist.GetNbinsX())
    #             self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))
    #             self.assertTrue(mnvh1_truth_flux_hist.HasVertErrorBand("Flux_BeamFocus"))

    #             for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
    #                 with self.subTest(i=i):
    #                     self.assertEqual(mnvh1_test_flux.GetBinContent(i), mnvh1_truth_flux_hist.GetBinContent(i))

    #                 with self.subTest(i=i):
    #                     self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i),
    #                         mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetBinContent(i))

    #                 with self.subTest(i=i):
    #                     self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists(),
    #                         mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetNHists())
    
    #                 for h in range(0, mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists()):
    #                     with self.subTest(i=i, h=h):
    #                         self.assertEqual(mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetHist(h).GetBinContent(i),
    #                             mnvh1_truth_flux_hist.GetVertErrorBand("Flux_BeamFocus").GetHist(h).GetBinContent(i))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-slow", action="store_true", help="Skip slow tests")
    parser.add_argument("--run-regression", action="store_true", help="Run regression tests")
    args, remaining = parser.parse_known_args()

    SKIP_SLOW = args.skip_slow
    SKIP_REGRESSION = not args.run_regression

    unittest.main(verbosity=2)
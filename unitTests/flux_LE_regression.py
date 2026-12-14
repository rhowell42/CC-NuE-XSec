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
    def generateLE5Flux(self, flavor, particleType, test=False):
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
            playlist="le5",
            filelist=REPO_PATH + "file_option/playlist_mcle5p8.txt",
            use_meta_tree=True,
            max_pot_testing=1e19,
            calc_errors=True,
            n_universes=1000,
            use_ppfx=True,
            beam_universe_offset=811,
            flat_beamfocus_csv=REPO_PATH
            + "flux_studies/flat_beamfocus_outputs_FV/RHC/flat_beamfocus_RHC.csv",
            beamfocus_response_file=REPO_PATH
            + "flux_studies/LE_BeamFocus_universes_nue.root",
            source_pot_csv=REPO_PATH + "flux_studies/assets/LE_pulls.csv",
            common_me_pot_csv=REPO_PATH + "flux_studies/assets/ME_pulls.csv",
            source_pot_response=0.02,
            target_pot_response=0.02,
        )
        ROOT.gROOT.SetBatch(True)
        calculator.CalculateFlux()

        return calculator.histos["flux_E_cvweighted"]

    # Test a fast generation of the LE5 nue flux against a known working reference.
    def test_01_LE5_regression_nue_flux_generation(self):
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
                fname = f"flux-gen2thin-pdg{sign}{pdg}-minerva5_regression.root"

                self.assertTrue(os.path.exists(fname))
                mnvh1_regression_flux = ROOT.TFile.Open(fname).Get("flux_E_cvweighted")
                mnvh1_test_flux = self.generateLE5Flux(
                    compute_flux.NeutrinoFlavor.e, particleType, test=True
                )

                self.assertIsNotNone(mnvh1_test_flux)
                self.assertTrue(mnvh1_test_flux.GetEntries() > 0)
                with self.subTest(fname=fname):
                    self.assertEqual(
                        mnvh1_test_flux.GetEntries(), mnvh1_regression_flux.GetEntries()
                    )

                self.assertEqual(
                    mnvh1_test_flux.GetNbinsX(), mnvh1_regression_flux.GetNbinsX()
                )
                self.assertTrue(mnvh1_test_flux.HasVertErrorBand("Flux_BeamFocus"))
                self.assertTrue(
                    mnvh1_regression_flux.HasVertErrorBand("Flux_BeamFocus")
                )

                for i in range(1, mnvh1_test_flux.GetNbinsX() + 1):
                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetBinContent(i),
                            mnvh1_regression_flux.GetBinContent(i),
                        )

                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetBinContent(i),
                            mnvh1_regression_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetBinContent(i),
                        )

                    with self.subTest(i=i):
                        self.assertEqual(
                            mnvh1_test_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                            mnvh1_regression_flux.GetVertErrorBand(
                                "Flux_BeamFocus"
                            ).GetNHists(),
                        )

                    for h in range(
                        0,
                        mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus").GetNHists(),
                    ):
                        with self.subTest(i=i, h=h):
                            self.assertEqual(
                                mnvh1_test_flux.GetVertErrorBand("Flux_BeamFocus")
                                .GetHistogram(h)
                                .GetBinContent(i),
                                mnvh1_regression_flux.GetVertErrorBand("Flux_BeamFocus")
                                .GetHistogram(h)
                                .GetBinContent(i),
                            )


if __name__ == "__main__":
    unittest.main(verbosity=2)

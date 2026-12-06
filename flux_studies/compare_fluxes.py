#!/bin/env python
"""
compare_flux.py:
 Calculate the flux for a variety of beam configurations.

 For an example of how to extend this work
 and make other flux-related plots, see
 Ana/CCNuE/macros/flux/nue_flux_LE.py.
"""
import sys
import random
import array
import numbers
import os.path
import optparse
import ROOT

ROOT.gSystem.Load("libFluxLoop.so")
# import PyCintex
import PlotUtils.LoadPlotUtilsLib

# import PlotUtils.MinervaStyle
ROOT.TH1.AddDirectory(False)

FHC_PLAYLISTS = ["1A", "1B", "1C", "1D", "1E", "1F", "1G", "1L", "1M", "1N", "1O", "1P"]
RHC_PLAYLISTS = ["5A", "6A", "6B", "6C", "6D", "6E", "6F", "6G", "6H", "6I", "6J"]

existing_flux_path = "/exp/minerva/app/users/rhowell/AL9_test/opt/lib/data/flux/"
cvweighted_weighted_prefix = "flux-gen2thin-pdg"
unweighted_prefix = "flux-g4numiv6-pdg"

unweighted_hist_name = "flux_E_unweighted"
cvweighted_hist_name = "flux_E_cvweighted"

generated_flux_path = "/exp/minerva/data/users/rhowell/flux_studies/"
generated_prefix = "ME"


def getHistogram(file_path, hist_name):
    if os.path.isfile(file_path):
        f = ROOT.TFile.Open(file_path)
        if not f or f.IsZombie():
            raise RuntimeError("Could not open " + file_path)

        h = f.Get(hist_name)
        if not h:
            raise RuntimeError(
                "Could not find hist {} in {}".format(hist_name, file_path)
            )

        ret_hist = h.Clone()
        f.Close()

        print("Type {}: {}".format(file_path, type(ret_hist)))

        return ret_hist
    else:
        print("Couldn't find {}".format(file_path))
        return None


def plotHistogram(histogram, name):
    c = ROOT.TCanvas()
    hist = histogram.Clone()
    cv = histogram.GetCVHistoWithStatError()
    hist.DivideSingle(hist, cv)
    hist.SetTitle(name)
    # hist.GetVertErrorBand("Flux").DrawAll("HIST",True)
    hist.Draw("HIST")
    c.Print("{}.png".format(name.replace(" ", "")))


for playlist in FHC_PLAYLISTS:
    for pdg in [12, -12, 14, -14]:
        cvweighted_filename = (
            existing_flux_path
            + cvweighted_weighted_prefix
            + "{}-minervame{}.root".format(str(pdg), playlist)
        )
        unweighted_filename = (
            existing_flux_path
            + unweighted_prefix
            + "{}-minervame{}.root".format(str(pdg), playlist)
        )
        generated_filename = (
            generated_flux_path
            + generated_prefix
            + "{}_{}.root".format(playlist, str(pdg))
        )

        cvweighted_flux_hist = getHistogram(cvweighted_filename, cvweighted_hist_name)
        unweighted_flux_hist = getHistogram(unweighted_filename, unweighted_hist_name)

        cvweighted_generated_flux_hist = getHistogram(
            generated_filename, cvweighted_hist_name
        )
        unweighted_generated_flux_hist = getHistogram(
            generated_filename, unweighted_hist_name
        )

        if cvweighted_flux_hist is not None and unweighted_flux_hist is not None:
            cvweighted_ratio = cvweighted_flux_hist.Clone()
            unweighted_ratio = unweighted_flux_hist.Clone()

            cvweighted_ratio.Divide(cvweighted_ratio, cvweighted_generated_flux_hist)
            unweighted_ratio.Divide(unweighted_ratio, unweighted_generated_flux_hist)

            flux_ratio = cvweighted_flux_hist.Clone()
            flux_ratio.Divide(flux_ratio, unweighted_flux_hist)

            generated_ratio = cvweighted_generated_flux_hist.Clone()
            generated_ratio.Divide(generated_ratio, unweighted_generated_flux_hist)

            ratio_ratio = flux_ratio.Clone()
            ratio_ratio.Divide(ratio_ratio, generated_ratio)

            plotHistogram(
                cvweighted_ratio,
                "CV-Weighted Flux {} {} Production over Generated".format(
                    playlist, pdg
                ),
            )
            plotHistogram(
                unweighted_ratio,
                "Un-Weighted Flux {} {} Production over Generated".format(
                    playlist, pdg
                ),
            )
            plotHistogram(
                ratio_ratio,
                "CV-Weighted over Un-Weighted Flux {} {} Production over Generated".format(
                    playlist, pdg
                ),
            )
            print(
                "Done loading histograms for PDG{}-minervame{}".format(
                    str(pdg), playlist
                )
            )

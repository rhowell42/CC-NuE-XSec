"""
AnalysisConfig.py:
 Centralized configuration for the nu_e CCQE analysis:
  signal definitions (nu vs. anti-nu),
  file locations,
  etc.

 Original author: J. Wolcott (jwolcott@fnal.gov)
                  January 2014
"""


import argparse
import os
import sys

from configs.CommonAnalysisConfig import _AnalysisConfig

BLUEARC = "/exp/minerva/data/users/{}/surfaces/".format(os.environ["USER"])
GIRDOUTPUT = "/pnfs/minerva/persistent/"


SIDEBANDS = ["dEdX"]
# SIDEBANDS=["Excess_High_Inline","Excess_Low_Inline","High_PsiEe_and_dEdX","Pi0","dEdX","ETheta2","True_Electron","True_Muon"]
# SIDEBANDS=["Excess_High_Inline","Excess_Low_Inline","High_Psi_and_dEdX"]#### entry point ####

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument(
    "-p", "--playlist", dest="playlist", help="Process given playlists."
)

parser.add_argument(
    "--grid",
    action="store_true",
    default=False,
    help="Run macro on grid, Input/Output path must be updated to avoid direct access to BlueArc",
)

parser.add_argument(
    "-d",
    "--data_types",
    dest="data_types",
    action="append",
    help="Data types to process.  Supply this once for every data type you want to use.",
    default=argparse.SUPPRESS,
)

parser.add_argument(
    "--use-sideband",
    "--use_sideband",
    dest="sidebands",
    nargs="*",
    help="Use this sideband rather than defalut.  (If you use this option at all, you must use it to specify ALL the sidebands you want.) ",
    default=SIDEBANDS,
)


parser.add_argument(
    "--data_only",
    "--data-only",
    dest="data_only",
    action="store_true",
    help="Shortcut option to process only data from the 'data_types' option.  If you supply both '--data_only' and '--mc_only', '--mc-only' takes precedence.",
    default=False,
)

parser.add_argument(
    "--mc_only",
    "--mc-only",
    dest="mc_only",
    action="store_true",
    help="Shortcut option to process only MC from the 'data_types' option.  If you supply both '--data_only' and '--mc_only', '--mc-only' takes precedence.",
    default=False,
)

parser.add_argument(
    "--pc",
    dest="is_pc",
    action="store_true",
    help="running over particle cannon sample",
    default=False,
)

parser.add_argument(
    "--signal",
    dest="signal",
    action="store_true",
    help="Use only the extracted true signal event samples.",
    default=argparse.SUPPRESS,
)

parser.add_argument(
    "-t",
    "--test",
    "--testing",
    dest="testing",
    action="store_true",
    help="Use a smaller sample for testing purposes. ",
    default=False,
)

parser.add_argument(
    "-o",
    "--output",
    dest="output_dir",
    help="Use alternate location for output file.",
    default=BLUEARC,
)

parser.add_argument(
    "-i",
    "--input",
    dest="input_dir",
    help="Use alternate location for input files other than ntuple.",
    default=BLUEARC,
)

parser.add_argument(
    "--ntuple_tag",
    "--ntuple-tag",
    help="Use ntuple playlist tagged by given tag.",
    default="MAD",
)

parser.add_argument(
    "--selection_tag",
    "--selection-tag",
    help="Use event selection histograms tagged by given tag.",
    default="collab1",
)

parser.add_argument(
    "--bkgTune_tag",
    "--bkgTune-tag",
    help="Use event selection histograms tagged by given tag.",
    default="Global",
)

parser.add_argument(
    "--count",
    help="process arg1 subruns starting from arg0 entry of playlist.",
    type=int,
    nargs=2,
    default=[None, None],
)

parser.add_argument(
    "--debug",
    help="print debug plots to check that histogram stitching works.",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--cal_POT",
    "--cal-POT",
    help="recount POT even if POT info is available",
    dest="POT_cal",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--only_cal_POT",
    "--only-cal-POT",
    help="do not run selection but only count POT",
    dest="run_reco",
    action="store_false",
    default=True,
)

parser.add_argument(
    "--no-reco",
    "--no_reco",
    help="do not run selection but only count POT",
    dest="run_reco",
    action="store_false",
    default=True,
)

parser.add_argument(
    "--exclude_universes",
    "--exclude-universes",
    help="do not want some systematics universes, list their ShortName()",
    nargs="*",
)

parser.add_argument(
    "--skip_2p2h",
    "--skip_2p2h",
    help="do not want 2p2h events,(use this when you are going to run delicate 2p2h sample.)",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--truth",
    help="run truth loop: more correct efficiency demominator",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--animate",
    help="make contour plots as a video",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--compare_profiles",
    help="compare different methods of flux profiling",
    action="store_true",
    default=False,
)

parser.add_argument(
    "--pseudodata",
    help="Use MC predicted pseudodata in signal region.",
    action="store_true",
    dest="pseudodata",
    default=False,
)
parser.add_argument(
    "--blinded",
    dest="blinded",
    default=False,
    action="store_true",
)
parser.add_argument(
    "--extra_weighter", help="Name of extra weighter you want to use", default=None
)
parser.add_argument(
    "--bin_width",
    dest="binwidth",
    default=False,
    action="store_true",
)
parser.add_argument(
    "--thesis_plots",
    dest="thesis_plots",
    default=False,
    action="store_true",
)
parser.add_argument(
    "--exclude",
    dest="exclude",
    default="None",
)
parser.add_argument(
    "--ratio",
    dest="ratio",
    default=False,
    action="store_true",
)
parser.add_argument("--lambda", dest="lambdaValue", default=1, type=float)
parser.add_argument(
    "-m",
    "--delta_m",
    dest="delta_m",
    help="Delta m^2 value to probe.",
    type=int,
    default=0,
)
parser.add_argument(
    "-Ue4", "--U_e4", dest="U_e4", help="U_e4 parameter to probe.", type=int, default=0
)
parser.add_argument(
    "-Umu4",
    "--U_mu4",
    dest="U_mu4",
    help="U_mu4 parameter to probe.",
    type=float,
    default=0,
)
parser.add_argument(
    "-U",
    "--U_tau4",
    dest="U_tau4",
    help="U_tau4 parameter to probe.",
    type=float,
    default=0,
)
parser.add_argument(
    "-excludeSys",
    "--exclude_systematic",
    dest="exclude_systematic",
    help="Systematic category to exclude",
    type=str,
    default="",
)
parser.add_argument(
    "--single-point",
    dest="single_point",
    action="store_true",
    default=False,
    help="Evaluate chi2 at one oscillation point instead of scanning a surface.",
)

parser.add_argument(
    "--dm2",
    dest="single_dm2",
    type=float,
    default=None,
    help="Physical Delta m^2 value for single-point mode.",
)

parser.add_argument(
    "--ue4",
    dest="single_ue4",
    type=float,
    default=0.0,
    help="|U_e4|^2 value for single-point mode.",
)

parser.add_argument(
    "--umu4",
    dest="single_umu4",
    type=float,
    default=0.0,
    help="|U_mu4|^2 value for single-point mode.",
)

parser.add_argument(
    "--utau4",
    dest="single_utau4",
    type=float,
    default=0.0,
    help="|U_tau4|^2 value for single-point mode.",
)

parser.add_argument(
    "--profile-flux",
    dest="profileFlux",
    action="store_true",
    default=False,
    help="Enable flux profiling in chi2 calculation.",
)

parser.add_argument(
    "--no-profile-flux",
    dest="profileFlux",
    action="store_false",
    help="Disable flux profiling in chi2 calculation.",
)

parser.add_argument(
    "--hist-config-tag",
    dest="hist_config_tag",
    default="default",
    help="Tag used for output ROOT, HIST_CONFIG_<tag>.json, and plot names.",
)
parser.add_argument(
    "--elastic-source",
    dest="elastic_source",
    default="paper",
    choices=["paper", "jaewon", "prediction", "production", "prod", "mine"],
)

options = parser.parse_args()

if options.data_only and options.mc_only:
    options.data_only = False

options.exclude = options.exclude.lower()
# if options.playlist is None:
# print "Please specify a playlist."
# sys.exit(1)

# If only cal POT, doesn't make sense to read from record.
if not options.run_reco:
    options.POT_cal = True

# if options.grid:
# override start variable by $PROCESS variable
# nth_job = int(os.environ["PROCESS"])
# options.count[0]=nth_job*options.count[1]+options.count[0]

if options.testing:
    options.count = [0, 1]

AnalysisConfig = _AnalysisConfig(plot_tag_in_plot_path=False, **vars(options))

print("Using analysis configuration:")
print(AnalysisConfig)

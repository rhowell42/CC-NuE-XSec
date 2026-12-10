"""
Define your signal and background here.

author: H. Su
"""

from collections import OrderedDict
from config.CutConfig import KINEMATICS_CUTS
from tools.CutLibrary import CUTS
from tools import TruthTools
from configs.CommonSignalFunctions import *
import math

def IsFiducial(event):
    return all(
        map(
            (lambda cutname: CUTS[cutname].DoesEventPass(event)),
            ["Truth_Vertex_Z", "Truth_Vertex_Apothem"],
        )
    )

def IsInKinematicPhaseSpace(event):
    return all(
        CUTS["True{}".format(cut)].DoesEventPass(event) for cut in KINEMATICS_CUTS
    )

# In case a event satisfy multiple definations, the first takes priority.
TRUTH_CATEGORIES = OrderedDict()
TRUTH_CATEGORIES["NCDiff"] = lambda event: IsUnknown(event)
TRUTH_CATEGORIES["NuEElastic"] = lambda event: IsElastic(event)
TRUTH_CATEGORIES["NonPhaseSpace"] = (
    lambda event: IsCC(event)
    and (IsNue(event) or IsNueBar(event))
    and not IsInKinematicPhaseSpace(event)
)
TRUTH_CATEGORIES["CCNuEWrongSign"] = lambda event: IsCC(event) and IsNueBar(event)
TRUTH_CATEGORIES["CCNuEQE"] = lambda event: IsCC(event) and IsNue(event) and IsQE(event)
TRUTH_CATEGORIES["CCNuEDelta"] = (
    lambda event: IsCC(event) and IsNue(event) and IsDelta(event)
)
TRUTH_CATEGORIES["CCNuEDIS"] = (
    lambda event: IsCC(event) and IsNue(event) and IsDIS(event)
)
TRUTH_CATEGORIES["CCNuE2p2h"] = (
    lambda event: IsCC(event) and IsNue(event) and Is2p2h(event)
)
TRUTH_CATEGORIES["CCNuE"] = lambda event: IsCC(event) and IsNue(event)
TRUTH_CATEGORIES["CCPi0"] = (
    lambda event: IsCC(event) and IsPi0InFinalState(event) and IsNotNue(event)
)
TRUTH_CATEGORIES["NCCohPi0"] = (
    lambda event: IsCoherent(event) and IsNC(event) and IsPi0InFinalState(event)
)
TRUTH_CATEGORIES["NCPi0"] = lambda event: IsNC(event) and IsPi0InFinalState(event)
TRUTH_CATEGORIES["CCPi"] = lambda event: IsCC(event) and IsChargedPionInFinalState(
    event
)
TRUTH_CATEGORIES["NCPi"] = lambda event: IsNC(event) and IsChargedPionInFinalState(
    event
)
TRUTH_CATEGORIES["CCOther"] = lambda event: IsCC(event)
TRUTH_CATEGORIES["NCOther"] = lambda event: IsNC(event)

# My signal is one or more of the listed categories.
SIGNAL_DEFINITION = ["CCNuEQE", "CCNuEDelta", "CCNuEDIS", "CCNuE", "CCNuE2p2h"]
SWAP_SIGNAL_DEFINITION = [
    "CCNuEQE",
    "CCNuEDelta",
    "CCNuEDIS",
    "CCNuE",
    "CCNuE2p2h",
]

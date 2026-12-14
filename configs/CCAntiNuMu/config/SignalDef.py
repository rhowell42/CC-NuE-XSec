"""
Define your signal and background here.

author: H. Su
"""

from collections import OrderedDict
from config.CutConfig import KINEMATICS_CUTS
from tools.CutLibrary import CUTS
from tools import TruthTools
from configs.CommonSignalFunctions import *


# helper functions for signal defination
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


# In case a event satisfy multiple definitions, the first takes priority.
TRUTH_CATEGORIES = OrderedDict()
TRUTH_CATEGORIES["NC"] = lambda event: IsNC(event)
TRUTH_CATEGORIES["CCNuE"] = lambda event: IsCC(event) and (IsNue(event) or IsNue(event))
TRUTH_CATEGORIES["CCWrongSign"] = lambda event: IsCC(event) and IsNumu(event)
TRUTH_CATEGORIES["NonPhaseSpace"] = lambda event: not IsInKinematicPhaseSpace(event)
TRUTH_CATEGORIES["CCQE"] = lambda event: IsQE(event)
TRUTH_CATEGORIES["CCDelta"] = lambda event: IsDelta(event)
TRUTH_CATEGORIES["CC2p2h"] = lambda event: Is2p2h(event)
TRUTH_CATEGORIES["CCDIS"] = lambda event: IsDIS(event)
TRUTH_CATEGORIES["CCOther"] = lambda event: IsCC(event)

# My signal is one or more of the listed categories.
SIGNAL_DEFINITION = ["CCQE", "CCDelta", "CC2p2h", "CCDIS", "CCOther"]

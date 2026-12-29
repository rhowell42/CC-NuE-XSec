"""
    SystematicsUniverse.py:
    Define systematics shift universe. 
"""

import math
import os
import random
import itertools
import operator
import random
import re

import ROOT
import PlotUtils
import ctypes

from config import SystematicsConfig
from tools import Utilities
from collections import OrderedDict
from tools import pcweight

OneSigmaShift = [-1.0,1.0]
M_e = 0.511 # MeV
M_mu =  105.658 #MeV
M_e_sqr = M_e**2
M_mu_sqr = M_mu**2

USE_MNVTUNE_V1 = False
USE_MNVTUNE_V4P3P0 = False
USE_MNVTUNE_V4P3P1 = True
USE_MNVTUNE_V4P4P1 = False


V1_ADD_DEUTERIUM = False
V1_ADD_ZEXP = False

V1_ADD_LOWQ2PI = False
V1_LOWQ2PI_CHANNEL = None

V1_ADD_COH = False  # ME coherent tune implementation
V1_ADD_LE_COH = False  # LE coherent tune implementation
V1_ADD_DIFFCOH = False


# MnvTune v4.3.0 and analysis-specific variants
V4P3P0_ADD_LOWQ2PI = True
V4P3P0_LOWQ2PI_CHANNEL = "MENU1PI"

V4P3P0_ADD_ME_COH = True
V4P3P0_ADD_LE_COH = False
V4P3P0_ADD_DIFFRACTIVE = True

V4P3P0_ADD_GEANT_HADRON = True
V4P3P0_ADD_MINOS_EFFICIENCY = True


# v4.4.1 generator corrections
V4P4P1_ADD_ZEXP = True
V4P4P1_ADD_LE_COH = False
V4P4P1_ADD_ME_COH = False
V4P4P1_ADD_DIFFRACTIVE = False
V4P4P1_ADD_ELASTIC_FSI = True

# The base universe, define functions to be used for all universes.
class CVUniverse(ROOT.PythonMinervaUniverse, object):
    is_pc = False
    def __init__(self, chain, nsigma = None): #nsigma is None for data because we don't shift data
        super(CVUniverse,self).__init__(chain,0 if nsigma is None else nsigma)
        self.weight = None
        self.tuning_weight = None
        self.InitWithoutSuper(chain,nsigma)

    def InitWithoutSuper(self,chain,nsigma):
        self.nEntries = chain.GetEntries()
        self.mc = nsigma is not None
        self.chain=chain
        self.pcweighter = pcweight.MyWeighter

    # magic function that allow direct access to TBranch by Universe.TBranch, but prohibit any python magic variable being generated.
    def __getattr__(self,attrName):
        def makelist(x):
            return list(makelist(_) for _ in x) if hasattr(x, "__getitem__") else x

        if attrName == "kin_cal" or attrName == "classifier":
            #the two attrs can't be in chainwrapper 
            raise AttributeError()

        if attrName ==  "pcweighter":
            print (self.ShortName())

        # determine the dimension of leaf.
        try:
            return makelist(self.LeafGetters[attrName](attrName))
        except KeyError:
            #havn't see this function. Got to figure out how to get it.
            i = ctypes.c_int(1)
            leaf = self.chain.GetLeaf(attrName,-1)
            type = leaf.GetTypeName()
            if leaf.GetLeafCounter(i) or i.value > 1:
                dimension=1
            else:
                dimension=type.count("vector")
            # Assuming type names are Double_t,Int_t,Bool_t,vector<vector<Double_t>>, use regex to match the type
            regex="(<|^)([A-Za-z]+)(_t|>|$)"
            type = re.search(regex,type).group(2).capitalize()

            self.LeafGetters[attrName] = getattr(self, "Get{}{}".format("" if dimension==0 else ("Vec" if dimension==1 else "VecOfVec"),type))

        return makelist(self.LeafGetters[attrName](attrName))

    # return text when you print this class object. must reimplement or __getattr__ will hijack the method resolution
    def __repr__(self):
        return self.LatexName()+" Universe at sigma: "+ str(self.GetSigma())

    @property
    def n_prongs(self):
        return self.GetInt("n_prongs")

    # keep a reference to kinematicsCalulator and eventClassifier such that other function can pull info from universe
    def LoadTools(self,kinematicCalculator,eventClassifier):
        self.kin_cal = kinematicCalculator
        self.classifier = eventClassifier

    def SetEntry(self,n_entry):
        #go to another event, discard weight calculated.
        self.weight = None
        self.tuning_weight = None
        CVUniverse.LLR = None
        super(CVUniverse,self).SetEntry(n_entry)

    def SetLeptonType(self):
        if self.GetAnaToolName() != "MasterAnaDev" or self.HasNoBackExitingTracks:
            self.LeptonTheta = self.ElectronTheta
            self.LeptonEnergy = self.ElectronEnergy
            self.LeptonP3D = self.ElectronP3D
            self.M_lep_sqr =  M_e_sqr
            self.GetCorrection = self.GetLeakageCorrection
            return True
        else:
            self.LeptonTheta = self.GetThetamu
            self.LeptonEnergy  = self.GetEmu
            self.LeptonP3D = self.GetPmu
            self.M_lep_sqr =  M_mu_sqr
            self.GetCorrection = self.GetNuEFuzz
            return False

    @property
    def nsigma(self):
        return self.GetSigma() if self.mc else None

    def GetWeight(self,bkgtuning=True):
        if self.weight is None:
            if self.nsigma is None:
                self.weight = 1
            else:
                self.weight = self.GetModelWeight() if self.is_pc else self.GetStandardWeight()
        if bkgtuning and self.nsigma is None:
            if self.tuning_weight is None:
                self.tuning_weight = self.pcweighter.GetWeight(self)
            return self.weight *self.tuning_weight
        else:
            return self.weight

    def GetStandardWeightV4p3p0(self):
        """
        MINERvA Tune v4.3.0 central-value event weight.

        Generator corrections:
        - NonResPi reduction
        - Full deuterium bubble-chamber fit
        - Valencia QE RPA
        - LE low-recoil Valencia 2p2h fit
        - MENU1PI low-Q2 pion correction
        - ME coherent pion correction
        - Diffractive correction (hydrogen only)

        No QE z-expansion or elastic-FSI bug-fix weight.

        Detector corrections are controlled separately.
        """

        weight = 1.0

        # --------------------------------------------------
        # GENIE CV: NonResPi + full deuterium fit
        # --------------------------------------------------
        # Configured through SetNonResPiReweight(True),
        # SetDeuteriumGeniePiTune(True), and
        # SetZExpansionFaReweight(False).
        weight *= self.GetGenieWeight()

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError("Unexpected incoming neutrino PDG: {}".format(pdg))

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)

        # Use unity for the 2p2h component when truth kinematics are invalid.
        w_2p2h = 1.0

        if self.mc_intType == 8 and self.mc_targetZ >= 2:

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError("Nonfinite 2p2h weight with finite q0/q3")

        weight *= w_2p2h

        # --------------------------------------------------
        # Valencia QE RPA
        # --------------------------------------------------
        weight *= self.GetRPAWeight()

        # --------------------------------------------------
        # Low-Q2 pion correction: Aaron / MENU1PI
        # --------------------------------------------------
        if V4P3P0_ADD_LOWQ2PI:
            weight *= self.GetMyLowQ2PiWeight(V4P3P0_LOWQ2PI_CHANNEL)

        # --------------------------------------------------
        # Coherent-pion correction: LE or ME prescription
        # --------------------------------------------------
        if V4P3P0_ADD_LE_COH and V4P3P0_ADD_ME_COH:
            raise RuntimeError("Choose either LE or ME coherent weighting, not both.")

        if V4P3P0_ADD_LE_COH:
            weight *= self.GetLECOHPionWeight()

        if V4P3P0_ADD_ME_COH:
            weight *= self.GetCOHPionWeight()

        # --------------------------------------------------
        # Diffractive coherent correction
        # Hydrogen only
        # --------------------------------------------------
        if V4P3P0_ADD_DIFFRACTIVE and self.mc_intType == 4 and self.mc_targetZ == 1:
            weight *= 1.4368

        # --------------------------------------------------
        # Detector / reconstruction corrections
        # --------------------------------------------------
        if V4P3P0_ADD_GEANT_HADRON:
            weight *= self.GetGeantHadronWeight()

        if V4P3P0_ADD_MINOS_EFFICIENCY:
            weight *= self.GetMyMinosEfficiencyWeight()

        return weight

    def GetStandardWeightV4p3p1(self):
        """
        MINERvA Tune v4.3.1 central-value event weight.

        v4.3.1 = v4.3.0 + GENIE elastic-FSI bug fix.

        Retains:
        - NonResPi and full deuterium bubble-chamber fit
        - Flux CV
        - Valencia 2p2h, with invalid-kinematics safeguard
        - Valencia RPA
        - MENU1PI low-Q2 pion correction
        - ME coherent pion correction
        - Hydrogen diffractive correction
        - Configured GEANT neutron CV and MINOS corrections

        Adds:
        - GENIE elastic-FSI correction
        """

        weight = self.GetStandardWeightV4p3p0()

        # GENIE elastic-FSI bug fix
        if self.mc_intType in (1, 2, 8):
            weight *= self.GetFSIWeight(1)

        return weight

    def GetStandardWeightV4p4p1(self):
        """
        MINERvA Tune v4.4.1 central-value weight.

        Core corrections:
        - NonResPi reduction
        - Full deuterium bubble-chamber tune
        - QE axial form factor z-expansion
        - GENIE elastic-FSI bug fix
        - Valencia RPA
        - LE low-recoil Valencia 2p2h fit

        Optional corrections are controlled by the
        V4P4P1_ADD_* configuration flags.
        """

        weight = 1.0

        # --------------------------------------------------
        # GENIE CV
        # NonResPi + deuterium + z-expansion
        # --------------------------------------------------
        # Switches configured in GetAllSystematicsUniverses().
        weight *= self.GetGenieWeight()

        # --------------------------------------------------
        # GENIE elastic-FSI bug fix
        # iWeight=1: elastic correction only
        # --------------------------------------------------
        if V4P4P1_ADD_ELASTIC_FSI:
            weight *= self.GetFSIWeight(1)

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError("Unexpected incoming neutrino PDG: {}".format(pdg))

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)

        # Use unity for the 2p2h component when truth kinematics are invalid.
        w_2p2h = 1.0

        if self.mc_intType == 8 and self.mc_targetZ >= 2:

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError("Nonfinite 2p2h weight with finite q0/q3")

        weight *= w_2p2h

        # --------------------------------------------------
        # Valencia RPA
        # --------------------------------------------------
        weight *= self.GetRPAWeight()

        # --------------------------------------------------
        # Optional coherent pion corrections
        # --------------------------------------------------
        if V4P4P1_ADD_LE_COH and V4P4P1_ADD_ME_COH:
            raise RuntimeError("Choose either LE or ME coherent weighting, not both.")

        if V4P4P1_ADD_LE_COH:
            weight *= self.GetLECOHPionWeight()

        if V4P4P1_ADD_ME_COH:
            weight *= self.GetCOHPionWeight()

        # --------------------------------------------------
        # Optional diffractive correction
        # Hydrogen only
        # --------------------------------------------------
        if V4P4P1_ADD_DIFFRACTIVE and self.mc_intType == 4 and self.mc_targetZ == 1:
            weight *= 1.4368

        # --------------------------------------------------
        # Detector / reconstruction corrections
        # --------------------------------------------------
        weight *= self.GetGeantHadronWeight()
        weight *= self.GetMyMinosEfficiencyWeight()

        return weight

    def GetStandardWeightV1(self):

        weight = 1.0

        # ------------------------------------------------------------
        # GENIE / V1 pion tune
        # ------------------------------------------------------------

        if V1_ADD_DEUTERIUM:
            # With:
            #   NonResPi = ON
            #   Deuterium = ON
            #   z-exp = OFF
            #
            # GetGenieWeight() is exactly:
            #   NonResPi * Deuterium
            weight *= self.GetGenieWeight()

        else:
            # Original validated V1 baseline:
            # Non-resonant pion suppression only.
            rvn1pi = self.GetVecElem("truth_genie_wgt_Rvn1pi", 2)
            rvp1pi = self.GetVecElem("truth_genie_wgt_Rvp1pi", 2)

            is_nonrespi = (rvn1pi < 1.0) or (rvp1pi < 1.0)
            weight *= 0.43 if is_nonrespi else 1.0

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError("Unexpected incoming neutrino PDG: {}".format(pdg))

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)

        # Use unity for the 2p2h component when truth kinematics are invalid.
        w_2p2h = 1.0

        if self.mc_intType == 8 and self.mc_targetZ >= 2:

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError("Nonfinite 2p2h weight with finite q0/q3")

        weight *= w_2p2h

        # ------------------------------------------------------------
        # RPA
        # ------------------------------------------------------------
        weight *= self.GetRPAWeight()

        # ------------------------------------------------------------
        # Optional later tune components
        # ------------------------------------------------------------
        if V1_ADD_LOWQ2PI:
            weight *= self.GetMyLowQ2PiWeight(V1_LOWQ2PI_CHANNEL)

        if V1_ADD_COH and V1_ADD_LE_COH:
            raise RuntimeError(
                "Choose either ME coherent weighting or LE coherent weighting, not both."
            )

        if V1_ADD_COH:
            # ME theta_pi x E_pi coherent correction
            weight *= self.GetCOHPionWeight()

        if V1_ADD_LE_COH:
            # LE prescription
            weight *= self.GetLECOHPionWeight()

        if V1_ADD_DIFFCOH and self.mc_intType == 4:
            weight *= 1.4368

        # ------------------------------------------------------------
        # Detector / reconstruction corrections
        # ------------------------------------------------------------
        weight *= self.GetGeantHadronWeight()
        weight *= self.GetMyMinosEfficiencyWeight()

        return weight

    def GetStandardWeight(self):
        if USE_MNVTUNE_V1:
            return self.GetStandardWeightV1()
        elif USE_MNVTUNE_V4P3P0:
            return self.GetStandardWeightV4p3p0()
        elif USE_MNVTUNE_V4P3P1:
            return self.GetStandardWeightV4p3p1()
        elif USE_MNVTUNE_V4P4P1:
            return self.GetStandardWeightV4p4p1()

        weight = 1.0
        weight *=self.GetGenieWeight()
        weight *=self.GetFluxAndCVWeight()
        weight *=self.GetLowRecoil2p2hWeight()
        weight *=self.GetRPAWeight()
        weight *=self.GetMyLowQ2PiWeight()
        weight *= self.GetGeantHadronWeight()
      
        # for _ in self.weighters:
        #     weight *= _()
        return weight

    #def GetPCWeight(self):
    #    return 1.0

    def GetMyLowQ2PiWeight(self,channel = SystematicsConfig.LowQ2PiWeightChannel):
        if channel is None:
            return 1
        else:
            return super(CVUniverse,self).GetLowQ2PiWeight(channel.upper())

    def GetModelWeight(self):
        w = pcweight.GetModelWeight(self, 'Eel',"Pi0") # (Ee, Theta, ETh), (PCElectron, PCPhoton, PCPi0)
        return w

    def GetMyMinosEfficiencyWeight(self):
        if self.chain.GetTree().GetName() == "Truth":
            return 1.0

        if self.HasNoBackExitingTracks:
            return 1.0

        return self.GetMinosEfficiencyWeight()

    def GetLECOHPionWeight(self):
        if self.mc_intType != 4:
            return 1.0

        for i in range(self.mc_nFSPart):
            pdg = self.mc_FSPartPDG[i]
            if abs(pdg) != 211:
                continue

            if self.mc_FSPartE[i] / 1000.0 < 0.5:
                return 0.5

            return 1.0

        return 1.0

    def GetCOHPionWeight(self):
        if self.mc_intType != 4:
            return 1.0

        npi = self.mc_FSPartPDG.count(211)
        if npi == 0:
            return 1.0

        pion_energy = -1.0
        pion_ke = -1.0
        for i in range(self.mc_nFSPart):
            pdg = self.mc_FSPartPDG[i]
            if pdg != 211:
                continue

            energy = self.mc_FSPartE[i]
            kinetic_energy = energy - 139.569
            if kinetic_energy >= pion_ke:
                pion_ke = kinetic_energy
                pion_energy = energy

        pion_angle = -9999.0
        pion_ke = 0.0
        for i in range(self.mc_nFSPart):
            pdg = self.mc_FSPartPDG[i]
            if pdg != 211:
                continue

            energy = self.mc_FSPartE[i]
            kinetic_energy = energy - 139.569
            if kinetic_energy >= pion_ke:
                pion_ke = kinetic_energy
                momentum = ROOT.TVector3(
                    self.mc_FSPartPx[i],
                    self.mc_FSPartPy[i],
                    self.mc_FSPartPz[i],
                )
                pion_angle = ROOT.Math.RotationX(SystematicsConfig.BEAM_ANGLE)(
                    momentum
                ).Theta()

        if pion_angle < 0.0:
            pion_angle = -pion_angle
        if pion_angle > math.pi:
            pion_angle = 2.0 * math.pi - pion_angle

        pion_angle_degrees = pion_angle * 180.0 / math.pi
        pion_energy_gev = pion_energy / 1000.0
        if pion_energy_gev < 0.0:
            return 1.0

        return self.GetCoherentPiWeight(
            pion_angle_degrees,
            pion_energy_gev,
        )



    #################### functions to be overide in systematics shift universes #################

    def ElectronEnergyRaw(self):
        return self.GetVecElem("prong_part_E",0,3)

    @Utilities.decorator_ReLU
    def ElectronEnergy(self):
        return self.ElectronEnergyRaw() + self.GetEMEnergyShift()# +self.GetLeakageCorrection()

    def ElectronP3D(self):
        allp = self.GetVecOfVecDouble("prong_part_E")
        #print([allp[0][i] for i in range(4)])
        scale = self.GetEMEnergyShift()/allp[0][3] if (allp[0][3]>0) else 0
        p = ROOT.Math.XYZVector(*tuple(list(allp[0])[:3]))*(1+scale)
        return Utilities.rotateVector(p, SystematicsConfig.BEAM_ANGLE, "x")

    def ElectronTheta(self):
        return self.ElectronP3D().Theta()

    def ConeInsideE(self): 
        e = self.GetVecElem("prong_TrimmedCaloEnergy",0)/1e3
        psi = self.GetVecElem("Psi",0)
        #print e, 'inside', psi, 'psi'
        return e*psi

    def ConeOutsideE(self):
        localVec = list(self.GetVecDouble("ExtraEnergy"))
        e = sum(localVec)
	#print e, 'out'
        return e

    @staticmethod
    def Scale4VectorMomentum(vet,scale):
        return vet

    def PrimaryProtonScore(self):
        score = self.MasterAnaDev_proton_score 
        return score if score>=0 else -1

    def PrimaryProtonTheta(self):
        theta = self.MasterAnaDev_proton_theta
        return math.degrees(theta) if theta>=0 else -1

    @property
    def UpstreamInlineEnergy(self):
        uie = self.GetDouble("UpstreamInlineEnergy")
        vtx = 0
        #vtx = sum(self.GetVecElem("Bined_UIE",i) for i in range(2))
        vtx = self.GetDouble("recoil_energy_nonmuon_vtx50mm")
        return max(0,uie-vtx)

    # =============== collcetion of all recoil energy stuff.========
    def GetEAvail(self):
        if self.GetAnaToolName() == "MasterAnaDev":
            return self.blob_recoil_E_tracker+self.blob_recoil_E_ecal
        else:
            return self.recoile_passive_tracker+self.recoile_passive_ecal

    def GetNuEFuzz(self):
        try:
            fuzz = self.blob_nuefuzz_E_tracker+self.blob_nuefuzz_E_ecal
        except:
            fuzz = 0
        #return 0
        return max(0,fuzz) * SystematicsConfig.AVAILABLE_E_CORRECTION

    def GetLeakageCorrection(self):
        return SystematicsConfig.LEAKAGE_CORRECTION(self.ElectronEnergyRaw()) + (SystematicsConfig.LEAKAGE_BIAS if self.nsigma is None else 0)

    def Pi0_Additional_Leakage(self):
        return random.uniform(0,20) if self.mc and (self.mc_intType == 4 or (self.mc_current==2 and self.mc_intType==10)) else 0

    # A function wrapper that maps negative values to zero
    # returning MeV
    @Utilities.decorator_ReLU
    def AvailableEnergy(self):
        #return self.GetEAvail()* SystematicsConfig.AVAILABLE_E_CORRECTION
        return self.GetEAvail()*SystematicsConfig.AVAILABLE_E_CORRECTION - self.GetCorrection()

    @Utilities.decorator_ReLU
    def RecoilEnergy(self):
        result = None
        if self.GetAnaToolName() == "MasterAnaDev":
            result = sum(self.__getattr__("blob_recoil_E_{}".format(i)) for i in ["tracker","ecal","hcal","od","nucl"])
        else:
            result = sum(self.__getattr__("recoile_passive_{}".format(i)) for i in ["tracker","ecal","hcal","odclus","nucl"])
        return result - self.GetCorrection()

    def GetFuzzCorrection(self):
        return 0

    def GetEMEnergyShift(self):
        return self.prong_ECALCalibE[0]*SystematicsConfig.EM_ENERGY_SCALE_SHIFT_ECAL if self.nsigma is None else 0

    def dedxDelta(self):
        dedx = self.GetVecDouble("dEdXs")
        dedx_dz  = self.GetVecDouble("dEdXs_dz")
        dedx_proj  = self.GetVecDouble("dEdXs_proj")
        total = 0
        outer = 0
        if dedx.size() == 0:
            return 0.9999
        for i in range(0,dedx.size()):
            if dedx_proj[i]>400:
                outer+=dedx[i]
            total+=dedx[i]
        return outer/total 

    # def GetLLR(self):
    #     if CVUniverse.LLR is not None:
    #         return CVUniverse.LLR
    #     else:
    #         CVUniverse.LLR = self.CalculateLLR()
    #         return CVUniverse.LLR

    # def CalculateLLR(self):
    #     dedx = self.GetVecOfVecDouble("prong_dEdXs")
    #     dedx_dz  = self.GetVecOfVecDouble("prong_dEdXs_dz")
    #     dEdX_sum = {}
    #     LLR = 0
    #     for i in range(min(dedx[0].size(),dedx_dz[0].size())):
    #         try: 
    #             dEdX_sum[dedx_dz[0][i]-dedx_dz[0][0]] += dedx[0][i]
    #         except KeyError:
    #             dEdX_sum[dedx_dz[0][i]-dedx_dz[0][0]] = dedx[0][i]

    #     #print dEdX_sum
    #     for i in range(0,20):
    #         dEdXstep = dEdX_sum.setdefault(i,0)*math.cos(self.prong_axis_vector[0][0])
    #         LLR += self.GetLLRStep(i,dEdXstep,self.ElectronEnergy()/1e3)

    #     return LLR

    # @staticmethod
    # def GetLLRStep(dplane,dEdX,energy):
    #     energy_index = max(2,min(11,int(math.ceil(energy))))
    #     try:
    #         prob_e = CVUniverse.GetLLRStep.emap[dplane*12+energy_index]
    #         prob_g = CVUniverse.GetLLRStep.gmap[dplane*12+energy_index]
    #     except AttributeError:
    #         print "get LLR histograms."
    #         CVUniverse.GetLLRStep.f = ROOT.TFile.Open("{}/macros/Low_Recoil/studies/hist_IA.root".format(os.environ['CCNUEROOT']))
    #         CVUniverse.GetLLRStep.f2 = ROOT.TFile.Open("{}/macros/Low_Recoil/studies/hist.root".format(os.environ['CCNUEROOT']))
    #         CVUniverse.GetLLRStep.emap ={}
    #         CVUniverse.GetLLRStep.gmap ={}

    #         for i in range(0,30):
    #             for j in range(1,12):
    #                 CVUniverse.GetLLRStep.emap[i*12+j]= CVUniverse.GetLLRStep.f2.Get("elikelihood{}_{}".format(i,j))
    #                 CVUniverse.GetLLRStep.gmap[i*12+j]= CVUniverse.GetLLRStep.f2.Get("glikelihood{}_{}".format(i,j))

    #         return CVUniverse.GetLLRStep(dplane,dEdX,energy)

    #     except KeyError:
    #         #print dplane, energy_index, energy
    #         #print self.event.ShortName()
    #         return 0

    #     pe = max(prob_e.GetBinContent(prob_e.FindBin(dEdX)),1e-5)
    #     pg = max(prob_g.GetBinContent(prob_g.FindBin(dEdX)),1e-5)
    #     #print pe,pg

    #     return -math.log(pe)+math.log(pg)

# The order of inheritance decide the method resolution order, thus PlotUtils.XXXXUniverse must be the first.
class FluxUniverse( ROOT.PlotUtils.FluxUniverse(ROOT.PythonMinervaUniverse),CVUniverse, object):

    def __init__(self,chain,universe_number):
        super(FluxUniverse,self).__init__(chain,1,universe_number)
        super(ROOT.PlotUtils.FluxUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [FluxUniverse(chain,  i ) for i in range(0,SystematicsConfig.NUM_FLUX_UNIVERSE)]

class GenieUniverse(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse), CVUniverse, object):
    def __init__(self,chain,nsigma,universe_name):
        super(GenieUniverse,self).__init__(chain,nsigma,universe_name)
        super(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieUniverse(chain,i,j) for j in SystematicsConfig.GENIE_UNIVERSES for i in OneSigmaShift]

class GenieRvx1piUniverse(ROOT.PlotUtils.GenieRvx1piUniverse(ROOT.PythonMinervaUniverse),CVUniverse,object):
    def __init__(self,chain,nsigma,universe_name):
        super(GenieRvx1piUniverse,self).__init__(chain,nsigma,universe_name)
        super(ROOT.PlotUtils.GenieRvx1piUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieRvx1piUniverse(chain,i,j) for j in ["Rvn1pi","Rvp1pi"] for i in OneSigmaShift]

class GenieFaCCQEUniverse(ROOT.PlotUtils.GenieFaCCQEUniverse(ROOT.PythonMinervaUniverse),CVUniverse,object):
    def __init__(self,chain,nsigma,universe_number):
        super(GenieFaCCQEUniverse,self).__init__(chain,nsigma,universe_number)
        super(ROOT.PlotUtils.GenieFaCCQEUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        if ROOT.PythonMinervaUniverse.UseZExpansionFaReweight():
            return [GenieFaCCQEUniverse(chain,1.0,i) for i in range(0,SystematicsConfig.NumZExpansionUniverses)]
        else:
            return [GenieFaCCQEUniverse(chain,i,-1) for i in OneSigmaShift]


# I don't think nu_e analysis need minos shift
# class MinosUniverse(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse), CVUniverse, object):

class Universe2p2h(ROOT.PlotUtils.Universe2p2h(ROOT.PythonMinervaUniverse), CVUniverse, object):
    def __init__(self,chain,universe_number):
        super(Universe2p2h,self).__init__(chain,1,universe_number)
        super(ROOT.PlotUtils.Universe2p2h(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [Universe2p2h(chain, i) for i in SystematicsConfig.UNIVERSES_2P2H]

class RPAUniverse(ROOT.PlotUtils.RPAUniverse(ROOT.PythonMinervaUniverse), CVUniverse, object):

    def __init__(self,chain, universe_number,q2_region):
        super(RPAUniverse,self).__init__(chain,1,universe_number,q2_region)
        super(ROOT.PlotUtils.RPAUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain, 1)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [RPAUniverse(chain, i,j) for j in SystematicsConfig.RPA_UNIVERSES for i in SystematicsConfig.RPA_UNIVERSES[j] ]

class ResponseUniverse(ROOT.PlotUtils.ResponseUniverse(ROOT.PythonMinervaUniverse), CVUniverse, object):
    def __init__(self,chain,nsigma,name):
        super(ResponseUniverse,self).__init__(chain,nsigma,name)
        super(ROOT.PlotUtils.ResponseUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)
        self.re = "^blob_.*_E_(tracker|ecal|od|nucl|hcal)$"


    def __getattr__(self,attrName):
        if re.match(self.re,attrName) is None:
            return super(ResponseUniverse,self).__getattr__(attrName)
        else:
            r = super(ResponseUniverse,self).__getattr__(attrName)
            shift = super(ResponseUniverse,self).__getattr__("{}_{}".format(attrName,self.m_name))* self.m_frac_unc
            return r+self.nsigma*shift


    def RecoilClustersCalorimetry(self,splined):
        return super(ResponseUniverse,self).RecoilClustersCalorimetry(splined)+self.GetRecoilShift()

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [ResponseUniverse(chain,i,j) for j in SystematicsConfig.RESPONSE_BRANCHES for i in OneSigmaShift]

class LowQ2PionUniverse(ROOT.PlotUtils.LowQ2PionUniverse(ROOT.PythonMinervaUniverse),CVUniverse, object):
    def __init__(self,chain,nsigma,channel):
        super(LowQ2PionUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.LowQ2PionUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)
        self.channel = channel.upper() if channel is not None else None

    def GetMyLowQ2PiWeight(self, channel=None):
        if channel is None:
            channel = self.channel

        if self.nsigma == 0 or channel is None:
            return 1

        return super(LowQ2PionUniverse, self).GetLowQ2PiWeight(channel.upper())

    @staticmethod
    def GetSystematicsUniverses(chain):
        cvshifts = [LowQ2PionUniverse(chain,i,SystematicsConfig.LowQ2PiWeightChannel) for i in OneSigmaShift] if SystematicsConfig.LowQ2PiWeightChannel is not None else []
        return cvshifts

class LowQ2PionUniverseAlt(CVUniverse,object):
    def __init__(self,chain,channel):
        super(LowQ2PionUniverseAlt,self).__init__(chain, 0)
        self.channel = channel

    def ShortName(self):
        return "LowQ2Pi_{}".format(self.channel)

    def LatexName(self):
        return "Low Q2 Pion Suppression Channel {}".format(self.channel)

    def GetMyLowQ2PiWeight(self):
        return super(LowQ2PionUniverseAlt, self).GetMyLowQ2PiWeight(self.channel)

    def IsVerticalOnly(self):
        return True

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [LowQ2PionUniverseAlt(chain,i) for i in SystematicsConfig.LowQ2PiWeightSysChannel]

class MuonUniverseMinerva(ROOT.PlotUtils.MuonUniverseMinerva(ROOT.PythonMinervaUniverse),CVUniverse, object):
    def __init__(self,chain,nsigma):
        super(MuonUniverseMinerva,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonUniverseMinerva(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonUniverseMinerva(chain,i) for i in OneSigmaShift]


class MuonUniverseMinos(ROOT.PlotUtils.MuonUniverseMinos(ROOT.PythonMinervaUniverse),CVUniverse, object):
    def __init__(self,chain,nsigma):
        super(MuonUniverseMinos,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonUniverseMinos(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonUniverseMinos(chain,i) for i in OneSigmaShift]

###########################################################################
class ElectronEnergyShiftUniverse(CVUniverse):
    def __init__(self,chain, nsigma,region):
        super(ElectronEnergyShiftUniverse,self).__init__(chain, nsigma)
        self.region = region

    def GetEMEnergyShift(self):
        return self.nsigma*SystematicsConfig.EM_ENERGY_SCALE_UNCERTAINTY[self.region]*self.GetVecElem("prong_"+self.region+"CalibE",0)

    def ShortName(self):
        return "elE_"+self.region

    def LatexName(self):
        return "EM Energy Scale in "+ self.region

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [ElectronEnergyShiftUniverse(chain, i,region) for region in SystematicsConfig.EM_ENERGY_SCALE_UNCERTAINTY for i in OneSigmaShift]


###########################################################################
class ElectronAngleShiftUniverse(CVUniverse):
    def __init__(self,chain, nsigma):
        super(ElectronAngleShiftUniverse,self).__init__(chain, nsigma)
        self.axis_angle = random.random()*math.pi
        self.shift_angle = random.gauss(0,self.nsigma*SystematicsConfig.LEPTON_ANGLE_UNCERTAINTY)

    def ShortName(self):
        return "eltheta"

    def LatexName(self):
        return "Election Candidate Angle"

    def ElectronP3D(self):
        p = super(ElectronAngleShiftUniverse,self).ElectronP3D()
        if p.R() == 0:
            return p
        unit_3_vector = p/p.R()
        normal_vector1 = p.Cross(ROOT.Math.XYZVector(1.0,0,0))
        if normal_vector1.R() == 0:
            normal_vector1 = p.Cross(ROOT.Math.XYZVector(0,1.0,0))
        normal_vector1 *= 1.0/normal_vector1.R()
        rotation_axis = Utilities.rotateVectorAroundAxis(
            normal_vector1, unit_3_vector, self.axis_angle
        )
        return Utilities.rotateVectorAroundAxis(p, rotation_axis, self.shift_angle)

    def ElectronTheta2(self):
        theta = super(ElectronAngleShiftUniverse,self).ElectronTheta()
        return theta+self.shift_angle

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [ElectronAngleShiftUniverse(chain,  1) for i in range(SystematicsConfig.NUM_UNIVERSE)]


###########################################################################
class BirksShiftUniverse(CVUniverse):
    def __init__(self,chain, nsigma):
        super(BirksShiftUniverse,self).__init__(chain, nsigma)

    @property
    def prong_part_score(self):
        return self.prong_part_score_BirkUP if self.nsigma>0 else self.prong_part_score_BirkDOWN

    @property
    def prong_dEdXMeanFrontTracker(self):
        return self.prong_dEdXMeanFrontTracker_BirkUP if self.nsigma>0 else self.prong_dEdXMeanFrontTracker_BirkDOWN

    @property
    def prong_NonMIPClusFrac(self):
        return self.prong_NonMIPClusFrac_BirkUP if self.nsigma>0 else self.prong_NonMIPClusFrac_BirkDOWN

    def ShortName(self):
        return "birks"

    def LatexName(self):
        return "Birk's Constant"

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [BirksShiftUniverse(chain, i) for i in OneSigmaShift]

###########################################################################

class BeamAngleShiftUniverse(CVUniverse):
    def __init__(self,chain, nsigma, x):
        super(BeamAngleShiftUniverse,self).__init__(chain, nsigma)
        self.rotation_axis = "x" if x else "y"
        self.rotation_angle = (
            SystematicsConfig.BEAM_XANGLE_UNCERTAINTY * nsigma
            if x
            else SystematicsConfig.BEAM_YANGLE_UNCERTAINTY * nsigma
        )

    def ShortName(self):
        return "beam_angle"

    def LatexName(self):
        return "Beam Angle"

    def ElectronP3D(self):
        p = super(BeamAngleShiftUniverse,self).ElectronP3D()
        return Utilities.rotateVector(p, self.rotation_angle, self.rotation_axis)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [BeamAngleShiftUniverse(chain, i, j) for j in [True,False] for i in OneSigmaShift]


class GeantHadronUniverse(ROOT.PlotUtils.GeantHadronUniverse(ROOT.PythonMinervaUniverse), CVUniverse, object):
   def __init__(self,chain,nsigma,pdg):
       super(GeantHadronUniverse,self).__init__(chain,nsigma,pdg)
       super(ROOT.PlotUtils.GeantHadronUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

   @staticmethod
   def GetSystematicsUniverses(chain):
       return [GeantHadronUniverse(chain,i,j) for j in SystematicsConfig.GEANT_PARTICLES for i in OneSigmaShift]

class TargetMassUniverse(ROOT.PlotUtils.TargetMassScintillatorUniverse(ROOT.PythonMinervaUniverse),CVUniverse,object):
    def __init__(self,chain,nsigma):
        super(TargetMassUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.TargetMassScintillatorUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    def GetStandardWeight(self):
        weight = super(TargetMassUniverse,self).GetStandardWeight()
        weight*= self.GetWeightRatioToCV()
        return weight
    

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [TargetMassUniverse(chain, i) for i in OneSigmaShift]

class MKModelUniverse(CVUniverse,object):
    def __init__(self,chain,nsigma):
        super(MKModelUniverse,self).__init__(chain,nsigma)
        self.reweighter = ROOT.PlotUtils.MKReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)()

    def IsVerticalOnly(self):
        return True

    def GetStandardWeight(self):
        weight = super(MKModelUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    def ShortName(self):
        return "MK_model"

    def LatexName(self):
        return "MK Model"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MKModelUniverse(chain,1)]


class FSIWeightUniverse(CVUniverse,object):
    def __init__(self,chain,nsigma,iweight):
        super(FSIWeightUniverse,self).__init__(chain,nsigma)
        self.reweighter = ROOT.PlotUtils.FSIReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)((iweight+1)//2,(iweight+1)%2)

    def IsVerticalOnly(self):
        return True

    def GetStandardWeight(self):
        weight = super(FSIWeightUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    def ShortName(self):
        return "fsi_weight"

    def LatexName(self):
        return "FSI weight"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [FSIWeightUniverse(chain,1,i) for i in range(3)]

class SusaValenciaUniverse(CVUniverse,object):
    def __init__(self,chain,nsigma):
        super(SusaValenciaUniverse,self).__init__(chain,nsigma)
        self.reweighter = ROOT.PlotUtils.SuSAFromValencia2p2hReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)()

    def IsVerticalOnly(self):
        return True

    def GetLowRecoil2p2hWeight(self):
        return 1.0

    def GetRPAWeight(self):
        return 1.0

    def ShortName(self):
        return "SuSA_Valencia_Weight"

    def LatexName(self):
        return "SuSA Valencia Weight"

    def GetStandardWeight(self):
        weight = super(SusaValenciaUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [SusaValenciaUniverse(chain,1)]

class LeakageUniverse(CVUniverse,object):
    def __init__(self,chain,nsigma):
        super(LeakageUniverse,self).__init__(chain,nsigma)

    def GetLeakageCorrection(self):
        return super(LeakageUniverse,self).GetLeakageCorrection() + ( self.nsigma*SystematicsConfig.LEAKAGE_SYSTEMATICS if abs(self.mc_primaryLepton) ==11 else 0)

    def ShortName(self):
        return "Leakage_Uncertainty"

    def LatexName(self):
        return "Leakage Unvertainty"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [LeakageUniverse(chain,i) for i in OneSigmaShift]

class BkgTuneUniverse(CVUniverse,object):
    def __init__(self,chain,nsigma,s):
        super(BkgTuneUniverse,self).__init__(chain,nsigma)
        if s == "FHCPt_tune1":
            self.pcweighter = pcweight.FHCPtTuningWeightAlt()
        elif s == "FHCPt_tune2":
            self.pcweighter = pcweight.FHCPtTuningWeight()
        else:
            raise ValueError("Unknown bkgtune method: {}".format(s))

    def IsVerticalOnly(self):
        return True

    def ShortName(self):
        return "bkg_tune"

    def LatexName(self):
        return "Background Tune strategy"

    @staticmethod
    def GetSystematicsUniverses(chain):
         return [BkgTuneUniverse(chain,1,i) for i in ["FHCPt_tune1","FHCPt_tune2"]]


def GetAllSystematicsUniverses(chain,is_data,is_pc =False,exclude=None,playlist=None):
    #use list because I want to control the order, process cv first, then vertical shifts, then lateral shifts
    universes = []
    CVUniverse.is_pc = is_pc
    CVUniverse.LeafGetters= {}
    if is_data:
        #data has only cv universe
        universes.append(CVUniverse(chain, None))
    else:
        #append cv universe
        universes.append(CVUniverse(chain,0))
        
        #Set Playlist, only MC cares about playlist
        if playlist is None:
            #attempt guess playlist from the chain
            playlist = Utilities.PlaylistLookup(chain.GetValue("mc_run",0))

        if not is_pc:
            CVUniverse.SetPlaylist(playlist)
            #Set NuE constraint
            CVUniverse.SetNuEConstraint(SystematicsConfig.USE_NUE_CONSTRAINT)
        else:
            CVUniverse.SetPlaylist("dummy")
            CVUniverse.SetNuEConstraint(False)

        #Set nu_type
        CVUniverse.SetAnalysisNuPDG(SystematicsConfig.AnaNuPDG)

        CVUniverse.SetNonResPiReweight(True)

        if USE_MNVTUNE_V1:
            use_deuterium = V1_ADD_DEUTERIUM
            use_zexp = V1_ADD_ZEXP
        elif USE_MNVTUNE_V4P3P0 or USE_MNVTUNE_V4P3P1:
            use_deuterium = True
            use_zexp = False
        else:
            use_deuterium = True
            use_zexp = V4P4P1_ADD_ZEXP

        CVUniverse.SetDeuteriumGeniePiTune(use_deuterium)
        CVUniverse.SetZExpansionFaReweight(use_zexp)
        CVUniverse.SetNFluxUniverses(SystematicsConfig.NUM_FLUX_UNIVERSE)
        CVUniverse.RPAMaterials(True)

        if chain.GetTree().GetName() == "Truth":
            CVUniverse.SetTruth(True)

        if exclude is None or "all" not in exclude:
            # Vertical shift first to skip some cut calculation
            #Flux universe
            universes.extend(FluxUniverse.GetSystematicsUniverses(chain ))

            #Genie universe
            universes.extend(GenieUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieRvx1piUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieFaCCQEUniverse.GetSystematicsUniverses(chain ))

            # #2p2h universes
            universes.extend(Universe2p2h.GetSystematicsUniverses(chain ))

            #RPA universe:
            universes.extend(RPAUniverse.GetSystematicsUniverses(chain ))

            #LowQ2PionUniverse
            universes.extend(LowQ2PionUniverse.GetSystematicsUniverses(chain ))

            # #birk shift universe
            # #universes.extend(BirksShiftUniverse.GetSystematicsUniverses(chain ))

            # MKModelUniverse
            universes.extend(MKModelUniverse.GetSystematicsUniverses(chain ))

            #FSIWeighUniverse
            if USE_MNVTUNE_V1 or USE_MNVTUNE_V4P3P0:
                universes.extend(FSIWeightUniverse.GetSystematicsUniverses(chain ))

            #SuSAValenciaUniverse
            universes.extend(SusaValenciaUniverse.GetSystematicsUniverses(chain ))

            #hadron reweight shifting universe
            universes.extend(GeantHadronUniverse.GetSystematicsUniverses(chain ))

            #bkgtune universe
            #universes.extend(BkgTuneUniverse.GetSystematicsUniverses(chain ))

            #target mass universe
            universes.extend(TargetMassUniverse.GetSystematicsUniverses(chain ))

            #Lateral Universes:
            #Electron momentum universe
            if abs(SystematicsConfig.AnaNuPDG)==12:
                #Electron energy universe
                universes.extend(ElectronEnergyShiftUniverse.GetSystematicsUniverses(chain ))
                #Electron angle universe
                universes.extend(ElectronAngleShiftUniverse.GetSystematicsUniverses(chain ))
            elif abs(SystematicsConfig.AnaNuPDG)==14:
                universes.extend(MuonUniverseMinerva.GetSystematicsUniverses(chain ))
                universes.extend(MuonUniverseMinos.GetSystematicsUniverses(chain ))
            else:
                raise ValueError ("AnaNuPDG should be \pm 12 or 14, but you set {}".format(SystematicsConfig.AnaNuPDG))

            # #beam angle shift universe
            universes.extend(BeamAngleShiftUniverse.GetSystematicsUniverses(chain ))
            #particle response shift universe
            universes.extend(ResponseUniverse.GetSystematicsUniverses(chain ))
            #leakage universe
            universes.extend(LeakageUniverse.GetSystematicsUniverses(chain ))




    # Group universes in dict.
    univ_dict = OrderedDict()
    for univ in universes:
        univ_dict.setdefault(univ.ShortName(), []).append(univ)

    if exclude is not None and len(univ_dict)>1:
        for i in exclude:
            if i in univ_dict:
                del univ_dict[i]

    return univ_dict

#code for testing new cv universe.
if __name__ == "__main__":

    #path = "/minerva/data/users/hsu/merged_files/merged-1558038217.root"
    path = "/pnfs/minerva/persistent/users/jyhan/NuECCQE/v21r1p1_recoilE_final/mcme1A/grid/central_value/minerva/ana/v21r1p1/00/11/00/17/SIM_minerva_00110017_Subruns_0325_NuECCQE_Ana_Tuple_v21r1p1.root"
    
    chain = ROOT.TChain("NuECCQE")
    chainWrapper = PlotUtils.ChainWrapper("NuECCQE")
    chain.Add(path)
    chainWrapper.Add(path)
    chainWrapper.GetValue("prong_part_score",0)
    univs = GetAllSystematicsUniverses(chainWrapper,False)
    for i in range(0,1):
        univ = univs["Genie"][0]
        univ.SetEntry(i)
        chain.GetEntry(i)
        print(univ.GetWeight())
        #print univ.GetVecElem("prong_part_E",0,3)
        e =  univ.GetVecOfVecDouble("prong_part_E")
        print(e[0].size())
        print(e[0][0],e[0][1],e[0][2])
        print(chainWrapper.GetValue("prong_part_E",i,0))
        print(chain.prong_part_E[0][0],chain.prong_part_E[0][1],chain.prong_part_E[0][2])
        univ2 = univs["Flux"][0]
        univ2.SetEntry(i)
        print(univ.UseNuEConstraint())
        print(univ2.UseNuEConstraint())
        print(univ2.GetWeight())
        print(univ.mc_FSPartPDG)
        #for _ in univs["eltheta"]:
        #    print _.shift_angle


    #hist = PlotUtils.HistWrapper(ROOT.PythonMinervaUniverse)("name","title",5,0,10,map)

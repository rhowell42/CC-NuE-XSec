"""
Shared AnalysisConfig implementation for CC-NuE-XSec analysis configs.

Per-analysis AnalysisConfig modules should import _AnalysisConfig from here
and keep their own argument parsing / defaults. This removes duplicated class
logic while preserving each analysis's CLI behavior.
"""

import ROOT

ROOT.PyConfig.IgnoreCommandLineOptions = True
# ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gROOT.SetBatch()

import os
import pprint


class _AnalysisConfig(object):
    Defaults = {
        "data_types": [
            "data",
            "mc",
        ],
    }
    ALLOWED_HELICITIES = ["FHC", "RHC"]

    def __init__(self, plot_tag_in_plot_path=True, **kwargs):
        params = _AnalysisConfig.Defaults.copy()
        params.update(kwargs)

        self._plot_tag_in_plot_path = plot_tag_in_plot_path
        self._config_keys = set()
        for key, value in params.items():
            self._config_keys.add(key)
            setattr(self, key, value)

        retained_dts = []
        for dt in self.data_types:
            if (self.mc_only and "data" in dt.lower()) or (
                self.data_only and "mc" in dt.lower()
            ):
                continue
            retained_dts.append(dt)

        self.data_types = retained_dts

    def __repr__(self):
        my_dict = dict([(k, getattr(self, k)) for k in self._config_keys])
        return pprint.pformat(my_dict)

    @property
    def helicity(self):
        return self._helicity

    @helicity.setter
    def helicity(self, value):
        value_upper = value.upper()
        if value_upper not in _AnalysisConfig.ALLOWED_HELICITIES:
            raise NameError(
                "Allowed helicities are '%s', not '%s'"
                % (value, _AnalysisConfig.ALLOWED_HELICITIES)
            )

        if "helicity" not in self._config_keys:
            self._config_keys.add("helicity")
        self._helicity = value_upper

    @property
    def right_sign_electron_pdg(self):
        """Sign of the PDG code for "right sign" in this configuration"""
        return 1 if self.helicity == "FHC" else -1  # electron is +11; positron is -11

    def DataTypeNtupleList(self):
        filename_config = {
            "proc_pass": self.processing_pass,
            "helicity": self.helicity,
        }
        for dt in self.data_types:
            filename_config.update({"data_type": dt})
            filename = NTUPLE_FILENAME_FORMAT % filename_config
            fullpaths = []
            for root, dirs, files in os.walk(NTUPLE_PATH):
                if filename in files:
                    fullpaths.append(os.path.join(root, filename))
            if len(fullpaths) == 1:
                yield dt, fullpaths[-1]
            elif len(fullpaths) > 1:
                raise Exception(
                    "Multiple matches for data type specification '%s': %s"
                    % (dt, fullpaths)
                )
            else:
                continue

    def FilePath(self, top_dir, tier_tag, playlist, data_tag, type_tag):
        return "{}/{}_{}{}_{}".format(top_dir, tier_tag, data_tag, playlist, type_tag)

    def SelectionHistoPath(self, playlist, is_data, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "kin_dist" + ("test" if self.testing else ""),
            playlist,
            "data" if is_data else "mc",
            self.selection_tag
            + "_"
            + self.ntuple_tag
            + ("_" + str(self.count[0]) if self.count[0] is not None else "")
            + ".root",
        )

    def CutStudyPath(self, playlist, is_data, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "cut_study" + ("test" if self.testing else ""),
            playlist,
            "data" if is_data else "mc",
            self.selection_tag
            + "_"
            + self.ntuple_tag
            + ("_" + str(self.count[0]) if self.count[0] is not None else "")
            + ".root",
        )

    def TruthHistoPath(self, playlist, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "truth_dist" + ("test" if self.testing else ""),
            playlist,
            "mc",
            self.selection_tag
            + "_"
            + self.ntuple_tag
            + ("_" + str(self.count[0]) if self.count[0] is not None else "")
            + ".root",
        )

    def UnfoldedHistoPath(self, playlist, tag, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "unfolded" + ("test" if self.testing else ""),
            playlist,
            "",
            self.selection_tag + "_" + self.ntuple_tag + "_" + tag + ".root",
        )

    def XSecHistoPath(self, playlist, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "xsec" + ("test" if self.testing else ""),
            playlist,
            "",
            self.selection_tag + "_" + self.ntuple_tag + ".root",
        )

    def BackgroundFitPath(self, playlist, tag, is_output=True):
        return self.FilePath(
            self.output_dir if is_output else self.input_dir,
            "bkgfit",
            playlist,
            "",
            tag + "_" + self.selection_tag + "_" + self.ntuple_tag + ".root",
        )

    def PlotPath(self, plot_name, sideband, tag=""):
        tail = self.selection_tag + "_" + tag
        if self._plot_tag_in_plot_path:
            tail = tail + "_" + self.plot_tag
        return self.FilePath(
            self.output_dir,
            "plot/" + plot_name,
            sideband,
            "",
            tail,
        )

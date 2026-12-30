"""Common UnfoldingConfig presets.

Each analysis UnfoldingConfig imports one preset to avoid duplicated literals
while preserving per-analysis values.
"""

HISTOGRAMS_TO_UNFOLD_BIASED_NEUTRINO_ENERGY = [
    "Biased Neutrino Energy",
    # "Visible Energy vs q3",
    # "q0 vs q3",
    # "Electron Theta vs q3",
    # "Electron Energy vs q3",
    # "Front dEdX vs q3",
    # "Psi vs q3"
]

HISTOGRAMS_TO_UNFOLD_BIASED_NEUTRINO_ENERGY_NUE = [
    "Biased Neutrino Energy",
    # "Estimator vs Proton Length",
    # "Estimator vs Front dEdX",
    # "Estimator vs Lepton Pt",
    # "Estimator vs Available Energy",
    # "Visible Energy vs q3",
    # "q0 vs q3",
    # "Electron Theta vs q3",
    # "Electron Energy vs q3",
    # "Front dEdX vs q3",
    # "Psi vs q3"
]

HISTOGRAMS_TO_UNFOLD_ANTINUMU = [
    "Visible Energy vs Lepton Pt",
    "Visible Energy vs q3",
    # "q0 vs q3",
    # "Electron Theta vs q3",
    # "Electron Energy vs q3",
    # "Front dEdX vs q3",
    # "Psi vs q3"
]

HISTOGRAMS_TO_UNFOLD_NUMU = [
    "Visible Energy vs q3",
    "Visible Energy vs Lepton Pt",
    # "q0 vs q3",
    # "Electron Theta vs q3",
    # "Electron Energy vs q3",
    # "Front dEdX vs q3",
    # "Psi vs q3"
]

HISTOGRAMS_TO_UNFOLD_ELASTIC = [
    # "Biased Neutrino Energy",
    "Lepton Energy",
    # "Estimator vs Proton Length",
    # "Estimator vs Front dEdX",
    # "Estimator vs Lepton Pt",
    # "Estimator vs Available Energy",
    # "Visible Energy vs q3",
    # "q0 vs q3",
    # "Electron Theta vs q3",
    # "Electron Energy vs q3",
    # "Front dEdX vs q3",
    # "Psi vs q3"
]

REGULATION_PARAMETERS_DEFAULT = {"Visible Energy vs q3": 15, "Visible Energy vs Lepton Pt": 10}

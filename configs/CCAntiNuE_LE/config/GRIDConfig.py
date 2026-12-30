import sys
from configs.CommonGRIDConfig import build_grid_config

PLAYLISTS = {
    "FHC": [
        "me1A_nx",
        "me1B_nx",
        "me1C_nx",
        "me1D_nx",
        "me1E_nx",
        "me1F_nx",
        "me1G_nx",
        "me1L_nx",
        "me1M_nx",
        "me1N_nx",
        "me1O_nx",
        "me1P_nx",
    ],
    "RHC": [
        "Minerva5",
    ],
    "FHC_NCDIF": [
        "me1A_NCDIF",
        "me1B_NCDIF",
        "me1C_NCDIF",
        "me1D_NCDIF",
    ],
    "FHC_Extended_2p2h": ["me1A_ext_2p2h"],
}

parser, gridargs, anaargs, PLAYLISTS = build_grid_config(PLAYLISTS)

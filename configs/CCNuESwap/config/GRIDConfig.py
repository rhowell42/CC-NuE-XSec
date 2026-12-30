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
        "me5A_nx",
        "me6A_nx",
        "me6B_nx",
        "me6C_nx",
        "me6D_nx",
        "me6E_nx",
        "me6F_nx",
        "me6G_nx",
        "me6H_nx",
        "me6I_nx",
        "me6J_nx",
    ],
}

parser, gridargs, anaargs, PLAYLISTS = build_grid_config(PLAYLISTS, include_bignue=True)

#!/bin/bash

declare -a PDGS=("14" "-14" "12" "-12")
declare -a RHC_PLAYLISTS=("5A" "6A" "6B" "6C" "6D" "6E" "6F" "6G" "6H" "6I" "6J")

for pdg in "${PDGS[@]}"
do
    if [ "${pdg}" -eq 14 ]; then
        FLAVOR=numu
    elif [ "${pdg}" -eq -14 ]; then
        FLAVOR=numubar
    elif [ "${pdg}" -eq -12 ]; then
        FLAVOR=nuebar
    else
        FLAVOR=nue
    fi

    madd flux-gen2thin-pdg"$pdg"-minervame1M.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1G_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1L_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1M_"$FLAVOR".root
    cp flux-gen2thin-pdg"$pdg"-minervame1M.root flux-g4numiv6-pdg"$pdg"-minervame1M.root

    madd flux-gen2thin-pdg"$pdg"-minervame1N.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1N_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1O_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1P_"$FLAVOR".root
    cp flux-gen2thin-pdg"$pdg"-minervame1N.root flux-g4numiv6-pdg"$pdg"-minervame1N.root

    madd flux-gen2thin-pdg"$pdg"-minervame1D.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1A_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1B_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1C_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1D_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1E_"$FLAVOR".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME1F_"$FLAVOR".root
    cp flux-gen2thin-pdg"$pdg"-minervame1D.root flux-g4numiv6-pdg"$pdg"-minervame1D.root
    
    cp /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME5A_"$FLAVOR".root flux-gen2thin-pdg"$pdg"-minervame5A.root 
    cp flux-gen2thin-pdg"$pdg"-minervame5A.root flux-g4numiv6-pdg"$pdg"-minervame5A.root

    madd flux-gen2thin-pdg"$pdg"-minervame6A.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-11-27*hists/ME6*_"$FLAVOR".root
    cp flux-gen2thin-pdg"$pdg"-minervame6A.root flux-g4numiv6-pdg"$pdg"-minervame6A.root
done

#!/bin/bash

declare -a PDGS=("14" "-14" "12" "-12")
declare -a RHC_PLAYLISTS=("5A" "6A" "6B" "6C" "6D" "6E" "6F" "6G" "6H" "6I" "6J")

for pdg in "${PDGS[@]}"
do
    madd flux-gen2thin-pdg"$pdg"-minervame1M.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1G_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1L_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1M_"$pdg".root
    cp flux-gen2thin-pdg"$pdg"-minervame1M.root flux-g4numiv6-pdg"$pdg"-minervame1M.root

    madd flux-gen2thin-pdg"$pdg"-minervame1N.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1N_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1O_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1P_"$pdg".root
    cp flux-gen2thin-pdg"$pdg"-minervame1N.root flux-g4numiv6-pdg"$pdg"-minervame1N.root

    madd flux-gen2thin-pdg"$pdg"-minervame1D.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1A_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1B_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1C_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1D_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1E_"$pdg".root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME1F_"$pdg".root
    cp flux-gen2thin-pdg"$pdg"-minervame1D.root flux-g4numiv6-pdg"$pdg"-minervame1D.root
    
    cp /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME5A_"$pdg".root flux-gen2thin-pdg"$pdg"-minervame5A.root 
    cp flux-gen2thin-pdg"$pdg"-minervame5A.root flux-g4numiv6-pdg"$pdg"-minervame5A.root

    madd flux-gen2thin-pdg"$pdg"-minervame6A.root /pnfs/minerva/scratch/users/rhowell/*generate_flux_2026-08-24*hists/ME6*_"$pdg".root
    cp flux-gen2thin-pdg"$pdg"-minervame6A.root flux-g4numiv6-pdg"$pdg"-minervame6A.root
done

#!/bin/bash

FHC_PLAYLISTS=("1A" "1B" "1C" "1D" "1E" "1F" "1G" "1L" "1M" "1N" "1O" "1P")
RHC_PLAYLISTS=("5A" "6A" "6B" "6C" "6D" "6E" "6F" "6G" "6H" "6I" "6J")
FLAVORS=("e" "mu")
HELICITY=("1" "-1")
HORNCURRENT=("--FHC" "--RHC")

echo "Beginning run over FHC playlists"
for playlist in "${FHC_PLAYLISTS[@]}"
do
    python gridFlux.py --FHC --playlist "$playlist" --scratch --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_generateFlux_2026-08-24.tar.gz --memory 4000
done

echo "Beginning run over RHC playlists"
for playlist in "${RHC_PLAYLISTS[@]}"
do
    python gridFlux.py --RHC --playlist "$playlist" --scratch --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_generateFlux_2026-08-24.tar.gz --memory 4000
done

echo "Done!"

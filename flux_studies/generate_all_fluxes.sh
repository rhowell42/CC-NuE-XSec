#!/bin/bash

FHC_PLAYLISTS=("1A" "1B" "1C" "1D" "1E" "1F" "1G" "1L" "1M" "1N" "1O" "1P")
RHC_PLAYLISTS=("5A" "6A" "6B" "6C" "6D" "6E" "6F" "6G" "6H" "6I" "6J")
LE_PLAYLISTS=("LE1" "LE5" "LE13C")

TARBALL="$1"

echo "Beginning run over FHC playlists"
for playlist in "${FHC_PLAYLISTS[@]}"
do
    python gridFlux.py --playlist "$playlist" --scratch --tarball "$TARBALL" --memory 4000
done

echo "Beginning run over RHC playlists"
for playlist in "${RHC_PLAYLISTS[@]}"
do
    python gridFlux.py --playlist "$playlist" --scratch --tarball "$TARBALL" --memory 4000
done

echo "Beginning run over LE playlists"
for playlist in "${LE_PLAYLISTS[@]}"
do
    python gridFlux.py --playlist "$playlist" --scratch --tarball "$TARBALL" --memory 4000
done

echo "Done!"

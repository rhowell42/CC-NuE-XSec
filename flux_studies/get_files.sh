#!/bin/bash

declare -a RHC_PLAYLISTS=("5A" "6A" "6B" "6C" "6D" "6E" "6F" "6G" "6H" "6I" "6J")
declare -a FHC_PLAYLISTS=("1A" "1B" "1C" "1D" "1E" "1F" "1G" "1L" "1M" "1N" "1O" "1P")
PLAYLISTS=( "${FHC_PLAYLISTS[@]}" "${RHC_PLAYLISTS[@]}" )

for i in "${PLAYLISTS[@]}"
do
    ls /pnfs/minerva/persistent/DataPreservation/p8BigGENIE/Playlist"$i"/*.root > file_option/P8_Playlist"$i"_BigGenie.txt
    sed -i 's:/pnfs/minerva:root\://fndcadoor.fnal.gov\:1094/pnfs/fnal.gov/usr/minerva:g' file_option/P8_Playlist"$i"_BigGenie.txt
done

declare -a ncdiffplaylists=("A" "B" "C" "D" "E" "F" "G")
declare -a playlists=("A" "B" "C" "D" "E" "F" "G" "H" "I" "J")

echo "RUNNING NCDIFFSIGNAL JOBS"
python gridSelection.py --playlist me5A_p8_NCDiff --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 

for i in "${ncdiffplaylists[@]}"
do
   python gridSelection.py --playlist me6"$i"_p8_NCDiff --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
done

echo "DONE RUNNING NCDIFFSIGNAL JOBS"
echo "RUNNING AUDIT JOBS"

python gridSelection.py --playlist me5A_p8 --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
python gridSelection.py --playlist me5A_p8_BigGenie --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
python gridSelection.py --playlist me5A_p8 --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --data_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 

for i in "${playlists[@]}"
do
   python gridSelection.py --playlist me6"$i"_p8 --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
   python gridSelection.py --playlist me6"$i"_p8_BigGenie --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --mc_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
   python gridSelection.py --playlist me6"$i"_p8 --ntuple_tag MAD --use-sideband dEdX --truth --cal_POT --data_only --selection_tag paper --tarball /pnfs/minerva/resilient/tarballs/rhowell-CCNUE_selection_2026-08-18.tar.gz --scratch 
done

echo "DONE RUNNING AUDIT JOBS"

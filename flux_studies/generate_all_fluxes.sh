#!/bin/bash

FHC_PLAYLISTS=("ME1A" "ME1B" "ME1C" "ME1D" "ME1E" "ME1F" "ME1G" "ME1L" "ME1M" "ME1N" "ME1O" "ME1P")
RHC_PLAYLISTS=("ME5A" "ME6A" "ME6B" "ME6C" "ME6D" "ME6E" "ME6F" "ME6G" "ME6H" "ME6I" "ME6J")
LE_PLAYLISTS=("LE1" "LE5" "LE13C")

TARBALL="$1"
MAX_ATTEMPTS=5
FAILED_SUBMISSIONS="failed_flux_submissions.sh"
submission_failed=0

submit_playlist() {
    local playlist="$1"
    local attempt=1

    while (( attempt <= MAX_ATTEMPTS )); do
        echo "Submitting playlist $playlist (attempt $attempt of $MAX_ATTEMPTS)"
        if python gridFlux.py --playlist "$playlist" --scratch --tarball "$TARBALL" --memory 4000; then
            return 0
        fi

        if (( attempt < MAX_ATTEMPTS )); then
            echo "Submission failed for $playlist; retrying"
        fi
        ((attempt++))
    done

    printf '# Failed playlist %s after %d attempts at %s\n' \
        "$playlist" "$MAX_ATTEMPTS" "$(date '+%Y-%m-%d %H:%M:%S')" >> "$FAILED_SUBMISSIONS"
    printf 'python gridFlux.py --playlist %q --scratch --tarball %q --memory 4000\n' \
        "$playlist" "$TARBALL" >> "$FAILED_SUBMISSIONS"
    echo "Submission failed for $playlist after $MAX_ATTEMPTS attempts; recorded in $FAILED_SUBMISSIONS" >&2
    return 1
}

echo "Beginning run over FHC playlists"
for playlist in "${FHC_PLAYLISTS[@]}"
do
    submit_playlist "$playlist" || submission_failed=1
done

echo "Beginning run over RHC playlists"
for playlist in "${RHC_PLAYLISTS[@]}"
do
    submit_playlist "$playlist" || submission_failed=1
done

echo "Beginning run over LE playlists"
for playlist in "${LE_PLAYLISTS[@]}"
do
    submit_playlist "$playlist" || submission_failed=1
done

echo "Done!"
exit "$submission_failed"

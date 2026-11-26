#!/usr/bin/env bash

set -euo pipefail

usage() {
    echo "Usage: $0 [--dry-run] [DIRECTORY]" >&2
    exit 2
}

dry_run=0
if [[ "${1:-}" == "--dry-run" ]]; then
    dry_run=1
    shift
fi

if (($# > 1)); then
    usage
fi

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
directory=${1:-$script_dir}
if [[ ! -d "$directory" ]]; then
    echo "ERROR: directory does not exist: $directory" >&2
    exit 1
fi

shopt -s nullglob
declare -a sources=()
declare -a targets=()
declare -A planned_targets=()

add_mapping() {
    local source=$1
    local kind=$2
    local name=${source##*/}
    local suffix=${name#P8_Playlist}
    local playlist
    local target
    suffix=${suffix%_"$kind".txt}

    case "$suffix" in
        1|5|13C) playlist="le${suffix}" ;;
        *)       playlist="me${suffix}" ;;
    esac

    case "$kind" in
        MC)       target="$directory/playlist_mc${playlist}p8.txt" ;;
        Data)     target="$directory/playlist_data${playlist}p8.txt" ;;
        BigGenie) target="$directory/playlist_mc${playlist}_BigGeniep8.txt" ;;
        NCDIFF)   target="$directory/playlist_mc${playlist}_NCDiffp8.txt" ;;
        *)        return 2 ;;
    esac

    if [[ -e "$target" ]]; then
        echo "ERROR: destination already exists: $target" >&2
        return 1
    fi
    if [[ -n "${planned_targets[$target]:-}" ]]; then
        echo "ERROR: multiple sources map to destination: $target" >&2
        return 1
    fi

    planned_targets["$target"]=1
    sources+=("$source")
    targets+=("$target")
}

for kind in MC Data BigGenie NCDIFF; do
    for source in "$directory"/P8_Playlist*_"$kind".txt; do
        [[ -f "$source" ]] || continue
        add_mapping "$source" "$kind"
    done
done

if ((${#sources[@]} == 0)); then
    echo "No matching filelists found in $directory"
    exit 0
fi

for i in "${!sources[@]}"; do
    printf '%s -> %s\n' "${sources[$i]}" "${targets[$i]}"
    if ((dry_run == 0)); then
        mv -- "${sources[$i]}" "${targets[$i]}"
    fi
done

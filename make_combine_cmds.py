#!/usr/bin/env python3
import os
import re
import sys
import shlex
import argparse
import subprocess

argv_backup = sys.argv[:]
sys.argv = [sys.argv[0]]
from config.AnalysisConfig import AnalysisConfig

sys.argv = argv_backup

from typing import Dict, Optional, List, Tuple

RE_PLAYLIST_LINE = re.compile(r"^\s*playlist\s*=\s*(\S+)\s*$")
RE_SAMPLE_LINE = re.compile(r"^\s*sample\s*=\s*(mc|data)\s*$", re.IGNORECASE)
RE_NJOBS_LINE = re.compile(r"^\s*njobs\s*=\s*(\d+)\s*$")
RE_OUTTAG_LINE = re.compile(r"^\s*out_tag\s*=\s*(\S+)\s*$")
RE_RUNNING_COMMAND = re.compile(r"^\s*jobsub_submit\b")
RE_NOTES_STAMP = re.compile(r"(.+_\d{4}-\d{2}-\d{2}_\d{6})(?:_logs(?:_rerun)?)?\.txt$")

EXPECTED_MC_PLAYLISTS = ["le1", "le7", "le9", "le13C"]
EXPECTED_DATA_PLAYLISTS = [
    "le1",
    "le7",
    "le9",
    "le13A",
    "le13B",
    "le13C",
    "le13D",
    "le13E",
]


def strip_p6(s: str) -> str:
    return s[:-3] if s.endswith("_p6") else s


def count_root_files_for_playlist(path: str, playlist_raw: str) -> Dict[str, int]:
    counts = {"mc": 0, "data": 0, "other": 0, "ambiguous": 0, "total": 0}

    mc_prefix = f"kin_dist_mc{playlist_raw}_"
    data_prefix = f"kin_dist_data{playlist_raw}_"

    try:
        for fn in os.listdir(path):
            if not fn.endswith(".root"):
                continue

            is_mc = fn.startswith(mc_prefix)
            is_data = fn.startswith(data_prefix)

            if is_mc or is_data:
                counts["total"] += 1

            if is_mc and not is_data:
                counts["mc"] += 1
            elif is_data and not is_mc:
                counts["data"] += 1
            elif is_mc and is_data:
                counts["ambiguous"] += 1
            else:
                counts["other"] += 1

    except FileNotFoundError:
        pass

    return counts


def format_block_log(block: dict, file_counts: Dict[str, int]) -> List[str]:
    playlist_raw = block["playlist"]
    playlist = strip_p6(playlist_raw) if playlist_raw else None
    tag = block["selection_tag"]
    out_tag = block["out_tag"]
    config = block["config"]

    exp_mc = block["expected_mc_jobs"]
    exp_data = block["expected_data_jobs"]
    exp_total = exp_mc + exp_data

    in_dir = (
        f"/pnfs/minerva/scratch/users/qvuong/{config}/{out_tag}_{tag}_hists/"
        if config and out_tag
        else "(unknown)"
    )

    seen_mc = file_counts["mc"]
    seen_data = file_counts["data"]
    seen_total = file_counts["total"]

    lines = []
    lines.append("==================================================")
    lines.append(f"Config               : {config}")
    lines.append(f"Playlist             : {playlist} (raw: {playlist_raw})")
    lines.append(f"Selection tag        : {tag}")
    lines.append(f"Out tag              : {out_tag}")
    lines.append(f"Count/job MC         : {block['count_per_job_mc']}")
    lines.append(f"Count/job DATA       : {block['count_per_job_data']}")
    lines.append(f"Input dir            : {in_dir}")
    lines.append(f"Expected MC jobs     : {exp_mc}")
    lines.append(f"Expected DATA jobs   : {exp_data}")
    lines.append(f"Expected TOTAL       : {exp_total}")
    lines.append(f"Seen MC ROOT files   : {seen_mc}")
    lines.append(f"Seen DATA ROOT files : {seen_data}")
    lines.append(f"Seen TOTAL ROOT files: {seen_total}")
    if file_counts["ambiguous"] or file_counts["other"]:
        lines.append(f"Seen ambiguous ROOT files: {file_counts['ambiguous']}")
        lines.append(f"Seen other ROOT files    : {file_counts['other']}")

    if seen_mc != exp_mc:
        lines.append(f"[WARN] MC mismatch (expected {exp_mc}, saw {seen_mc})")
    else:
        lines.append("[OK] MC count matches")

    if seen_data != exp_data:
        lines.append(f"[WARN] DATA mismatch (expected {exp_data}, saw {seen_data})")
    else:
        lines.append("[OK] DATA count matches")

    if seen_total != exp_total:
        lines.append(f"[WARN] TOTAL mismatch (expected {exp_total}, saw {seen_total})")
    else:
        lines.append("[OK] TOTAL count matches")

    lines.append("==================================================")
    lines.append("")
    return lines


def block_ok(block: dict, file_counts: Dict[str, int]) -> Tuple[bool, bool]:
    ok_mc = file_counts["mc"] == block["expected_mc_jobs"]
    ok_data = file_counts["data"] == block["expected_data_jobs"]
    return ok_mc, ok_data


def scan_block(block: dict, log_sink: Optional[List[str]] = None) -> bool:
    """
    Count-only scan.
    Returns True if any warning was seen for this block.
    """
    if not block:
        return True

    playlist_raw = block["playlist"]
    tag = block["selection_tag"]
    out_tag = block["out_tag"]
    config = block["config"]

    if not playlist_raw or not tag or not out_tag or not config:
        msg = f"[WARN] Incomplete block, skipping: {block}"
        print(msg, file=sys.stderr)
        if log_sink is not None:
            log_sink.append(msg)
            log_sink.append("")
        return True

    in_dir = f"/pnfs/minerva/scratch/users/qvuong/{config}/{out_tag}_{tag}_hists/"
    file_counts = count_root_files_for_playlist(in_dir, playlist_raw)
    ok_mc, ok_data = block_ok(block, file_counts)

    lines = format_block_log(block, file_counts)
    print("\n".join(lines))
    if log_sink is not None:
        log_sink.extend(lines)

    return not (ok_mc and ok_data)


def combined_output_path(
    playlist: str, selection_tag: str, is_data: bool, ntuple_tag: str = "MAD"
) -> str:
    old_playlist = getattr(AnalysisConfig, "playlist", None)
    old_selection_tag = getattr(AnalysisConfig, "selection_tag", None)
    old_ntuple_tag = getattr(AnalysisConfig, "ntuple_tag", None)

    try:
        AnalysisConfig.playlist = playlist
        AnalysisConfig.selection_tag = selection_tag
        AnalysisConfig.ntuple_tag = ntuple_tag
        return AnalysisConfig.SelectionHistoPath(playlist, is_data)
    finally:
        AnalysisConfig.playlist = old_playlist
        AnalysisConfig.selection_tag = old_selection_tag
        AnalysisConfig.ntuple_tag = old_ntuple_tag


def run_combine(block: dict, dry_run: bool, log_sink: Optional[List[str]] = None):
    playlist_raw = block["playlist"]
    playlist = strip_p6(playlist_raw)
    tag = block["selection_tag"]
    out_tag = block["out_tag"]
    config = block["config"]
    in_dir = f"/pnfs/minerva/scratch/users/qvuong/{config}/{out_tag}_{tag}_hists/"

    cmd = [
        "python",
        "combine_file_RCDS.py",
        "--playlist",
        playlist,
        "--i",
        in_dir,
        "--cal_POT",
        "--ntuple_tag",
        "MAD",
        "--selection_tag",
        tag,
    ]

    print("Command:")
    print(" ", " ".join(cmd))
    if log_sink is not None:
        log_sink.append("Command:")
        log_sink.append("  " + " ".join(cmd))
        log_sink.append("")

    if dry_run:
        print("[DRY-RUN] would execute combine_file_RCDS.py")
        if log_sink is not None:
            log_sink.append("[DRY-RUN] would execute combine_file_RCDS.py")
            log_sink.append("")
    else:
        print("[RUNNING] combine_file_RCDS.py")
        if log_sink is not None:
            log_sink.append("[RUNNING] combine_file_RCDS.py")
            log_sink.append("")
        subprocess.run(cmd, input="\n", text=True, check=False)


def run_hadd_fhc(selection_tag: str, dry_run: bool, log_sink=None):
    mc_files = [
        combined_output_path(pl, selection_tag, False) for pl in EXPECTED_MC_PLAYLISTS
    ]
    data_files = [
        combined_output_path(pl, selection_tag, True) for pl in EXPECTED_DATA_PLAYLISTS
    ]

    mc_dir = os.path.dirname(mc_files[0]) if mc_files else "."
    data_dir = os.path.dirname(data_files[0]) if data_files else "."

    out_mc = os.path.join(mc_dir, f"kin_dist_mcleFHC_{selection_tag}_MAD.root")
    out_data = os.path.join(data_dir, f"kin_dist_dataleFHC_{selection_tag}_MAD.root")

    missing_mc = [f for f in mc_files if not os.path.exists(f)]
    missing_data = [f for f in data_files if not os.path.exists(f)]

    lines = []
    lines.append("################ FHC MERGE CHECK ################")
    lines.append(f"Selection tag : {selection_tag}")
    lines.append(f"MC output dir : {mc_dir}")
    lines.append(f"DATA output dir: {data_dir}")
    lines.append(f"Found MC      : {len(mc_files) - len(missing_mc)}/{len(mc_files)}")
    lines.append(
        f"Found DATA    : {len(data_files) - len(missing_data)}/{len(data_files)}"
    )

    if missing_mc:
        lines.append("[WARN] Missing MC files:")
        lines.extend([f"  {x}" for x in missing_mc])
    else:
        lines.append("[OK] All MC playlist outputs are present")

    if missing_data:
        lines.append("[WARN] Missing DATA files:")
        lines.extend([f"  {x}" for x in missing_data])
    else:
        lines.append("[OK] All DATA playlist outputs are present")

    print("\n".join(lines))
    if log_sink is not None:
        log_sink.extend(lines)
        log_sink.append("")

    if missing_mc or missing_data:
        msg = "[SKIP] Not running hadd because not all expected merged playlist outputs exist"
        print(msg)
        if log_sink is not None:
            log_sink.append(msg)
            log_sink.append("")
        return

    cmd_mc = ["hadd", "-f", out_mc] + mc_files
    cmd_data = ["hadd", "-f", out_data] + data_files

    print("FHC MC hadd command:")
    print(" ", " ".join(cmd_mc))
    print("FHC DATA hadd command:")
    print(" ", " ".join(cmd_data))

    if log_sink is not None:
        log_sink.append("FHC MC hadd command:")
        log_sink.append("  " + " ".join(cmd_mc))
        log_sink.append("FHC DATA hadd command:")
        log_sink.append("  " + " ".join(cmd_data))
        log_sink.append("")

    if dry_run:
        print("[DRY-RUN] would run FHC MC/DATA hadd")
        if log_sink is not None:
            log_sink.append("[DRY-RUN] would run FHC MC/DATA hadd")
            log_sink.append("")
    else:
        print("[RUNNING] hadd for FHC MC")
        subprocess.run(cmd_mc, check=False)
        print("[RUNNING] hadd for FHC DATA")
        subprocess.run(cmd_data, check=False)


def parse_jobsub_command(line: str) -> Dict[str, Optional[str]]:
    """
    Parse the printed jobsub_submit command line and recover:
      config, playlist, sample, count, selection_tag, out_tag
    """
    result = {
        "config": None,
        "playlist": None,
        "sample": None,
        "count": None,
        "selection_tag": None,
        "out_tag": None,
    }

    try:
        toks = shlex.split(line.strip())
    except ValueError:
        return result

    wrapper_idx = None
    for i, tok in enumerate(toks):
        if tok.startswith("file://") and tok.endswith(".sh"):
            wrapper_idx = i
            break

    if wrapper_idx is None:
        return result

    tail = toks[wrapper_idx + 1 :]
    if len(tail) < 6:
        return result

    result["config"] = tail[0]
    result["playlist"] = tail[1]
    result["sample"] = tail[2]
    result["count"] = tail[3]
    result["selection_tag"] = tail[4]
    result["out_tag"] = tail[5]
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("runningNotes", help="runningNotes.txt file")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands only, do not execute combine_file_RCDS.py or hadd",
    )
    parser.add_argument(
        "--max-blocks",
        type=int,
        default=None,
        help="Maximum number of playlist groups to process (default: all)",
    )
    args = parser.parse_args()

    notes_basename = os.path.basename(args.runningNotes)
    m_notes = RE_NOTES_STAMP.match(notes_basename)
    notes_stamp = m_notes.group(1) if m_notes else "UNKNOWN"

    grouped: Dict[Tuple[str, str, str, str], dict] = {}
    log_lines: List[str] = []
    tags_seen = set()
    global_warning = False

    current_playlist = None
    current_sample = None
    current_njobs = None
    current_out_tag = None

    with open(args.runningNotes, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            m = RE_PLAYLIST_LINE.match(line)
            if m:
                current_playlist = m.group(1)
                continue

            m = RE_SAMPLE_LINE.match(line)
            if m:
                current_sample = m.group(1).lower()
                continue

            m = RE_NJOBS_LINE.match(line)
            if m:
                current_njobs = int(m.group(1))
                continue

            m = RE_OUTTAG_LINE.match(line)
            if m:
                current_out_tag = m.group(1)
                continue

            if RE_RUNNING_COMMAND.match(line):
                parsed = parse_jobsub_command(line)
                config = parsed["config"]
                playlist = parsed["playlist"] or current_playlist
                sample = parsed["sample"] or current_sample
                count = parsed["count"]
                selection_tag = parsed["selection_tag"]
                out_tag = parsed["out_tag"] or current_out_tag

                if not all([config, playlist, sample, count, selection_tag, out_tag]):
                    msg = f"[WARN] Could not fully parse command line, skipping:\n{line.rstrip()}"
                    print(msg, file=sys.stderr)
                    log_lines.append(msg)
                    log_lines.append("")
                    global_warning = True
                    continue

                key = (config, playlist, selection_tag, out_tag)
                if key not in grouped:
                    grouped[key] = {
                        "config": config,
                        "playlist": playlist,
                        "selection_tag": selection_tag,
                        "out_tag": out_tag,
                        "count_per_job_mc": None,
                        "count_per_job_data": None,
                        "expected_mc_jobs": 0,
                        "expected_data_jobs": 0,
                    }

                if sample == "mc":
                    grouped[key]["count_per_job_mc"] = int(count)
                    grouped[key]["expected_mc_jobs"] += current_njobs or 0
                elif sample == "data":
                    grouped[key]["count_per_job_data"] = int(count)
                    grouped[key]["expected_data_jobs"] += current_njobs or 0

                tags_seen.add(selection_tag)

                current_playlist = None
                current_sample = None
                current_njobs = None
                current_out_tag = None

    ordered_blocks = list(grouped.values())
    if args.max_blocks is not None:
        ordered_blocks = ordered_blocks[: args.max_blocks]

    # pass 1: scan counts only
    block_warnings: List[bool] = []
    for block in ordered_blocks:
        warned = scan_block(block, log_lines)
        block_warnings.append(warned)
        global_warning = global_warning or warned

    # pass 2: combine only for blocks with no warning
    for block, warned in zip(ordered_blocks, block_warnings):
        if warned:
            msg = f"[SKIP] Not running combine_file_RCDS.py for playlist={block['playlist']} because counts did not match"
            print(msg)
            log_lines.append(msg)
            log_lines.append("")
            continue
        run_combine(block, args.dry_run, log_lines)

    # pass 3: final hadd only if no warnings anywhere
    if global_warning:
        msg = "[SKIP] Global warning detected, so no FHC hadd will be run"
        print(msg)
        log_lines.append(msg)
        log_lines.append("")
    else:
        for tag in sorted(tags_seen):
            run_hadd_fhc(tag, args.dry_run, log_lines)

    log_dir = "/exp/minerva/data/users/qvuong/runningNotes"
    os.makedirs(log_dir, exist_ok=True)

    log_path = os.path.join(log_dir, f"Log_{notes_stamp}.txt")
    header = [
        f"Diagnostic log generated from runningNotes stamp: {notes_stamp}",
        f"Mode: {'DRY-RUN' if args.dry_run else 'RUN'}",
        f"Input runningNotes: {os.path.abspath(args.runningNotes)}",
        f"Global warning seen: {global_warning}",
        "",
    ]
    try:
        with open(log_path, "w", encoding="utf-8") as lf:
            lf.write("\n".join(header + log_lines))
        print(f"[INFO] Wrote diagnostic log: {log_path}")
    except OSError as e:
        print(f"[ERROR] Failed to write log file {log_path}: {e}", file=sys.stderr)


if __name__ == "__main__":
    main()

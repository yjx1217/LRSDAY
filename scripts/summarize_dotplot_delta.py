#!/usr/bin/env python3
"""Export candidate calls from the filtered NUCMER delta used for a dotplot.

Coordinates are 1-based inclusive. Coverage is the union of alignment intervals
within each reference/assembly sequence pair and orientation; groups can overlap.
Calls use coarse alignment thresholds and require visual and read validation.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


CALL_COLUMNS = ("sample_id", "Y", "TRA", "INS", "DUP", "complex", "uncertain")
ROMAN = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI MT".split()
RANK = {"chr" + name: index for index, name in enumerate(ROMAN)}
MIN_BLOCK_BP = 10_000
MIN_ALIGNMENT_BP = 5_000
MIN_BAND_FRACTION = 0.12


def parse_delta(path, sample_id):
    alignments = []
    lengths = {}
    pair = None
    in_alignment = False
    with path.open(encoding="utf-8") as handle:
        next(handle, None)  # Reference and assembly FASTA paths.
        if next(handle, "").strip() != "NUCMER":
            raise ValueError(f"{path}: expected a NUCMER delta file")
        for line_number, raw in enumerate(handle, start=3):
            line = raw.strip()
            if line.startswith(">"):
                if in_alignment:
                    raise ValueError(f"{path}:{line_number}: unterminated alignment")
                fields = line[1:].split()
                if len(fields) != 4:
                    raise ValueError(f"{path}:{line_number}: invalid sequence header")
                ref_id, assembly_id = fields[:2]
                ref_length, assembly_length = map(int, fields[2:])
                if min(ref_length, assembly_length) < 1:
                    raise ValueError(f"{path}:{line_number}: invalid sequence length")
                for key, length in ((('ref', ref_id), ref_length),
                                    (('assembly', assembly_id), assembly_length)):
                    if key in lengths and lengths[key] != length:
                        raise ValueError(f"{path}:{line_number}: inconsistent length for {key[1]}")
                    lengths[key] = length
                pair = ref_id, assembly_id, ref_length, assembly_length
            elif line == "0":
                if not in_alignment:
                    raise ValueError(f"{path}:{line_number}: unexpected delta terminator")
                in_alignment = False
            elif len(line.split()) == 7:
                if pair is None or in_alignment:
                    raise ValueError(f"{path}:{line_number}: unexpected alignment")
                start_r, end_r, start_a, end_a, errors, similarity_errors, stops = map(int, line.split())
                ref_id, assembly_id, ref_length, assembly_length = pair
                if not (1 <= start_r <= ref_length and 1 <= end_r <= ref_length
                        and 1 <= start_a <= assembly_length and 1 <= end_a <= assembly_length):
                    raise ValueError(f"{path}:{line_number}: alignment outside sequence bounds")
                if min(errors, similarity_errors, stops) < 0:
                    raise ValueError(f"{path}:{line_number}: negative alignment count")
                direction = (end_r - start_r) * (end_a - start_a)
                orientation = "forward" if direction > 0 else "reverse" if direction < 0 else "ambiguous"
                alignments.append(dict(
                    sample_id=sample_id,
                    ref_seqid=ref_id, assembly_seqid=assembly_id,
                    orientation=orientation,
                    relationship="same_id" if ref_id == assembly_id else "different_id",
                    ref_start=start_r, ref_end=end_r,
                    assembly_start=start_a, assembly_end=end_a,
                    ref_length_bp=ref_length, assembly_length_bp=assembly_length,
                    aligned_ref_bp=abs(end_r - start_r) + 1,
                ))
                in_alignment = True
            elif not line or not (in_alignment and line.lstrip("-").isdigit()):
                raise ValueError(f"{path}:{line_number}: invalid delta line")
    if in_alignment:
        raise ValueError(f"{path}: unterminated final alignment")
    if not alignments:
        raise ValueError(f"{path}: no filtered alignments")
    return alignments


def covered_bases(intervals):
    return sum(end - start + 1 for start, end in merge_intervals(intervals))


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def overlap_bases(left, right):
    left = merge_intervals(left)
    right = merge_intervals(right)
    i = j = total = 0
    while i < len(left) and j < len(right):
        total += max(0, min(left[i][1], right[j][1]) - max(left[i][0], right[j][0]) + 1)
        if left[i][1] < right[j][1]:
            i += 1
        else:
            j += 1
    return total


def sequence_key(seqid):
    return RANK.get(seqid, len(RANK)), seqid


def display_name(seqid):
    return seqid[3:] if seqid.startswith("chr") else seqid


def summarize(alignments):
    groups = defaultdict(list)
    for alignment in alignments:
        key = (alignment["ref_seqid"], alignment["assembly_seqid"], alignment["orientation"])
        groups[key].append(alignment)
    rows = []
    for (ref_id, assembly_id, orientation), records in groups.items():
        first = records[0]
        ref_bp = covered_bases((min(r["ref_start"], r["ref_end"]),
                                max(r["ref_start"], r["ref_end"])) for r in records)
        assembly_bp = covered_bases((min(r["assembly_start"], r["assembly_end"]),
                                     max(r["assembly_start"], r["assembly_end"])) for r in records)
        rows.append(dict(
            ref_seqid=ref_id, assembly_seqid=assembly_id,
            orientation=orientation, relationship=first["relationship"],
            ref_length_bp=first["ref_length_bp"], assembly_length_bp=first["assembly_length_bp"],
            ref_covered_bp=ref_bp,
            assembly_covered_bp=assembly_bp,
            largest_ref_alignment_bp=max(r["aligned_ref_bp"] for r in records),
        ))
    rows.sort(key=lambda row: (sequence_key(row["assembly_seqid"]),
                               -row["assembly_covered_bp"],
                               sequence_key(row["ref_seqid"]), row["orientation"]))
    return rows


def call_row(alignments, coverage):
    """Screen large blocks; leave mechanism unresolved without junction evidence."""
    row = dict.fromkeys(CALL_COLUMNS, "")
    row["sample_id"] = alignments[0]["sample_id"]
    significant = [group for group in coverage
                   if min(group["ref_covered_bp"], group["assembly_covered_bp"]) >= MIN_BLOCK_BP
                   and group["largest_ref_alignment_bp"] >= MIN_ALIGNMENT_BP
                   and max(group["ref_covered_bp"] / group["ref_length_bp"],
                           group["assembly_covered_bp"] / group["assembly_length_bp"])
                   >= MIN_BAND_FRACTION]
    off_diagonal = [group for group in significant if group["relationship"] == "different_id"]
    reverse = [group for group in significant
               if group["relationship"] == "same_id" and group["orientation"] == "reverse"]
    pairs = {(group["ref_seqid"], group["assembly_seqid"]) for group in off_diagonal}
    names = sorted({name for pair in pairs for name in pair}, key=sequence_key)
    if len(pairs) >= 3 or (len(pairs) >= 2 and len(names) >= 3):
        row["complex"] = "yes (" + ",".join(display_name(name) for name in names) + ")"
        row["uncertain"] = "Multiple large off-diagonal alignment groups; event classes and junctions unresolved"
    elif pairs:
        source, target = sorted(pairs, key=lambda pair: (
            -sum(group["assembly_covered_bp"] for group in off_diagonal
                 if (group["ref_seqid"], group["assembly_seqid"]) == pair),
            sequence_key(pair[0]), sequence_key(pair[1])))[0]
        pair_label = "/".join(display_name(name) for name in sorted((source, target), key=sequence_key))
        source_intervals = [(min(a["ref_start"], a["ref_end"]), max(a["ref_start"], a["ref_end"]))
                            for a in alignments if a["ref_seqid"] == source
                            and a["assembly_seqid"] == target]
        retained_intervals = [(min(a["ref_start"], a["ref_end"]), max(a["ref_start"], a["ref_end"]))
                              for a in alignments if a["ref_seqid"] == source
                              and a["assembly_seqid"] == source]
        retention = overlap_bases(source_intervals, retained_intervals) / covered_bases(source_intervals)
        if retention < 0.20:
            row["TRA"] = pair_label
            row["uncertain"] = f"{pair_label}: large off-diagonal block; relocation versus repeat/assembly error unresolved"
        else:
            row["INS"] = f"{display_name(target)};{display_name(source)}"
            row["DUP"] = f"{display_name(source)} (partial)"
            row["uncertain"] = f"{pair_label}: source interval also aligns on its own chromosome; insertion/duplication unresolved"
    if reverse:
        label = ",".join(display_name(group["ref_seqid"]) for group in reverse)
        note = f"Large reverse same-chromosome block at {label}; inversion versus assembly join unresolved"
        row["uncertain"] = "; ".join(filter(None, (row["uncertain"], note)))
    if not off_diagonal and not reverse:
        missing = sorted({a["ref_seqid"] for a in alignments}
                         - {a["assembly_seqid"] for a in alignments}, key=sequence_key)
        if missing:
            row["uncertain"] = "No large off-diagonal block; assembly IDs absent from filtered alignments: " + ",".join(missing)
        else:
            row["Y"] = "Y"
    return row


def write_calls(path, row):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CALL_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta", required=True, type=Path, help="filtered NUCMER delta used by mummerplot")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--calls", required=True, type=Path,
                        help="one-row candidate table with Y/TRA/INS/DUP/complex/uncertain columns")
    args = parser.parse_args()
    if args.delta.resolve() == args.calls.resolve():
        parser.error("input and output paths must differ")
    alignments = parse_delta(args.delta, args.sample)
    coverage = summarize(alignments)
    write_calls(args.calls, call_row(alignments, coverage))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}") from error

#!/usr/bin/env python3
"""Undo only unambiguous two-component RagTag joins in budding yeast."""
import argparse
import csv
from collections import Counter, defaultdict, namedtuple

ROMAN = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()
CHROM = {"CEN" + str(i): "chr" + r for i, r in enumerate(ROMAN, 1)}
Part = namedtuple("Part", "name start end strand gap")
Hit = namedtuple("Hit", "cen identity coverage start end")


def fasta(path):
    records = {}
    with open(path) as stream:
        for line in stream:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in records:
                    raise ValueError("Duplicate FASTA ID: " + key)
                records[key] = []
            elif line.strip():
                records[key].append(line.strip())
    if not records or not all(records.values()):
        raise ValueError("Empty FASTA or record: " + str(path))
    return {key: "".join(lines) for key, lines in records.items()}


def read_agp(path, scaffolds, components):
    """Require complete, single-use components and check every gap against FASTA."""
    parts = defaultdict(list)
    used = set()
    ends = Counter()
    gap = Counter()
    translation = str.maketrans("ACGTRYMKSWBDHVN", "TGCAYRKMSWVHDBN")
    with open(path) as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            obj, left, right, number, kind, name, a, b, strand = line.split()
            start, end = int(left) - 1, int(right)
            seq = scaffolds[obj][start:end].upper()
            if start != ends[obj] or not seq or end > len(scaffolds[obj]):
                raise ValueError("Invalid AGP interval: " + line)
            ends[obj] = end
            if kind in ("N", "U"):
                if not parts[obj] or gap[obj] or seq != "N" * int(name):
                    raise ValueError("Invalid AGP gap: " + line)
                gap[obj] = len(seq)
                continue
            raw = components[name].upper()
            if (kind != "W" or name in used or int(a) != 1 or int(b) != len(raw)
                    or strand not in ("+", "-") or (parts[obj] and not gap[obj])):
                raise ValueError("Unsupported RagTag component: " + line)
            expected = raw if strand == "+" else raw.translate(translation)[::-1]
            if seq != expected:
                raise ValueError("AGP/FASTA component mismatch: " + name)
            used.add(name)
            parts[obj].append(Part(name, start, end, strand, gap.pop(obj, 0)))
    if (used != set(components) or set(parts) != set(scaffolds) or gap
            or any(ends[k] != len(v) for k, v in scaffolds.items())):
        raise ValueError("Incomplete AGP coverage")
    return parts


def read_hits(path, components):
    hits = defaultdict(list)
    with open(path) as stream:
        for line in stream:
            cen, name, length, first, last, identity, start, end = line.split()
            coverage = 100 * (abs(int(last) - int(first)) + 1) / int(length)
            if cen not in CHROM or name not in components:
                raise ValueError("Unknown centromere or component: " + line)
            if coverage >= 90 and float(identity) >= 85:
                hits[name].append(Hit(cen, identity, round(coverage, 2), start, end))
    return hits


def correct(scaffolds, parts, hits, audit):
    counts = Counter(h.cen for group in hits.values() for h in group)
    labels = {k: k[:-7] if k.endswith("_RagTag") else k for k in scaffolds}
    occupied = set(labels.values())
    if len(occupied) != len(labels):
        raise ValueError("Conflicting scaffold names after removing RagTag suffix")
    output = {}
    audit.writerow("scaffold component start end strand gap_before cen identity_pct "
                   "coverage_pct component_hit_start component_hit_end action output_id".split())
    for obj, seq in scaffolds.items():
        group = parts[obj]
        label = labels[obj]
        evidence = [h for p in group for h in hits[p.name]]
        targets = [CHROM[h.cen] for h in evidence]
        unique = all(counts[h.cen] == 1 for h in evidence)
        split = (len(group) == 2 and all(len(hits[p.name]) == 1 for p in group)
                 and unique and label in targets and set(targets) & occupied == {label})
        if split:
            action = "split"
            occupied.update(targets)
        else:
            output[label] = seq
            if not evidence:
                action = "review_no_hit"
            elif not unique:
                action = "review_duplicate"
            elif len(evidence) > 1:
                action = "review_multiple"
            elif targets != [label]:
                action = "review_assignment"
            else:
                action = "retain"
        for i, part in enumerate(group):
            dest = targets[i] if split else label
            if split:
                output[dest] = seq[part.start:part.end]
            for hit in hits[part.name] or [("-",) * 5]:
                audit.writerow([label, part.name, part.start + 1, part.end, part.strand,
                                part.gap, *hit, action, dest])
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("components", "scaffolds", "agp", "hits", "audit", "output"):
        parser.add_argument("--" + arg, required=True)
    args = parser.parse_args()
    components = fasta(args.components)
    scaffolds = fasta(args.scaffolds)
    parts = read_agp(args.agp, scaffolds, components)
    hits = read_hits(args.hits, components)
    with open(args.audit, "x") as stream:
        output = correct(scaffolds, parts, hits, csv.writer(stream, delimiter="\t", lineterminator="\n"))
    with open(args.output, "x") as stream:
        for name, seq in output.items():
            print(">" + name, file=stream)
            for i in range(0, len(seq), 60):
                print(seq[i:i + 60], file=stream)


if __name__ == "__main__":
    main()

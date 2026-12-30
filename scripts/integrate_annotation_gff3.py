#!/usr/bin/env python3
"""Integrate LRSDAY GFF3 components without rewriting feature hierarchies.

Unlike the legacy gene-oriented sorter, retain all feature types, IDs, and
attributes, including EviAnn pseudogenes and pseudogenic transcripts. Y-prime
Parent values in this LRSDAY branch identify reference queries, not feature
parents; preserve that existing convention and exempt it from hierarchy checks.
"""

import argparse
import heapq
from pathlib import Path


def genome_lengths(path):
    lengths = {}
    current = None
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in lengths:
                    raise ValueError("empty or duplicate assembly FASTA ID")
                current = fields[0]
                lengths[current] = 0
            else:
                if current is None:
                    raise ValueError("assembly sequence precedes its FASTA header")
                lengths[current] += len("".join(line.split()))
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError("assembly FASTA has no sequences or contains empty sequences")
    return lengths


def parse_attributes(text):
    attributes = {}
    if text == ".":
        return attributes
    for field in text.split(";"):
        if not field:
            continue
        key, separator, value = field.partition("=")
        if not separator or not key or key in attributes:
            raise ValueError("malformed or duplicate GFF3 attribute: " + field)
        attributes[key] = value
    return attributes


def extract_cds(genome, records):
    """Extract coding mRNAs using Parent maps, not record/attribute order.

    Match module 15's genomic CDS concatenation and gene|mRNA|Name headers.
    Pseudogenic transcripts and noncoding models remain in GFF3 only.
    """
    sequences = {}
    with Path(genome).open() as handle:
        for line in handle:
            if line.startswith(">"):
                seqid = line[1:].split()[0]
                sequences[seqid] = []
            elif line.strip() and not line.startswith("#"):
                sequences[seqid].append("".join(line.split()).upper())
    sequences = {seqid: "".join(parts) for seqid, parts in sequences.items()}
    genes, transcripts, segments = {}, {}, {}
    for _, fields, parents, _ in records:
        attrs = parse_attributes(fields[8])
        identifier = attrs.get("ID")
        if fields[2] == "gene" and identifier:
            genes[identifier] = (fields, attrs.get("Name", identifier))
        elif fields[2] == "mRNA" and identifier:
            transcripts[identifier] = (fields, parents)
        elif fields[2] == "CDS":
            for parent in parents:
                segments.setdefault(parent, []).append(fields)
    ranks = {name: rank for rank, name in enumerate(sequences)}
    transcripts_by_gene = {}
    for transcript_id, (transcript, parents) in transcripts.items():
        for parent in parents:
            transcripts_by_gene.setdefault(parent, []).append((transcript_id, transcript))
    output = []
    for gene_id, (gene, name) in sorted(genes.items(), key=lambda item: (
            ranks[item[1][0][0]], int(item[1][0][3]), int(item[1][0][4]), item[0])):
        for transcript_id, transcript in transcripts_by_gene.get(gene_id, []):
            if transcript_id not in segments:
                continue
            cds = sorted(segments[transcript_id], key=lambda fields: (int(fields[3]), int(fields[4])))
            if transcript[6] not in ("+", "-"):
                raise ValueError("coding mRNA has no oriented strand: " + transcript_id)
            if any(fields[0] != transcript[0] or fields[6] != transcript[6] for fields in cds):
                raise ValueError("CDS sequence/strand disagrees with mRNA: " + transcript_id)
            sequence = "".join(sequences[fields[0]][int(fields[3]) - 1:int(fields[4])] for fields in cds)
            if transcript[6] == "-":
                sequence = sequence.translate(str.maketrans("ACGTRYMKBDHVN", "TGCAYRKMVHDBN"))[::-1]
            output.append(f">{gene_id}|{transcript_id}|{name}\n{sequence}\n")
    return "".join(output)


def integrate(genome, inputs, output, cds_output=None):
    lengths = genome_lengths(genome)
    ranks = {name: rank for rank, name in enumerate(lengths)}
    records = []
    ids = {}
    for source_index, path in enumerate(inputs):
        if not Path(path).is_file():
            raise ValueError("component GFF3 is missing: " + str(path))
        with Path(path).open() as handle:
            for line_number, line in enumerate(handle, 1):
                line = line.rstrip("\r\n")
                if line.startswith("##FASTA"):
                    break
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split("\t")
                location = f"{path}:{line_number}"
                if len(fields) != 9:
                    raise ValueError("GFF3 requires nine columns: " + location)
                seqid = fields[0]
                if seqid not in lengths:
                    raise ValueError("unknown assembly sequence at " + location)
                start, end = int(fields[3]), int(fields[4])
                if not 1 <= start <= end <= lengths[seqid]:
                    raise ValueError("GFF3 coordinates outside assembly bounds at " + location)
                if fields[6] not in ("+", "-", ".", "?") or fields[7] not in ("0", "1", "2", "."):
                    raise ValueError("invalid GFF3 strand or phase at " + location)
                attributes = parse_attributes(fields[8])
                identifier = attributes.get("ID")
                if identifier == "":
                    raise ValueError("empty GFF3 ID at " + location)
                parents = attributes.get("Parent", "").split(",") if attributes.get("Parent") else []
                # The existing Y-prime parser uses Parent for the query cluster.
                hierarchy_parents = [] if fields[2].startswith("Y_prime_element") else parents
                record = (line, fields, hierarchy_parents, source_index)
                index = len(records)
                records.append(record)
                if identifier:
                    for previous in ids.get(identifier, []):
                        prior = records[previous]
                        # GFF3 permits discontinuous features with repeated IDs
                        # within one component, with matching type and parents.
                        if (prior[3] != source_index or prior[1][0:3] != fields[0:3]
                                or prior[2] != hierarchy_parents or prior[1][6] != fields[6]):
                            raise ValueError("conflicting or cross-component GFF3 ID: " + identifier)
                    ids.setdefault(identifier, []).append(index)
    if not records:
        raise ValueError("annotation contains no feature records")

    children = [set() for _ in records]
    dependencies = [set() for _ in records]
    for index, (_, fields, parents, _) in enumerate(records):
        for parent in parents:
            if parent not in ids:
                raise ValueError("missing GFF3 Parent: " + parent)
            for parent_index in ids[parent]:
                parent_fields = records[parent_index][1]
                if parent_fields[0] != fields[0]:
                    raise ValueError("GFF3 parent and child belong to different sequences")
                dependencies[index].add(parent_index)
                children[parent_index].add(index)

    def sort_key(index):
        fields = records[index][1]
        return ranks[fields[0]], int(fields[3]), -int(fields[4]), index

    queue = [sort_key(index) for index, parents in enumerate(dependencies) if not parents]
    heapq.heapify(queue)
    ordered = []
    while queue:
        index = heapq.heappop(queue)[-1]
        ordered.append(index)
        for child in children[index]:
            dependencies[child].remove(index)
            if not dependencies[child]:
                heapq.heappush(queue, sort_key(child))
    if len(ordered) != len(records):
        raise ValueError("cycle in GFF3 Parent hierarchy")
    cds_text = extract_cds(genome, records) if cds_output is not None else None
    # Validate everything before opening the destination. The module calls this
    # on a private staging path and atomically publishes it after success.
    with Path(output).open("w") as handle:
        handle.write("##gff-version 3\n")
        for seqid, length in lengths.items():
            handle.write(f"##sequence-region {seqid} 1 {length}\n")
        for index in ordered:
            handle.write(records[index][0] + "\n")
    if cds_output is not None:
        Path(cds_output).write_text(cds_text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cds-output", help="optional coding-mRNA FASTA for module-15 exports")
    parser.add_argument("gff3", nargs="+")
    args = parser.parse_args()
    try:
        integrate(args.genome, args.gff3, args.output, args.cds_output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Annotation integration error: {error}\n")


if __name__ == "__main__":
    main()

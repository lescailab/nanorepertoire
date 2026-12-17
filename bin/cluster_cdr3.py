#!/usr/bin/env python3
"""The CDR3 of every sequence, and the sequence and CDR3 of every CD-HIT cluster.

nanoCDR-X annotates each distinct translated sequence once; every sequence then has its
own CDR3. Each cluster is reported with its most abundant sequence, the amino-acid
sequence that occurs most often among its members, and with the CDR3 of that sequence,
not with the representative chosen by CD-HIT (CD-HIT chooses the longest sequence, which
is often present once).

Subcommands

  distinct <translated.fasta> <output.fasta>
      Writes each distinct sequence of the translated FASTA once, under the name of the
      first sequence that carries it. These are the sequences given to nanoCDR-X.

  assign <clusters.clstr> <translated.fasta> <prefix> <cdr3.tsv> [<cdr3.tsv> ...]
      Reads the nanoCDR-X tables of the distinct sequences (bin/run_nanocdrx.py, one per
      chunk), gives each sequence of the translated FASTA the CDR3 of its amino-acid
      sequence and counts, in each cluster, the members carrying each amino-acid
      sequence. The sequence of a cluster is the most abundant one; on a tie, the
      sequence of the CD-HIT representative if it is among the tied ones, otherwise the
      one that comes first in the CD-HIT cluster. If nanoCDR-X found no CDR3 on that
      sequence, the most abundant sequence with a CDR3 is taken instead, with the same
      tie rules (`sequence_rule` says which). The CDR3 of the cluster is the CDR3 of its
      sequence. Writes, with the formats of bin/run_nanocdrx.py, so that the later steps
      read them unchanged:

        <prefix>_cdr3.tsv          one row per cluster, named after the CD-HIT
                                   representative: ID, CDR3, sequence, unique (the
                                   status, as in bin/run_nanocdrx.py), then
                                   cdr3_sequences (members carrying that CDR3, with any
                                   sequence), cluster_sequences, cluster_cdr3s (distinct
                                   CDR3s among the members), sequence_count (members
                                   identical to `sequence`) and sequence_rule
                                   (most_abundant or most_abundant_with_cdr3)
        <prefix>_cdr3.fasta        the distinct CDR3s of the clusters
        <prefix>_cdr3.hist         their length distribution
        <prefix>_cdr3_summary.tsv  the clusters by outcome, as bin/run_nanocdrx.py counts
                                   the sequences it annotates, plus the sequences of the
                                   sample, those with a CDR3 of their own and those whose
                                   own CDR3 is the one reported for their cluster
        <prefix>_cdr3_sequences.tsv
                                   one row per distinct CDR3 of the sample, from the CDR3
                                   of each sequence (not of its cluster): CDR3, sequences,
                                   clusters (number of clusters with a sequence carrying
                                   it). Input of the CDR3 families (bin/cdr3_families.py)
                                   and of the rarefaction of the report.
"""

import csv
import sys
from collections import Counter

from run_nanocdrx import MAX_CDR3, read_sequences

CALLED = {"unique", "non-unique", "cdr3-too-long"}
EXCLUDED = ("excluded-length", "excluded-nonstandard")


def distinct(translated, output):
    seen = set()
    with open(output, "w") as handle:
        for identifier, sequence in read_sequences(translated):
            if sequence not in seen:
                seen.add(sequence)
                handle.write(f">{identifier}\n{sequence}\n")
    print(f"cluster_cdr3.py distinct: {len(seen)} distinct sequences")


def read_calls(tables):
    """{amino-acid sequence: (CDR3 or None, status)} from the nanoCDR-X tables of the distinct sequences."""
    calls = {}
    for table in tables:
        with open(table, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                cdr3 = row["CDR3"] if row["unique"] in CALLED else None
                calls[row["sequence"]] = (cdr3, row["unique"])
    return calls


def read_clusters(path):
    """({sequence name: (cluster index, position in the cluster)}, [representative name of each cluster])."""
    cluster_of, representatives, position = {}, [], 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">Cluster"):
                representatives.append(None)
                position = 0
            elif ">" in line:
                name = line.split(">", 1)[1].split("...")[0]
                cluster_of[name] = (len(representatives) - 1, position)
                position += 1
                if line.rstrip().endswith("*"):
                    representatives[-1] = name
    return cluster_of, representatives


def pick(counts, first, preferred):
    """Most abundant key of counts; ties go to preferred, then to the key with the smallest first[key]."""
    best = max(counts.values())
    tied = [key for key, count in counts.items() if count == best]
    return preferred if preferred in tied else min(tied, key=lambda key: first[key])


def assign(clstr, translated, prefix, tables):
    calls = read_calls(tables)
    cluster_of, representatives = read_clusters(clstr)
    n = len(representatives)
    seq_counts = [Counter() for _ in range(n)]        # amino-acid sequence -> members, per cluster
    first = [{} for _ in range(n)]                     # amino-acid sequence -> first position in the cluster
    cdr3_counts = [Counter() for _ in range(n)]       # CDR3 -> members, per cluster
    sizes = [0] * n
    representative_sequence = [None] * n
    per_sample = Counter()                            # CDR3 -> sequences, whole sample
    clusters_of_cdr3 = {}
    sequences = with_own_cdr3 = 0
    for name, sequence in read_sequences(translated):
        if name not in cluster_of:
            sys.exit(f"cluster_cdr3.py: sequence {name!r} is not in {clstr}")
        if sequence not in calls:
            sys.exit(f"cluster_cdr3.py: no nanoCDR-X row for the sequence of {name!r}")
        k, position = cluster_of[name]
        sequences += 1
        sizes[k] += 1
        seq_counts[k][sequence] += 1
        first[k][sequence] = min(position, first[k].get(sequence, position))
        if name == representatives[k]:
            representative_sequence[k] = sequence
        cdr3 = calls[sequence][0]
        if cdr3 is not None:
            with_own_cdr3 += 1
            cdr3_counts[k][cdr3] += 1
            per_sample[cdr3] += 1
            clusters_of_cdr3.setdefault(cdr3, set()).add(k)
    if sequences != len(cluster_of):
        sys.exit(f"cluster_cdr3.py: {len(cluster_of)} sequences in {clstr}, {sequences} in {translated}")

    rows, seen, lengths, with_cluster_cdr3 = [], set(), Counter(), 0
    for k in range(n):
        sequence = pick(seq_counts[k], first[k], representative_sequence[k])
        rule = "most_abundant"
        if calls[sequence][0] is None and cdr3_counts[k]:
            with_cdr3 = Counter({seq: c for seq, c in seq_counts[k].items() if calls[seq][0] is not None})
            sequence = pick(with_cdr3, first[k], representative_sequence[k])
            rule = "most_abundant_with_cdr3"
        cdr3, status = calls[sequence]
        if cdr3 is not None:
            with_cluster_cdr3 += cdr3_counts[k][cdr3]
            if len(cdr3) > MAX_CDR3:
                status = "cdr3-too-long"
            elif cdr3 in seen:
                status = "non-unique"
            else:
                status = "unique"
                seen.add(cdr3)
                lengths[len(cdr3)] += 1
        # no member has a CDR3: the outcome of the most abundant sequence, as nanoCDR-X gave it
        rows.append([representatives[k], cdr3 or "NA", sequence, status,
                     cdr3_counts[k][cdr3] if cdr3 else 0, seq_counts[k][sequence], rule])

    with open(f"{prefix}_cdr3.tsv", "w") as tsv, open(f"{prefix}_cdr3.fasta", "w") as fasta:
        tsv.write("ID\tCDR3\tsequence\tunique\tcdr3_sequences\tcluster_sequences\tcluster_cdr3s\t"
                  "sequence_count\tsequence_rule\n")
        for k, (identifier, cdr3, sequence, status, carriers, copies, rule) in enumerate(rows):
            tsv.write(f"{identifier}\t{cdr3}\t{sequence}\t{status}\t{carriers}\t{sizes[k]}\t"
                      f"{len(cdr3_counts[k])}\t{copies}\t{rule}\n")
            if status == "unique":
                fasta.write(f">{identifier}\n{cdr3}\n")

    with open(f"{prefix}_cdr3.hist", "w") as hist:
        hist.write("Size,Count\n")
        for size in range(MAX_CDR3 + 1):
            hist.write(f"{size},{lengths[size]}\n")

    with open(f"{prefix}_cdr3_sequences.tsv", "w") as handle:
        handle.write("CDR3\tsequences\tclusters\n")
        for cdr3, count in sorted(per_sample.items(), key=lambda item: (-item[1], item[0])):
            handle.write(f"{cdr3}\t{count}\t{len(clusters_of_cdr3[cdr3])}\n")

    status = Counter(row[3] for row in rows)
    summary = {
        "sample": prefix,
        "input_sequences": n,
        "excluded_length": status["excluded-length"],
        "excluded_nonstandard": status["excluded-nonstandard"],
        "sent_to_model": n - status["excluded-length"] - status["excluded-nonstandard"],
        "with_cdr3": status["unique"] + status["non-unique"] + status["cdr3-too-long"],
        "no_cdr3": status["no-cdr3"],
        "unique": status["unique"],
        "non_unique": status["non-unique"],
        "cdr3_too_long": status["cdr3-too-long"],
        "sequences": sequences,
        "sequences_with_cdr3": with_own_cdr3,
        "sequences_with_cluster_cdr3": with_cluster_cdr3,
    }
    with open(f"{prefix}_cdr3_summary.tsv", "w") as handle:
        handle.write("\t".join(summary) + "\n")
        handle.write("\t".join(str(value) for value in summary.values()) + "\n")
    print(f"cluster_cdr3.py assign: {n} clusters, {sequences} sequences, {with_own_cdr3} with a CDR3, "
          f"{with_cluster_cdr3} with the CDR3 of their cluster")


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "distinct" and len(sys.argv) == 4:
        distinct(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 6 and sys.argv[1] == "assign":
        assign(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
    else:
        sys.exit(__doc__)

#!/usr/bin/env python3
"""Translate merged reads with IgBLAST: the protein of each read is the translation of the V(D)J
region that IgBLAST aligned to the germline genes.

Input: the merged reads (FASTQ, optionally gzipped) and the AIRR tables written by igblastn
(-outfmt 19) for them, one table per chunk of reads, given in the order of the chunks. IgBLAST writes
one row per read, in input order, so reads and rows are read side by side.

A read is kept when IgBLAST calls it productive (V and J genes found, in frame, no stop codon). Its
protein is sequence_alignment_aa without the gap characters of the alignment, cut at the first
framework 4 when that is followed by a TVSS with at most one substitution (as bin/translate.py does,
rule H3). It is then filtered as bin/translate.py filters its translations: no undetermined residue,
70 to 150 residues, no tail of more than two residues after a complete framework 4.

Output: <output.fasta>, the proteins with the header line of the read (bin/translate.py writes the
same headers, so CD-HIT and the later steps see the same names), and <output.fasta>.log, the counts
of every case, in the format of the bin/translate.py log (a label line followed by the count), read
by bin/sequence_accounting.py.

Usage: igblast_translate.py <reads.fastq[.gz]> <output.fasta> <airr.tsv> [<airr.tsv> ...]
"""

import csv
import gzip
import re
import sys

csv.field_size_limit(sys.maxsize)

# Same limits as bin/translate.py (MIN_VHH_LENGTH, MAX_VHH_LENGTH) and bin/run_nanocdrx.py
MIN_VHH_LENGTH = 70
MAX_VHH_LENGTH = 150
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
# The IgBLAST protein starts at the Q of QVQ, two residues after the M of MAQ where bin/translate.py
# starts, so framework 4 is searched from residue 78 instead of 80.
FR4_SEARCH_START = 78

# FR4_CORE, near() and first_fr4() are copied from bin/translate.py, which imports Biopython and
# cannot be imported here; tests/test_igblast_translate.py checks that the copies give the same
# results.
FR4_CORE = re.compile(r'[WR]G.GTQV|WGQ.TQV')


def near(peptide, targets):
    """True when peptide differs in at most one residue from one of targets of the same length."""
    return any(len(peptide) == len(target) and sum(a != b for a, b in zip(peptide, target)) <= 1
               for target in targets)


def first_fr4(protein, start=80):
    """Position of the first framework 4 of protein at or after start, -1 when absent."""
    for pos in range(start, len(protein) - 6):
        if FR4_CORE.match(protein, pos):
            return pos
        if sum(a != b for a, b in zip(protein[pos:pos + 7], 'WGQGTQV')) <= 2 \
                and near(protein[pos + 7:pos + 11], ('TVSS',)):
            return pos
    return -1


# Log labels, in the order they are written. bin/sequence_accounting.py reads the counts by the
# beginning of the label; the labels shared with bin/translate.py have the same wording.
LABELS = [
    ("reads", "Completed reading reads:"),
    ("passed", "Of which passing and written into FASTA:"),
    ("cut", "of which cut after the first framework 4"),
    ("no_v", "failed because IgBLAST found no V gene"),
    ("no_j", "failed because IgBLAST found no J gene"),
    ("frameshift", "failed because the V and J genes are not in the same frame (frameshift)"),
    ("stop", "failed because there is a stop codon in the sequence"),
    ("not_productive", "failed because IgBLAST did not call the rearrangement productive for another reason"),
    ("undetermined", "failed because the translation contains an undetermined residue (X)"),
    ("too_short", f"failed because the translation is shorter than {MIN_VHH_LENGTH} residues"),
    ("too_long", f"failed because the translation is longer than {MAX_VHH_LENGTH} residues"),
    ("fr4_tail", "failed because the translation runs on after a complete framework 4"),
    ("reversed", "located on the reverse strand (reverse-complemented by IgBLAST)"),
]


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fastq(path):
    """Yield (header line, read name) of every read; the name is the first word without '@'."""
    with open_text(path) as handle:
        for i, line in enumerate(handle):
            if i % 4 == 0:
                header = line.rstrip("\n")
                yield header, header[1:].split()[0]


def airr_rows(paths):
    """Yield the rows of the AIRR tables, one table after the other."""
    for path in paths:
        with open_text(path) as handle:
            yield from csv.DictReader(handle, delimiter="\t")


def translate(row):
    """Return (status, protein, cut) for one AIRR row; protein is None unless status is 'passed'."""
    if not row["v_call"]:
        return "no_v", None, False
    if not row["j_call"]:
        return "no_j", None, False
    if row["vj_in_frame"] == "F":
        return "frameshift", None, False
    if row["stop_codon"] == "T":
        return "stop", None, False
    if row["productive"] != "T":
        return "not_productive", None, False
    protein = row["sequence_alignment_aa"].replace("-", "")
    core = first_fr4(protein, FR4_SEARCH_START)
    cut = core != -1 and near(protein[core + 7:core + 11], ("TVSS",)) and len(protein) > core + 11
    if cut:
        protein = protein[:core + 11]
    if not set(protein) <= STANDARD_AA:
        return "undetermined", None, cut
    if len(protein) < MIN_VHH_LENGTH:
        return "too_short", None, cut
    if len(protein) > MAX_VHH_LENGTH:
        return "too_long", None, cut
    # More than 13 residues from the first framework 4 to the end: the translation runs on after a
    # complete framework 4 whose TVSS differs in two or more residues (bin/translate.py, fr4tail)
    core = first_fr4(protein, FR4_SEARCH_START)
    if core != -1 and len(protein) - core > 13:
        return "fr4_tail", None, cut
    return "passed", protein, cut


def main(reads_path, output_path, airr_paths):
    counts = {key: 0 for key, _ in LABELS}
    rows = airr_rows(airr_paths)
    with open(output_path, "w") as output:
        for header, name in read_fastq(reads_path):
            row = next(rows, None)
            if row is None or row["sequence_id"].split()[0] != name:
                found = "no more rows" if row is None else f"row {row['sequence_id']!r}"
                sys.exit(f"igblast_translate.py: read {name!r} has {found} in the IgBLAST tables; "
                         "the tables must hold one row per read, in the order of the reads")
            counts["reads"] += 1
            counts["reversed"] += row.get("rev_comp") == "T"
            status, protein, cut = translate(row)
            counts[status] += 1
            if status == "passed":
                counts["cut"] += cut
                output.write(f"{header}\n{protein}\n")
    extra = next(rows, None)
    if extra is not None:
        sys.exit(f"igblast_translate.py: the IgBLAST tables hold more rows than reads, "
                 f"starting with {extra['sequence_id']!r}")
    with open(output_path + ".log", "w") as log:
        for key, label in LABELS:
            log.write(f"{label}\n{counts[key]}\n")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__.rsplit("Usage: ", 1)[1])
    main(sys.argv[1], sys.argv[2], sys.argv[3:])

"""Checks of the IgBLAST references in assets/igblast/alpaca against the IMGT files they were built from.

Run with ``pytest tests/test_igblast_references.py`` from the repository root. No network access:
the IMGT downloads are in assets/igblast/alpaca/imgt/.
"""

import importlib.util
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
REFS = REPO_ROOT / "assets" / "igblast" / "alpaca"

spec = importlib.util.spec_from_file_location("build_references",
                                              REPO_ROOT / "assets" / "igblast" / "build_references.py")
build_references = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build_references)


def imgt_records(gene):
    text = (REFS / "imgt" / f"imgt_alpaca_{gene}_gapped.fasta").read_text()
    return build_references.parse_genedb(text)


def fasta(path):
    records, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            records[name] = ""
        else:
            records[name] += line
    return records


def test_germline_fasta_files_are_the_imgt_sequences_without_gaps():
    for gene in ("ighv", "ighd", "ighj"):
        expected = {fields[1]: seq.replace(".", "") for fields, seq in imgt_records(gene)}
        assert fasta(REFS / "databases" / f"imgt_alpaca_{gene}") == expected


def test_v_region_boundaries():
    rows = [line.split("\t") for line in
            (REFS / "igdata" / "internal_data" / "alpaca" / "alpaca.ndm.imgt").read_text().splitlines()]
    records = imgt_records("ighv")
    assert len(rows) == len(records) == 84
    for row, (fields, seq) in zip(rows, records):
        assert row[0] == fields[1]
        assert [int(x) for x in row[1:11]] == [x for region in build_references.v_regions(seq) for x in region]
        # FR3 ends with the codon of the second cysteine (IMGT position 104)
        ungapped = seq.replace(".", "")
        end = int(row[10])
        if len(seq) >= 312:
            assert ungapped[end - 3:end] in ("tgt", "tgc")


def test_j_frames_and_cdr3_ends():
    lines = (REFS / "igdata" / "optional_file" / "alpaca_gl.aux").read_text().splitlines()
    rows = [line.split("\t") for line in lines if line and not line.startswith("#")]
    expected = build_references.j_cdr3_ends(imgt_records("ighj"))
    assert {r[0]: (int(r[1]), int(r[3])) for r in rows} == expected
    j = fasta(REFS / "databases" / "imgt_alpaca_ighj")
    for allele, (frame, cdr3_end) in expected.items():
        assert (cdr3_end + 1 - frame) % 3 == 0          # the J-TRP codon is in the coding frame
        if allele != "IGHJ1*01":                        # the ORF without WGxG
            assert j[allele][cdr3_end + 1:cdr3_end + 4] == "tgg"

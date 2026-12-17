"""Unit tests for ``bin/igblast_translate.py``.

Run with ``pytest tests/test_igblast_translate.py`` from the repository root.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "bin"))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


igblast_translate = _load("igblast_translate")
sequence_accounting = _load("sequence_accounting")

# A VHH from the framework-1 start (QVQ) to the end of framework 4 (TVSS)
FR1_TO_CDR3 = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQ"
               "MNSLKPEDTAVYYCAA")
CDR3 = "DRGYSSSWYDY"
FR4 = "WGQGTQVTVSS"
VHH = FR1_TO_CDR3 + CDR3 + FR4

COLUMNS = ["sequence_id", "sequence", "rev_comp", "productive", "v_call", "d_call", "j_call",
           "sequence_alignment_aa", "stop_codon", "vj_in_frame", "cdr3_aa"]


def row(name="1", aa=VHH, **fields):
    values = {"sequence_id": name, "sequence": "ACGT", "rev_comp": "F", "productive": "T",
              "v_call": "IGHV3S53*01", "d_call": "", "j_call": "IGHJ4*01", "sequence_alignment_aa": aa,
              "stop_codon": "F", "vj_in_frame": "T", "cdr3_aa": CDR3}
    values.update(fields)
    return values


def write_airr(path, rows):
    with open(path, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            handle.write("\t".join(r[c] for c in COLUMNS) + "\n")


def write_fastq(path, names):
    with open(path, "w") as handle:
        for name in names:
            handle.write(f"@{name}\nACGT\n+\nIIII\n")


def test_fr4_functions_match_translate_py():
    pytest.importorskip("Bio")
    translate_py = _load("translate")
    proteins = [VHH, VHH + "GSRTIRWYDY", VHH[:-4] + "TGSRTIRWYDYAAAA", FR1_TO_CDR3 + "RGQGIQVTVSP",
                FR1_TO_CDR3 + "WCQGTQVTVAS" + "GG", VHH.replace("WGQGTQV", "WSQGTQV"), FR1_TO_CDR3]
    for protein in proteins:
        for start in (0, 78, 80):
            assert igblast_translate.first_fr4(protein, start) == translate_py.first_fr4(protein, start)
    for peptide in ("TVSS", "TVSP", "TGSR", "AVSS", "TV"):
        assert igblast_translate.near(peptide, ("TVSS",)) == translate_py.near(peptide, ("TVSS",))
    assert igblast_translate.FR4_CORE.pattern == translate_py.FR4_CORE.pattern
    assert igblast_translate.MIN_VHH_LENGTH == translate_py.MIN_VHH_LENGTH
    assert igblast_translate.MAX_VHH_LENGTH == translate_py.MAX_VHH_LENGTH


@pytest.mark.parametrize("fields, status", [
    ({"v_call": "", "j_call": "", "productive": ""}, "no_v"),
    ({"j_call": "", "productive": "F"}, "no_j"),
    ({"vj_in_frame": "F", "productive": "F"}, "frameshift"),
    ({"stop_codon": "T", "productive": "F"}, "stop"),
    ({"productive": "F"}, "not_productive"),
])
def test_not_productive(fields, status):
    assert igblast_translate.translate(row(**fields)) == (status, None, False)


def test_passed_without_gaps():
    gapped = VHH[:30] + "--" + VHH[30:]
    assert igblast_translate.translate(row(aa=gapped)) == ("passed", VHH, False)


def test_cut_at_first_framework4():
    # IgBLAST runs on into a second framework-4-like stretch: the protein ends at the first TVSS
    assert igblast_translate.translate(row(aa=VHH + "GFGF")) == ("passed", VHH, True)


def test_tail_after_framework4_with_wrong_tvss():
    # Complete framework 4, then TGSR (two substitutions from TVSS) and more than 13 residues
    protein = FR1_TO_CDR3 + CDR3 + "WGQGTQVTGSRTIRWYDY"
    assert igblast_translate.translate(row(aa=protein)) == ("fr4_tail", None, False)


@pytest.mark.parametrize("protein, status", [
    (VHH.replace("SYAM", "SXAM"), "undetermined"),
    (VHH[:40] + VHH[-29:], "too_short"),
    (FR1_TO_CDR3 + "G" * 50 + CDR3 + FR4, "too_long"),
])
def test_filters(protein, status):
    assert igblast_translate.translate(row(aa=protein))[0] == status


def test_main_writes_fasta_and_log(tmp_path):
    names = [str(n) for n in range(1, 7)]
    write_fastq(tmp_path / "reads.fastq", names)
    # Two chunks, as the pipeline gives them
    write_airr(tmp_path / "c1.tsv", [row("1"), row("2", v_call="", j_call="", productive=""),
                                     row("3", aa=VHH + "GFGF", rev_comp="T")])
    write_airr(tmp_path / "c2.tsv", [row("4", stop_codon="T", productive="F"),
                                     row("5", aa=VHH[:40] + VHH[-29:]), row("6", rev_comp="T")])
    out = tmp_path / "s_AA_translated.fasta"
    igblast_translate.main(str(tmp_path / "reads.fastq"), str(out),
                           [str(tmp_path / "c1.tsv"), str(tmp_path / "c2.tsv")])
    assert out.read_text() == f"@1\n{VHH}\n@3\n{VHH}\n@6\n{VHH}\n"
    counts = sequence_accounting.parse_translation_log(str(out) + ".log")
    assert counts["merged"] == 6
    assert counts["translated"] == 3
    assert counts["fr4_cut"] == 1
    assert counts["no_v_gene"] == 1
    assert counts["stop_codon"] == 1
    assert counts["too_short"] == 1
    assert counts["no_motif"] is None  # a bin/translate.py count, absent from this log
    table, warnings = sequence_accounting.account(translation=counts)
    assert warnings == []


def test_main_stops_when_rows_and_reads_differ(tmp_path):
    write_fastq(tmp_path / "reads.fastq", ["1", "2"])
    write_airr(tmp_path / "c1.tsv", [row("2"), row("1")])
    with pytest.raises(SystemExit):
        igblast_translate.main(str(tmp_path / "reads.fastq"), str(tmp_path / "out.fasta"),
                               [str(tmp_path / "c1.tsv")])
    write_airr(tmp_path / "c1.tsv", [row("1")])
    with pytest.raises(SystemExit):
        igblast_translate.main(str(tmp_path / "reads.fastq"), str(tmp_path / "out.fasta"),
                               [str(tmp_path / "c1.tsv")])

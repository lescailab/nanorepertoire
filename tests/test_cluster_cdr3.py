"""Unit tests for ``bin/cluster_cdr3.py``.

Run with ``pytest tests/test_cluster_cdr3.py`` from the repository root.
"""

import csv
import importlib.util
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "bin"))  # cluster_cdr3.py imports run_nanocdrx.py


def _load(name):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cluster_cdr3 = _load("cluster_cdr3")
sequence_accounting = _load("sequence_accounting")

FR = "QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAA"
FR4 = "WGQGTQVTVSS"
# five distinct sequences; B and C carry the same CDR3
SEQ = {"A": FR + "DRGYSSSWYDY" + FR4, "B": FR + "DRGYTSSWYDY" + FR4, "C": FR + "DRGYTSSWYDY" + FR4[:-1] + "P",
       "D": FR + "GGLW" + FR4, "E": FR + "XXXX" + FR4}
CDR3 = {"A": "DRGYSSSWYDY", "B": "DRGYTSSWYDY", "C": "DRGYTSSWYDY", "D": "GGLW", "E": None}


def write_inputs(tmp_path, reads, clusters):
    """reads: [(name, sequence key)]; clusters: [[names], ...], the first name of each is the representative."""
    with open(tmp_path / "t.fasta", "w") as handle:
        for name, key in reads:
            handle.write(f"@{name} x\n{SEQ[key]}\n")
    with open(tmp_path / "t.clstr", "w") as handle:
        for k, names in enumerate(clusters):
            handle.write(f">Cluster {k}\n")
            for i, name in enumerate(names):
                handle.write(f"{i}\t130aa, >{name}... " + ("*\n" if i == 0 else "at 95.00%\n"))
    # nanoCDR-X tables of the distinct sequences, in two chunks; chunk statuses are not used
    keys = sorted({key for _, key in reads})
    for part, chunk in enumerate((keys[:2], keys[2:]), 1):
        with open(tmp_path / f"t.{part:05d}_cdr3.tsv", "w") as handle:
            handle.write("ID\tCDR3\tsequence\tunique\n")
            for key in chunk:
                status = "no-cdr3" if CDR3[key] is None else "non-unique"
                handle.write(f"{key}\t{CDR3[key] or 'NA'}\t{SEQ[key]}\t{status}\n")
    return [str(tmp_path / "t.00001_cdr3.tsv"), str(tmp_path / "t.00002_cdr3.tsv")]


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_distinct_keeps_the_first_name(tmp_path):
    write_inputs(tmp_path, [("1", "A"), ("2", "B"), ("3", "A"), ("4", "C")], [["1", "2", "3", "4"]])
    cluster_cdr3.distinct(str(tmp_path / "t.fasta"), str(tmp_path / "d.fasta"))
    assert (tmp_path / "d.fasta").read_text() == f">1\n{SEQ['A']}\n>2\n{SEQ['B']}\n>4\n{SEQ['C']}\n"


def test_pick_prefers_the_representative_then_the_cd_hit_order():
    first = {"X": 0, "Y": 1, "Z": 2}
    assert cluster_cdr3.pick({"X": 2, "Y": 3}, first, "X") == "Y"
    assert cluster_cdr3.pick({"X": 3, "Y": 3}, first, "Y") == "Y"
    assert cluster_cdr3.pick({"Z": 3, "Y": 3}, first, "X") == "Y"


def test_assign(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)   # the prefix is the sample name, as in the pipeline
    # cluster 0: representative 1 (A), then B, C, C -> the most abundant sequence is C (2 of 4)
    # cluster 1: representative 5 (E, no CDR3) and A, one each -> the tie goes to the representative,
    #            which has no CDR3, so the most abundant sequence with a CDR3 is taken: A
    # cluster 2: E alone -> no CDR3
    # cluster 3: D twice; cluster 4: B, a CDR3 already reported by cluster 0
    # cluster 5: A (representative), B, D, B, D -> tie between B and D, B comes first in the cluster
    # cluster 6: C, A, A, A, B, B, C -> A (3 copies), although the CDR3 of B and C is carried by 4 members
    reads = [("1", "A"), ("2", "B"), ("3", "C"), ("4", "C"), ("5", "E"), ("6", "A"), ("7", "E"),
             ("8", "D"), ("9", "D"), ("10", "B"),
             ("11", "A"), ("12", "B"), ("13", "D"), ("14", "B"), ("15", "D"),
             ("16", "C"), ("17", "A"), ("18", "A"), ("19", "A"), ("20", "B"), ("21", "B"), ("22", "C")]
    clusters = [["1", "2", "3", "4"], ["5", "6"], ["7"], ["8", "9"], ["10"],
                ["11", "12", "13", "14", "15"], ["16", "17", "18", "19", "20", "21", "22"]]
    tables = write_inputs(tmp_path, reads, clusters)
    prefix = "s"
    cluster_cdr3.assign(str(tmp_path / "t.clstr"), str(tmp_path / "t.fasta"), prefix, tables)

    out = rows(prefix + "_cdr3.tsv")
    T, S, G = "DRGYTSSWYDY", "DRGYSSSWYDY", "GGLW"
    assert [r["ID"] for r in out] == ["1", "5", "7", "8", "10", "11", "16"]
    assert [r["sequence"] for r in out] == [SEQ[k] for k in ("C", "A", "E", "D", "B", "B", "A")]
    assert [r["CDR3"] for r in out] == [T, S, "NA", G, T, T, S]
    assert [r["unique"] for r in out] == ["unique", "unique", "no-cdr3", "unique", "non-unique", "non-unique",
                                          "non-unique"]
    assert [r["sequence_rule"] for r in out] == ["most_abundant", "most_abundant_with_cdr3"] + ["most_abundant"] * 5
    assert [(r["cdr3_sequences"], r["cluster_sequences"], r["cluster_cdr3s"], r["sequence_count"]) for r in out] == [
        ("3", "4", "2", "2"), ("1", "2", "1", "1"), ("0", "1", "0", "1"), ("2", "2", "1", "2"),
        ("1", "1", "1", "1"), ("2", "5", "3", "2"), ("3", "7", "2", "3")]

    assert (tmp_path / "s_cdr3.fasta").read_text() == f">1\n{T}\n>5\n{S}\n>8\n{G}\n"
    hist = (tmp_path / "s_cdr3.hist").read_text().splitlines()
    assert hist[0] == "Size,Count" and "4,1" in hist and "11,2" in hist

    seqs = rows(prefix + "_cdr3_sequences.tsv")
    assert [(r["CDR3"], r["sequences"], r["clusters"]) for r in seqs] == [(T, "10", "4"), (S, "6", "4"), (G, "4", "2")]

    summary = sequence_accounting.parse_cdr3_summary(prefix + "_cdr3_summary.tsv")["s"]
    assert summary["input_sequences"] == 7
    assert summary["with_cdr3"] == 6 and summary["no_cdr3"] == 1
    assert summary["unique"] == 3 and summary["non_unique"] == 3
    assert summary["sequences"] == 22
    assert summary["sequences_with_cdr3"] == 20
    assert summary["sequences_with_cluster_cdr3"] == 3 + 1 + 0 + 2 + 1 + 2 + 3
    counts, warnings = sequence_accounting.account(cluster_sizes=[4, 2, 1, 2, 1, 5, 7], cdr3=summary)
    assert warnings == []


def test_assign_stops_on_missing_inputs(tmp_path):
    tables = write_inputs(tmp_path, [("1", "A"), ("2", "B")], [["1"]])
    with pytest.raises(SystemExit):   # sequence 2 is in no cluster
        cluster_cdr3.assign(str(tmp_path / "t.clstr"), str(tmp_path / "t.fasta"), str(tmp_path / "s"), tables)
    tables = write_inputs(tmp_path, [("1", "A"), ("2", "B")], [["1", "2"]])
    with pytest.raises(SystemExit):   # no nanoCDR-X row for A and B, which are both in the first table
        cluster_cdr3.assign(str(tmp_path / "t.clstr"), str(tmp_path / "t.fasta"), str(tmp_path / "s"), tables[1:])

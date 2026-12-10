"""Unit tests for ``bin/cdr3_families.py``.

Run with ``pytest tests/test_cdr3_families.py`` from the repository root.
"""

import csv
import importlib.util
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
# registered under its name, so that the worker processes of multiprocessing can import it
sys.path.insert(0, str(REPO_ROOT / "bin"))
spec = importlib.util.spec_from_file_location("cdr3_families", REPO_ROOT / "bin" / "cdr3_families.py")
cdr3_families = importlib.util.module_from_spec(spec)
sys.modules["cdr3_families"] = cdr3_families
spec.loader.exec_module(cdr3_families)


def test_max_mismatches():
    assert [cdr3_families.max_mismatches(n, 0.8, 0) for n in (4, 5, 9, 10, 14, 15, 19, 20)] == [0, 1, 1, 2, 2, 3, 3, 4]
    assert cdr3_families.max_mismatches(7, 0.8, 8) == 0
    assert cdr3_families.max_mismatches(8, 0.8, 8) == 1


def test_single_linkage_same_length_only():
    counts = {"AAAAAAAAAA": 10, "AAAAAAAACC": 5, "AAAAAACCCC": 1,   # chain: 2 then 2 substitutions
              "CCCCCCCCCC": 3,                                    # 8 or more substitutions from the others
              "AAAAAAAAAAA": 7}                                   # one residue longer
    fams = cdr3_families.families(counts, 0.8, 8)
    assert fams == [["AAAAAAAAAA", "AAAAAAAACC", "AAAAAACCCC"], ["AAAAAAAAAAA"], ["CCCCCCCCCC"]]


def test_short_cdr3s_join_only_identical_ones():
    counts = {"GAAGD": 5, "GAAGE": 4, "GAAGF": 3}
    assert cdr3_families.families(counts, 0.8, 0) == [["GAAGD", "GAAGE", "GAAGF"]]
    assert cdr3_families.families(counts, 0.8, 8) == [["GAAGD"], ["GAAGE"], ["GAAGF"]]


def test_parallel_equals_serial():
    counts = {"".join("ACDEFG"[(i * j) % 6] for j in range(n)): i + 1 for i in range(60) for n in (12, 15, 18)}
    assert cdr3_families.families(counts, 0.8, 8, cpus=1) == cdr3_families.families(counts, 0.8, 8, cpus=3)


def test_main_outputs(tmp_path):
    source = tmp_path / "s_cdr3_sequences.tsv"
    source.write_text("CDR3\tsequences\tclusters\nAAAAAAAAAA\t10\t2\nAAAAAAAACC\t5\t1\nAAXAAAAAAA\t4\t1\n"
                      "CCCCCCCCCC\t3\t1\n")
    prefix = str(tmp_path / "s")
    cdr3_families.main(["--input", str(source), "--prefix", prefix, "--cpus", "1"])
    with open(prefix + "_cdr3_families.tsv") as handle:
        fams = list(csv.DictReader(handle, delimiter="\t"))
    assert [(f["family"], f["cdr3s"], f["sequences"], f["top_cdr3"]) for f in fams] == [
        ("F1", "2", "15", "AAAAAAAAAA"), ("F2", "1", "3", "CCCCCCCCCC")]   # the CDR3 with X is left out
    assert fams[0]["percent"] == "83.3333"
    members = (tmp_path / "s_cdr3_family_members.tsv").read_text().splitlines()
    assert members == ["CDR3\tfamily\tsequences", "AAAAAAAAAA\tF1\t10", "AAAAAAAACC\tF1\t5", "CCCCCCCCCC\tF2\t3"]
    # one tree, for the only family with more than one CDR3, wide enough for its title
    svg = (tmp_path / "s_family_F1.svg").read_text()
    assert not (tmp_path / "s_family_F2.svg").exists()
    width = int(re.search(r'width="(\d+)"', svg).group(1))
    title = re.search(r'font-size="13"[^>]*>([^<]+)<', svg).group(1)
    assert width >= 10 + 8 * len(title)

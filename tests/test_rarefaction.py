"""Unit tests for ``bin/rarefaction.py``.

Run with ``pytest tests/test_rarefaction.py`` from the repository root.
"""

import importlib.util
import math
import random
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location("rarefaction", REPO_ROOT / "bin" / "rarefaction.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rf = _load()

# 10 CDR3s: one seen 50 times, three seen twice, six seen once (N = 62).
ABUNDANCE = [50, 2, 2, 2, 1, 1, 1, 1, 1, 1]


def test_full_depth_gives_the_observed_cdr3s():
    assert rf.rarefy(ABUNDANCE, sum(ABUNDANCE)) == len(ABUNDANCE)


def test_zero_depth_gives_none():
    assert rf.rarefy(ABUNDANCE, 0) == 0.0


def test_one_sequence_gives_one_cdr3():
    assert rf.rarefy(ABUNDANCE, 1) == pytest.approx(1.0)


def test_rarefaction_matches_random_subsampling():
    reads = [i for i, a in enumerate(ABUNDANCE) for _ in range(a)]
    rng = random.Random(1)
    n = 20
    simulated = sum(len(set(rng.sample(reads, n))) for _ in range(20000)) / 20000
    assert rf.rarefy(ABUNDANCE, n) == pytest.approx(simulated, abs=0.05)


def test_curve_never_decreases_and_ends_at_twice_the_depth():
    observed, extrapolated = rf.curve(ABUNDANCE, points=10)
    values = [v for _, v in observed] + [v for _, v in extrapolated]
    assert all(b >= a - 1e-9 for a, b in zip(values, values[1:]))
    assert observed[-1] == (62, 10.0)
    assert extrapolated[0][0] == 62 and extrapolated[-1][0] == 124


def test_no_cdr3_seen_once_means_complete_sampling():
    abundance = [5, 4, 3, 2, 2]
    summary = rf.summarise(abundance)
    assert summary["coverage_pct"] == 100.0
    assert summary["new_per_1000"] == 0.0
    assert summary["expected_at_double"] == 5.0


def test_coverage_and_extrapolation_follow_chao():
    N, f1, f2 = 62, 6, 3
    summary = rf.summarise(ABUNDANCE)
    assert summary["seen_once"] == f1 and summary["seen_twice"] == f2
    expected_coverage = 1 - (f1 / N) * ((N - 1) * f1 / ((N - 1) * f1 + 2 * f2))
    assert summary["coverage_pct"] == pytest.approx(100 * expected_coverage)
    f0 = (N - 1) / N * f1 ** 2 / (2 * f2)
    assert summary["expected_at_double"] == pytest.approx(10 + f0 * (1 - (1 - f1 / (N * f0 + f1)) ** N))


def test_common_depth_is_rarefied():
    summary = rf.summarise(ABUNDANCE, common_depth=20)
    assert summary["distinct_at_common_depth"] == pytest.approx(rf.rarefy(ABUNDANCE, 20))


def test_empty_sample_is_undefined():
    assert rf.summarise([]) is None


def test_abundances_join_clusters_to_their_representative():
    clusterbig = [
        {"Representative": "1", "Count": "10", "Sample": "s1"},
        {"Representative": "2", "Count": "5", "Sample": "s1"},
        {"Representative": "3", "Count": "2", "Sample": "s1"},
        {"Representative": "4", "Count": "7", "Sample": "s1"},
        {"Representative": "1", "Count": "3", "Sample": "s2"},
    ]
    fastaseq = [
        {"ID": "1", "CDR3": "AAA", "sample": "s1"},
        {"ID": "2", "CDR3": "AAA", "sample": "s1"},   # same CDR3 as cluster 1: abundances add up
        {"ID": "3", "CDR3": "NA", "sample": "s1"},    # no CDR3 called
        {"ID": "1", "CDR3": "CCC", "sample": "s2"},
    ]
    abundances, without = rf.cdr3_abundances(clusterbig, fastaseq)
    assert abundances["s1"] == {"AAA": 15}
    assert abundances["s2"] == {"CCC": 3}
    assert without == {"s1": 9}   # 2 with no CDR3 + 7 whose representative is missing


def test_tsv_has_one_line_per_sample_and_na_where_undefined(tmp_path):
    out = tmp_path / "r.tsv"
    summaries = {"s1": dict(rf.summarise(ABUNDANCE, 20), without_cdr3=0), "s2": None}
    rf.write_tsv(summaries, out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == [name for name, _ in rf.TSV_COLUMNS]
    assert lines[1].startswith("s1\t62\t10\t6\t3\t")
    assert lines[2] == "s2" + "\tNA" * (len(rf.TSV_COLUMNS) - 1)

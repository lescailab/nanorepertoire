#!/usr/bin/env python3
"""Rarefaction and extrapolation of the CDR3 repertoire of each sample.

Every clustered sequence takes the CDR3 called by nanoCDR-X on the representative of
its CD-HIT cluster, as in the rest of the report. The abundance of a CDR3 in a sample
is therefore the sum of the sizes of the clusters whose representative carries it,
obtained by joining ``clusterbig.csv`` (Representative, Count, Sample) with
``fastaSeq.csv`` (ID, CDR3, sample).

From those abundances, without any random draw:

* rarefaction: the expected number of distinct CDR3s among n of the N sequences drawn
  without replacement, S(n) = sum over CDR3s of 1 - C(N - a, n) / C(N, n), where a is
  the abundance of the CDR3 (Hurlbert 1971);
* extrapolation to N + m sequences, S(N + m) = S + f0 * (1 - (1 - f1 / (N f0 + f1)) ** m),
  with f1 and f2 the CDR3s seen once and twice and f0 the estimated number of unseen
  CDR3s (Chao et al. 2014, Ecological Monographs 84:45-67);
* sample coverage, the estimated probability that the next sequence carries a CDR3
  already seen, C = 1 - (f1 / N) * ((N - 1) f1 / ((N - 1) f1 + 2 f2)) (Chao & Jost 2012,
  Ecology 93:2533-2547).

The extrapolation is reliable up to about twice the observed depth (Chao et al. 2014),
so the report does not go further. None is returned where a quantity is undefined.
"""

import csv
import math
from collections import Counter, defaultdict

__all__ = ["cdr3_abundances", "rarefy", "extrapolate", "summarise", "curve", "write_tsv",
           "TSV_COLUMNS"]

EXTRAPOLATION_FACTOR = 2.0


def cdr3_abundances(clusterbig, fastaseq):
    """Abundance of each CDR3 per sample, and the sequences that could not be assigned one.

    ``clusterbig`` and ``fastaseq`` are lists of row dicts. Returns
    ``({sample: Counter(cdr3 -> sequences)}, {sample: sequences without a CDR3})``; a
    sequence has no CDR3 when its representative has none or is missing from fastaSeq.
    """
    cdr3_of = {}
    for row in fastaseq:
        sample = row.get("sample", row.get("Sample"))
        cdr3 = (row.get("CDR3") or "").strip()
        cdr3_of[(sample, str(row.get("ID", "")).strip())] = cdr3 if cdr3 and cdr3 != "NA" else None
    abundances = defaultdict(Counter)
    without = Counter()
    for row in clusterbig:
        sample = row.get("Sample", row.get("sample"))
        try:
            size = int(float(row.get("Count", 0)))
        except (TypeError, ValueError):
            continue
        cdr3 = cdr3_of.get((sample, str(row.get("Representative", "")).strip()))
        if cdr3 is None:
            without[sample] += size
        else:
            abundances[sample][cdr3] += size
    return dict(abundances), dict(without)


def _ln_choose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def rarefy(abundance, n):
    """Expected number of distinct CDR3s among n sequences drawn without replacement.

    ``abundance`` is the list of CDR3 abundances of one sample.
    """
    total = sum(abundance)
    if n >= total:
        return float(len(abundance))
    if n <= 0:
        return 0.0
    base = _ln_choose(total, n)
    expected = 0.0
    for a, k in Counter(abundance).items():  # CDR3s with the same abundance share one term
        if total - a < n:
            expected += k
        else:
            expected += k * (1.0 - math.exp(_ln_choose(total - a, n) - base))
    return expected


def _unseen(total, f1, f2):
    """Chao1 estimate of the CDR3s present but not seen (f0), as in Chao et al. 2014."""
    if total <= 1 or f1 == 0:
        return 0.0
    if f2 > 0:
        return (total - 1) / total * f1 * f1 / (2 * f2)
    return (total - 1) / total * f1 * (f1 - 1) / 2


def extrapolate(abundance, m):
    """Expected number of distinct CDR3s after m more sequences than observed."""
    total, observed = sum(abundance), len(abundance)
    freq = Counter(abundance)
    f1, f2 = freq.get(1, 0), freq.get(2, 0)
    f0 = _unseen(total, f1, f2)
    if f0 <= 0 or m <= 0:
        return float(observed)
    return observed + f0 * (1 - (1 - f1 / (total * f0 + f1)) ** m)


def summarise(abundance, common_depth=None):
    """Depth statistics of one sample; None where undefined."""
    total, observed = sum(abundance), len(abundance)
    if total == 0:
        return None
    freq = Counter(abundance)
    f1, f2 = freq.get(1, 0), freq.get(2, 0)
    if f1 == 0:
        coverage = 1.0
    else:
        coverage = 1 - (f1 / total) * ((total - 1) * f1 / ((total - 1) * f1 + 2 * f2))
    at_double = extrapolate(abundance, round(total * (EXTRAPOLATION_FACTOR - 1)))
    return {
        "sequences": total,
        "distinct": observed,
        "seen_once": f1,
        "seen_twice": f2,
        "coverage_pct": 100 * coverage,
        "new_per_1000": extrapolate(abundance, 1000) - observed,
        "expected_at_double": at_double,
        "gain_at_double_pct": 100 * (at_double / observed - 1) if observed else None,
        "common_depth": common_depth,
        "distinct_at_common_depth": rarefy(abundance, common_depth) if common_depth else None,
    }


def curve(abundance, points=40):
    """Rarefaction curve (depth, expected distinct) up to the observed depth, then the
    extrapolation to twice the observed depth: two lists of (depth, value)."""
    total = sum(abundance)
    observed = [(round(total * k / points), rarefy(abundance, round(total * k / points)))
                for k in range(points + 1)]
    steps = 8
    extrapolated = [(total + round(total * (EXTRAPOLATION_FACTOR - 1) * k / steps),
                     extrapolate(abundance, round(total * (EXTRAPOLATION_FACTOR - 1) * k / steps)))
                    for k in range(steps + 1)]
    return observed, extrapolated


TSV_COLUMNS = [
    ("Sample", None),
    ("Sequences_with_CDR3", "sequences"),
    ("Distinct_CDR3", "distinct"),
    ("CDR3_seen_once", "seen_once"),
    ("CDR3_seen_twice", "seen_twice"),
    ("Sample_coverage_pct", "coverage_pct"),
    ("New_CDR3_per_1000_more_sequences", "new_per_1000"),
    ("Expected_distinct_CDR3_at_twice_the_depth", "expected_at_double"),
    ("Gain_at_twice_the_depth_pct", "gain_at_double_pct"),
    ("Common_depth", "common_depth"),
    ("Distinct_CDR3_at_common_depth", "distinct_at_common_depth"),
    ("Sequences_without_CDR3", "without_cdr3"),
]


def write_tsv(summaries, path):
    """One line per sample with the columns of TSV_COLUMNS; NA where undefined."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([name for name, _ in TSV_COLUMNS])
        for sample in sorted(summaries):
            row = summaries[sample] or {}
            out = [sample]
            for _, key in TSV_COLUMNS[1:]:
                value = row.get(key)
                if value is None:
                    out.append("NA")
                elif isinstance(value, float):
                    out.append(f"{value:.2f}" if key == "coverage_pct" or key.endswith("pct") else f"{value:.1f}")
                else:
                    out.append(value)
            writer.writerow(out)

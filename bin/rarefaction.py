#!/usr/bin/env python3
"""Rarefaction and extrapolation of the repertoire of each sample, on two units.

* ``cdr3``: the CDR3 of each sequence. Every clustered sequence counts with the CDR3 that
  nanoCDR-X found on its own amino-acid sequence, so the abundance of a CDR3 is the number
  of sequences that carry it (``<sample>_cdr3_sequences.tsv`` of bin/cluster_cdr3.py).
  This is the clonotype defined on the CDR3, the unit of most repertoire studies and of
  alpseq. Sequences without a CDR3 are left out.
* ``cluster``: the CD-HIT clusters, i.e. the whole VHH grouped at the clustering identity.
  The abundance of a cluster is its number of sequences (``clusterbig.csv``).

From those abundances, without any random draw:

* rarefaction: the expected number of distinct units among n of the N sequences drawn
  without replacement, S(n) = sum over units of 1 - C(N - a, n) / C(N, n), where a is
  the abundance of the unit (Hurlbert 1971);
* extrapolation to N + m sequences, S(N + m) = S + f0 * (1 - (1 - f1 / (N f0 + f1)) ** m),
  with f1 and f2 the units seen once and twice and f0 the estimated number of unseen
  units (Chao et al. 2014, Ecological Monographs 84:45-67);
* sample coverage, the estimated probability that the next sequence belongs to a unit
  already seen, C = 1 - (f1 / N) * ((N - 1) f1 / ((N - 1) f1 + 2 f2)) (Chao & Jost 2012,
  Ecology 93:2533-2547).

Units seen once are kept: the extrapolation and the coverage are computed from them.
The extrapolation is reliable up to about twice the observed depth (Chao et al. 2014),
so the report does not go further. None is returned where a quantity is undefined.
"""

import csv
import math
from collections import Counter, defaultdict

__all__ = ["BASES", "cdr3_abundances", "cluster_abundances", "rarefy", "extrapolate", "summarise",
           "curve", "write_tsv", "TSV_COLUMNS"]

EXTRAPOLATION_FACTOR = 2.0

# (key, description, name of the unit in the plural)
BASES = (("cdr3", "CDR3 of each sequence", "CDR3s"),
         ("cluster", "CD-HIT clusters", "clusters"))


def cdr3_abundances(tables):
    """{sample: Counter(CDR3 -> sequences)} from {sample: rows of <sample>_cdr3_sequences.tsv}."""
    abundances = {}
    for sample, rows in tables.items():
        counts = Counter()
        for row in rows:
            cdr3 = (row.get("CDR3") or "").strip()
            try:
                n = int(float(row.get("sequences", 0)))
            except (TypeError, ValueError):
                continue
            if cdr3 and cdr3 != "NA" and n > 0:
                counts[cdr3] += n
        abundances[sample] = counts
    return abundances


def cluster_abundances(clusterbig):
    """{sample: [size of each cluster]} from the rows of clusterbig.csv (Representative, Count, Sample)."""
    sizes = defaultdict(list)
    for row in clusterbig:
        try:
            size = int(float(row.get("Count", 0)))
        except (TypeError, ValueError):
            continue
        if size > 0:
            sizes[row.get("Sample", row.get("sample"))].append(size)
    return dict(sizes)


def _ln_choose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def rarefy(abundance, n):
    """Expected number of distinct units among n sequences drawn without replacement.

    ``abundance`` is the list of the abundances of the units of one sample.
    """
    total = sum(abundance)
    if n >= total:
        return float(len(abundance))
    if n <= 0:
        return 0.0
    base = _ln_choose(total, n)
    expected = 0.0
    for a, k in Counter(abundance).items():  # units with the same abundance share one term
        if total - a < n:
            expected += k
        else:
            expected += k * (1.0 - math.exp(_ln_choose(total - a, n) - base))
    return expected


def _unseen(total, f1, f2):
    """Chao1 estimate of the units present but not seen (f0), as in Chao et al. 2014."""
    if total <= 1 or f1 == 0:
        return 0.0
    if f2 > 0:
        return (total - 1) / total * f1 * f1 / (2 * f2)
    return (total - 1) / total * f1 * (f1 - 1) / 2


def extrapolate(abundance, m):
    """Expected number of distinct units after m more sequences than observed."""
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
    """Rarefaction curve (depth, expected distinct units) up to the observed depth, then the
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
    ("Unit", None),
    ("Sequences", "sequences"),
    ("Distinct", "distinct"),
    ("Seen_once", "seen_once"),
    ("Seen_twice", "seen_twice"),
    ("Sample_coverage_pct", "coverage_pct"),
    ("New_per_1000_more_sequences", "new_per_1000"),
    ("Expected_distinct_at_twice_the_depth", "expected_at_double"),
    ("Gain_at_twice_the_depth_pct", "gain_at_double_pct"),
    ("Common_depth", "common_depth"),
    ("Distinct_at_common_depth", "distinct_at_common_depth"),
    ("Sequences_without_CDR3", "without_cdr3"),
]


def write_tsv(summaries, path):
    """One line per sample and unit ({(sample, unit key): summary or None}), units in the order
    of BASES, with the columns of TSV_COLUMNS; NA where undefined."""
    order = {key: i for i, (key, _, _) in enumerate(BASES)}
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([name for name, _ in TSV_COLUMNS])
        for sample, unit in sorted(summaries, key=lambda k: (k[0], order.get(k[1], len(order)), k[1])):
            row = summaries[(sample, unit)] or {}
            out = [sample, unit]
            for _, key in TSV_COLUMNS[2:]:
                value = row.get(key)
                if value is None:
                    out.append("NA")
                elif isinstance(value, float):
                    out.append(f"{value:.2f}" if key.endswith("pct") else f"{value:.1f}")
                else:
                    out.append(value)
            writer.writerow(out)

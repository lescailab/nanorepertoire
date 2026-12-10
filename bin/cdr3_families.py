#!/usr/bin/env python3
"""Group the CDR3s of a sample into families and draw the main families as trees.

CD-HIT groups whole VHH sequences at 90% identity: variants of one CDR3 can end up in many
clusters when the rest of the VHH differs, and a cluster says nothing about the CDR3
variants it holds. Here the CDR3s themselves are grouped.

Families. Two CDR3s are linked when they have the same length and at least --identity of
their positions identical (at most floor((1 - identity) x length) substitutions: 3 for a
CDR3 of 15 to 19 residues with the default 0.8). A family is a connected group of linked
CDR3s (single linkage): A linked to B and B to C puts A, B and C in one family, the usual
definition of a clonal family when no germline genes are used. CDR3s shorter than
--min-length residues are linked only to identical CDR3s, i.e. each forms a family of its
own: with few residues a single substitution already joins unrelated CDR3s, and chains of
such links merge them into large artificial families. CDR3s with a residue other than the
20 standard amino acids are left out. Families are named F1, F2, ... by decreasing number
of sequences.

Trees. For the --trees largest families with more than one CDR3, the --leaves CDR3s with
most sequences are joined by average linkage (UPGMA) on the Hamming distance: the most
similar CDR3s join first, then the groups join as the identity required decreases.

Input: <sample>_cdr3_sequences.tsv written by bin/cluster_cdr3.py (CDR3, sequences,
clusters), the CDR3 of every translated sequence.
Outputs:
  <prefix>_cdr3_families.tsv        one row per family: family, length, cdr3s (distinct
                                    CDR3s), sequences, percent (of the sequences with a
                                    CDR3), top_cdr3 (the CDR3 with most sequences),
                                    top_cdr3_sequences
  <prefix>_cdr3_family_members.tsv  one row per CDR3: CDR3, family, sequences
  <prefix>_family_F<n>.svg          the trees
Python 3 standard library only.
"""

import argparse
import collections
import csv
import html
import os
from multiprocessing import Pool

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def max_mismatches(length, identity, min_length):
    if length < min_length:
        return 0
    return int((1 - identity) * length + 1e-9)


def _within(a, b, d):
    m = 0
    for x, y in zip(a, b):
        if x != y:
            m += 1
            if m > d:
                return False
    return True


def families_one_length(args):
    """Family root of each CDR3 of a list of CDR3s of the same length, within d substitutions.

    Two CDR3s within d substitutions share at least one of d + 1 consecutive segments
    exactly (pigeonhole principle), so only CDR3s sharing a segment are compared."""
    seqs, d = args
    n, length = len(seqs), len(seqs[0])
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if d > 0:
        k = d + 1
        bounds = [round(j * length / k) for j in range(k + 1)]
        for j in range(k):
            buckets = collections.defaultdict(list)
            for i, s in enumerate(seqs):
                buckets[s[bounds[j]:bounds[j + 1]]].append(i)
            for members in buckets.values():
                for x in range(len(members)):
                    for y in range(x + 1, len(members)):
                        a, b = members[x], members[y]
                        ra, rb = find(a), find(b)
                        if ra != rb and _within(seqs[a], seqs[b], d):
                            parent[ra] = rb
    return [find(i) for i in range(n)]


def families(counts, identity=0.8, min_length=8, cpus=1):
    """counts: {CDR3: sequences}. Returns [[CDR3, ...] per family], families by decreasing
    sequences (ties: the family whose first CDR3 comes first alphabetically), CDR3s of a
    family by decreasing sequences, then alphabetically."""
    by_length = collections.defaultdict(list)
    for cdr3 in counts:
        by_length[len(cdr3)].append(cdr3)
    lengths = sorted(by_length)
    jobs = [(sorted(by_length[n]), max_mismatches(n, identity, min_length)) for n in lengths]
    if cpus > 1 and len(jobs) > 1:
        with Pool(min(cpus, len(jobs))) as pool:
            roots = pool.map(families_one_length, jobs)
    else:
        roots = [families_one_length(job) for job in jobs]
    groups = collections.defaultdict(list)
    for (seqs, _), root in zip(jobs, roots):
        for cdr3, r in zip(seqs, root):
            groups[(len(cdr3), r)].append(cdr3)
    out = []
    for members in groups.values():
        members.sort(key=lambda s: (-counts[s], s))
        out.append(members)
    out.sort(key=lambda g: (-sum(counts[s] for s in g), g[0]))
    return out


def upgma(items, dist):
    """Average-linkage tree of items; a leaf is an int (index in items), a join is (left, right, height)."""
    if len(items) == 1:
        return 0
    nodes = {i: (i, 1) for i in range(len(items))}
    d = {(i, j): dist(items[i], items[j]) for i in range(len(items)) for j in range(i + 1, len(items))}
    nxt = len(items)
    while len(nodes) > 1:
        (i, j), h = min(d.items(), key=lambda kv: (kv[1], kv[0]))
        (ni, si), (nj, sj) = nodes.pop(i), nodes.pop(j)
        for k in nodes:
            dik = d.pop((min(i, k), max(i, k)))
            djk = d.pop((min(j, k), max(j, k)))
            d[(k, nxt)] = (dik * si + djk * sj) / (si + sj)
        d.pop((i, j))
        nodes[nxt] = ((ni, nj, h), si + sj)
        nxt += 1
    return next(iter(nodes.values()))[0]


def hamming_fraction(a, b):
    return sum(x != y for x, y in zip(a, b)) / len(a)


def leaves(node):
    return [node] if isinstance(node, int) else leaves(node[0]) + leaves(node[1])


def svg_tree(path, title, labels, root):
    """Leaves on the right, root on the left; the x axis is the identity at which branches join."""
    order = leaves(root)
    row, top, tree_w, left = 16, 46, 260, 10
    label_x = left + tree_w + 8
    label_w = 7 * max(len(labels[i]) for i in order) + 10
    axis_note = "Identity at which the branches join (average linkage)"
    # wide enough for the labels, the title (13 px font) and the axis note (9 px font)
    width = max(label_x + label_w, left + 8 * len(title), left + 6 * len(axis_note)) + 20
    height = top + row * len(order) + 40
    maxh = root[2] if not isinstance(root, int) and root[2] > 0 else 0.05
    xof = lambda h: left + tree_w * (1 - h / maxh)  # noqa: E731
    ypos = {leaf: top + row * k + row / 2 for k, leaf in enumerate(order)}
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'font-family="Menlo, monospace" font-size="11">',
           f'<rect width="{width}" height="{height}" fill="white"/>',
           f'<text x="{left}" y="18" font-size="13" font-family="Helvetica, sans-serif">{html.escape(title)}</text>']

    def draw(node):
        if isinstance(node, int):
            return xof(0), ypos[node]
        (x1, y1), (x2, y2) = draw(node[0]), draw(node[1])
        x = xof(node[2])
        out.append(f'<path d="M{x1:.1f},{y1:.1f}H{x:.1f}V{y2:.1f}H{x2:.1f}" fill="none" '
                   f'stroke="#335" stroke-width="1.2"/>')
        return x, (y1 + y2) / 2

    draw(root)
    for leaf in order:
        out.append(f'<text x="{label_x}" y="{ypos[leaf] + 4:.1f}">{html.escape(labels[leaf])}</text>')
    ya = top + row * len(order) + 12
    out.append(f'<line x1="{left}" y1="{ya}" x2="{left + tree_w}" y2="{ya}" stroke="#333"/>')
    for t in range(6):
        h = maxh * t / 5
        out.append(f'<text x="{xof(h) - 10:.1f}" y="{ya + 13}" font-size="9">{100 * (1 - h):.0f}%</text>')
    out.append(f'<text x="{left}" y="{ya + 27}" font-size="9" font-family="Helvetica, sans-serif">'
               f'{axis_note}</text>')
    out.append('</svg>')
    with open(path, "w") as handle:
        handle.write("\n".join(out) + "\n")


def read_counts(path):
    counts, left_out = {}, 0
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cdr3 = row["CDR3"]
            if not cdr3 or not set(cdr3) <= STANDARD_AA:
                left_out += 1
                continue
            counts[cdr3] = counts.get(cdr3, 0) + int(row["sequences"])
    return counts, left_out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input", required=True, help="<sample>_cdr3_sequences.tsv (bin/cluster_cdr3.py)")
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--identity", type=float, default=0.8)
    parser.add_argument("--min-length", type=int, default=8)
    parser.add_argument("--trees", type=int, default=3, help="largest families drawn as trees")
    parser.add_argument("--leaves", type=int, default=40, help="CDR3s with most sequences drawn in a tree")
    parser.add_argument("--cpus", type=int, default=os.cpu_count() or 1)
    args = parser.parse_args(argv)

    counts, left_out = read_counts(args.input)
    fams = families(counts, args.identity, args.min_length, args.cpus)
    total = sum(counts.values())

    with open(f"{args.prefix}_cdr3_families.tsv", "w") as handle:
        handle.write("family\tlength\tcdr3s\tsequences\tpercent\ttop_cdr3\ttop_cdr3_sequences\n")
        for i, members in enumerate(fams, 1):
            n = sum(counts[s] for s in members)
            handle.write(f"F{i}\t{len(members[0])}\t{len(members)}\t{n}\t{100 * n / total:.4f}\t"
                         f"{members[0]}\t{counts[members[0]]}\n")
    with open(f"{args.prefix}_cdr3_family_members.tsv", "w") as handle:
        handle.write("CDR3\tfamily\tsequences\n")
        for i, members in enumerate(fams, 1):
            for cdr3 in members:
                handle.write(f"{cdr3}\tF{i}\t{counts[cdr3]}\n")

    drawn = 0
    for i, members in enumerate(fams, 1):
        if drawn == args.trees:
            break
        if len(members) < 2:
            continue
        shown = members[:args.leaves]
        root = upgma(shown, hamming_fraction)
        n = sum(counts[s] for s in members)
        title = (f"{args.prefix}, family F{i}: {len(members)} CDR3s, {n} sequences "
                 f"({100 * n / total:.1f}%); the {len(shown)} CDR3s with most sequences")
        svg_tree(f"{args.prefix}_family_F{i}.svg", title, [f"{s}  {counts[s]}" for s in shown], root)
        drawn += 1

    multi = sum(1 for members in fams if len(members) > 1)
    print(f"cdr3_families.py: {len(counts)} CDR3s ({left_out} left out, non-standard residues), "
          f"{total} sequences, {len(fams)} families, {multi} with more than one CDR3, {drawn} trees")


if __name__ == "__main__":
    main()

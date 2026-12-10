#!/usr/bin/env python3
import csv, json, math, argparse, sys, os, re
from html import escape as html_escape
from collections import defaultdict, Counter
from datetime import datetime

# repertoire_metrics.py sits next to this script in the pipeline bin/ directory,
# which is on PATH but not necessarily on PYTHONPATH.
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from repertoire_metrics import abundance_metrics
from cdr3_boundary_qc import summarise as summarise_boundaries, write_summary_tsv, write_distribution_tsv
from rarefaction import (BASES as RF_BASES, cdr3_abundances, cluster_abundances, summarise as summarise_depth,
                         curve as rarefaction_curve, write_tsv as write_rarefaction_tsv)
from sequence_accounting import (CUTADAPT_SUFFIX, TRANSLATION_SUFFIX, account, shown_rows,
                                 parse_cdr3_summary, parse_cutadapt_log, parse_translation_log, percentage,
                                 sample_name, write_tsv as write_accounting_tsv)

# ─────────────────────────────────────────────────────────────────────────────
# 0. I/O & ARGUMENT PARSING
# ─────────────────────────────────────────────────────────────────────────────
def read_any_csv(path):
    """Read CSV or TSV and return list of dicts."""
    if not os.path.exists(path):
        return []
    ext = os.path.splitext(path)[1].lower()
    sep = '\t' if ext in ['.tsv', '.summary', '.tab'] else ','
    with open(path, newline='', encoding='utf-8') as f:
        # Check first line for separator if ambiguous
        first_line = f.readline()
        f.seek(0)
        if ext == '.csv' and '\t' in first_line and ',' not in first_line:
            sep = '\t'
        return list(csv.DictReader(f, delimiter=sep))

def read_and_merge(paths):
    """Read multiple CSVs/TSVs and concatenate them, injecting Sample name if missing."""
    merged = []
    if not paths:
        return merged
    for p in paths:
        data = read_any_csv(p)
        if not data: continue
        
        # Derive sample name from filename if "Sample" or "sample" column is missing
        sample_name = os.path.basename(p).split('.')[0].replace('_clusters', '').replace('_cdr3', '')
        for row in data:
            if 'Sample' not in row and 'sample' not in row:
                row['Sample'] = sample_name
            # Standardize case for Sample column
            if 'sample' in row and 'Sample' not in row:
                row['Sample'] = row['sample']
        merged.extend(data)
    return merged

parser = argparse.ArgumentParser(description="Nanorepertoire Technical Report Generator")
parser.add_argument("--clustercounts", nargs="*", help="One or more cluster summary CSVs")
parser.add_argument("--cdrcounts", nargs="*", help="One or more CDR3 count CSVs")
parser.add_argument("--cdrhists", nargs="*", help="One or more CDR3 size histogram CSVs")
parser.add_argument("--clusterbig", nargs="*", help="One or more large cluster detail CSVs")
parser.add_argument("--fastaseq", nargs="*", help="One or more unique CDR3 sequence CSVs/FASTAs")
parser.add_argument("--cutadapt-logs", nargs="*", default=[],
                    help="Per-sample Cutadapt reports (<sample>.cutadapt.log)")
parser.add_argument("--translation-logs", nargs="*", default=[],
                    help="Per-sample translation logs (<sample>_AA_translated.fasta.log)")
parser.add_argument("--cdr3-summaries", nargs="*", default=[],
                    help="Per-sample nanoCDR-X summaries (<sample>_cdr3_summary.tsv)")
parser.add_argument("--cdr3-sequences", nargs="*", default=[],
                    help="Per-sample CDR3 of every sequence (<sample>_cdr3_sequences.tsv, bin/cluster_cdr3.py)")
parser.add_argument("--cdr3-families", nargs="*", default=[],
                    help="Per-sample CDR3 families (<sample>_cdr3_families.tsv, bin/cdr3_families.py)")
parser.add_argument("--output", default="nanorepertoire_report.html", help="Output HTML file path")
parser.add_argument("--identity-threshold", type=float, default=90.0,
                    help="CD-HIT sequence identity threshold used for clustering, as a percentage "
                         "(default: 90.0)")
parser.add_argument("--word-size", type=int, default=5,
                    help="CD-HIT word size (-n) used for clustering (default: 5)")
parser.add_argument("--family-identity", type=float, default=0.8,
                    help="Identity used for the CDR3 families, as a fraction (default: 0.8)")
parser.add_argument("--family-min-length", type=int, default=8,
                    help="CDR3s shorter than this were linked only to identical CDR3s (default: 8)")

args = parser.parse_args()

print("Reading and merging data...")
clustercounts = read_and_merge(args.clustercounts)
cdrcounts     = read_and_merge(args.cdrcounts)
cdrhists      = read_and_merge(args.cdrhists)
clusterbig    = read_and_merge(args.clusterbig)
fastaseq      = read_and_merge(args.fastaseq)
output_html   = args.output

# Clustering parameters, reported verbatim in the text of the report so that the
# document always describes the analysis that was actually run.
identity_threshold = args.identity_threshold
word_size          = args.word_size
identity_pct       = f"{identity_threshold:g}%"

# ─────────────────────────────────────────────────────────────────────────────
# 1. DATA PREPARATION
# ─────────────────────────────────────────────────────────────────────────────
def to_int(v, default=0):
    try: return int(float(v))
    except: return default

def to_float(v, default=0.0):
    try: return float(v)
    except: return default

AA_STANDARD = set("ACDEFGHIKLMNPQRSTVWY")

# expansion holds summary stats per sample: total, small, medium, large, etc.
expansion = {}

# If clustercounts is missing, we try to derive it from clusterbig
if not clustercounts and clusterbig:
    print("Deriving cluster summaries from cluster detail data...")
    temp_stats = defaultdict(lambda: {"total": 0, "of5": 0, "of100": 0, "of1000": 0})
    for r in clusterbig:
        s = r.get("Sample", "Unknown")
        count = to_int(r.get("Count", r.get("count", 0)))
        temp_stats[s]["total"] += 1
        if count >= 5:    temp_stats[s]["of5"] += 1
        if count >= 100:  temp_stats[s]["of100"] += 1
        if count >= 1000: temp_stats[s]["of1000"] += 1
    
    for s, st in temp_stats.items():
        # Populate expansion for charts
        expansion[s] = {
            "total":     st["total"],
            "large":     st["of1000"],
            "medium":    st["of100"] - st["of1000"],
            "small":     st["of5"]   - st["of100"],
            "singleton": st["total"] - st["of5"],
            "of5": st["of5"], "of100": st["of100"], "of1000": st["of1000"]
        }
        # Also populate clustercounts for global stats
        clustercounts.append({
            "Sample": s,
            "Clusters": st["total"],
            "Clusters_of_5": st["of5"],
            "Clusters_of_100": st["of100"],
            "Clusters_of_1000": st["of1000"]
        })
else:
    for r in clustercounts:
        s = r["Sample"]
        total   = to_int(r.get("Clusters", 0))
        of5     = to_int(r.get("Clusters_of_5", 0))
        of100   = to_int(r.get("Clusters_of_100", 0))
        of1000  = to_int(r.get("Clusters_of_1000", 0))
        expansion[s] = {
            "total": total,
            "large":     of1000,
            "medium":    of100  - of1000,
            "small":     of5    - of100,
            "singleton": total  - of5,
            "of5": of5, "of100": of100, "of1000": of1000
        }

samples = list(expansion.keys())
if not samples:
    samples = sorted(list(set([r.get("Sample", r.get("sample", "Unknown")) for r in clusterbig + cdrcounts + cdrhists + fastaseq])))

# CDR3 analysis per sample
cdr3_by_sample = defaultdict(list)
for r in fastaseq:
    if r.get("unique") != "unique":
        continue
    cdr3 = r.get("CDR3", "").strip()
    if cdr3 and cdr3 != "NA":
        cdr3_by_sample[r.get("Sample", r.get("sample", "Unknown"))].append(cdr3)

all_cdr3_lens = [len(c) for s in cdr3_by_sample.values() for c in s]
mean_len   = sum(all_cdr3_lens) / len(all_cdr3_lens) if all_cdr3_lens else 0
var_len    = sum((x - mean_len)**2 for x in all_cdr3_lens) / len(all_cdr3_lens) if all_cdr3_lens else 0
sd_len     = math.sqrt(var_len)
median_len = sorted(all_cdr3_lens)[len(all_cdr3_lens)//2] if all_cdr3_lens else 0

# Number of clusters with a CDR3: fastaSeq.csv has one row per cluster, named after its
# representative, with the CDR3 of its most abundant sequence, or "NA" when none has one.
reps_with_cdr3 = sum(
    1 for r in fastaseq if (r.get("CDR3") or "").strip() not in ("", "NA")
)
total_clusters = sum(to_int(r["Clusters"]) for r in clustercounts)
# Distinct CDR3 sequences over all samples: a CDR3 found in several samples is counted once.
# Summing the per-sample counts of cdrcounts.csv would count it once per sample.
total_cdr3     = len({c for v in cdr3_by_sample.values() for c in v})

# Shannon diversity (on CDR3 length distribution)
def shannon(lens):
    c = Counter(lens)
    total = sum(c.values())
    return -sum((v/total)*math.log(v/total + 1e-12) for v in c.values()) if total > 0 else 0

# Amino acid frequency per sample
AA_ORDER = list("ACDEFGHIKLMNPQRSTVWY")
aa_freq_by_sample = {}
for s, cdr3s in cdr3_by_sample.items():
    all_aa = [aa for cdr3 in cdr3s for aa in cdr3.upper() if aa in AA_STANDARD]
    total = len(all_aa)
    aa_freq_by_sample[s] = {
        aa: (all_aa.count(aa)/total*100 if total > 0 else 0) for aa in AA_ORDER
    }

# Cluster sizes per sample, the input of every clonal abundance metric
counts_by_sample = defaultdict(list)
for r in clusterbig:
    counts_by_sample[r.get("Sample", "Unknown")].append(to_int(r.get("Count", r.get("count", 0))))

# Sequence accounting: how many sequences of each sample reach every step, and
# where the others were lost. Built only when the per-sample logs are given.
cutadapt_by_sample = {sample_name(p, CUTADAPT_SUFFIX): parse_cutadapt_log(p) for p in args.cutadapt_logs}
translation_by_sample = {sample_name(p, TRANSLATION_SUFFIX): parse_translation_log(p) for p in args.translation_logs}
cdr3_summary_by_sample = {}
for p in args.cdr3_summaries:
    cdr3_summary_by_sample.update(parse_cdr3_summary(p))
accounting, accounting_warnings = {}, {}
if cutadapt_by_sample or translation_by_sample or cdr3_summary_by_sample:
    accounting_samples = sorted(set(cutadapt_by_sample) | set(translation_by_sample)
                                | set(cdr3_summary_by_sample) | set(counts_by_sample))
    for s in accounting_samples:
        accounting[s], accounting_warnings[s] = account(
            cutadapt_by_sample.get(s), translation_by_sample.get(s),
            counts_by_sample.get(s), cdr3_summary_by_sample.get(s))

# Translation used by the run, recognised from the translation logs: only the IgBLAST log
# counts the reads without a V gene (bin/igblast_translate.py).
if any(c.get("no_v_gene") is not None for c in translation_by_sample.values()):
    translation_methods = (
        "The VHH region of each merged read was translated with <strong>IgBLAST</strong> 1.22.0 (Ye et al. 2013), "
        "aligned on either strand to the IMGT germline genes of the alpaca (IGHV, IGHD and IGHJ of IMGT/GENE-DB). "
        "Reads with a productive rearrangement (V and J genes in the same frame, no stop codon) were kept, as the "
        "translation of the aligned region without alignment gaps, cut after the first framework 4. Translations "
        "with an undetermined residue, shorter than 70 or longer than 150 residues, or running on after a complete "
        "framework 4 were discarded. The germline genes are used only to translate: the CDR3 is annotated without them.")
else:
    translation_methods = (
        "The VHH region of each merged read was translated from a start motif (MAQ, QVQ, EVQ, VQL or LQL) to the TVSS end "
        "motif that follows the framework-4 tryptophan (WG.G), or to the end of the first framework 4 when its TVSS differs "
        "by one residue, on either strand; reads without exact motifs were searched "
        "again with anchors that tolerate one substitution, confirmed by residues conserved in the IMGT alpaca germline. "
        "Regions out of frame, with a stop codon or an undetermined residue, shorter than 70 residues (primer "
        "dimers and VHH fragments; a complete VHH is longer than 100 residues), longer than 150 residues (two VHH joined) "
        "or running on after a complete framework 4 were discarded.")

# CDR3 families of each sample (bin/cdr3_families.py)
FAMILIES_SUFFIX = "_cdr3_families.tsv"
families_by_sample = {}
for p in args.cdr3_families:
    with open(p, newline="") as handle:
        families_by_sample[sample_name(p, FAMILIES_SUFFIX)] = list(csv.DictReader(handle, delimiter="\t"))
family_identity = f"{args.family_identity * 100:g}%"
family_min_length = args.family_min_length

# Diversity metrics table
div_metrics = []
for r in clustercounts:
    s = r["Sample"]
    n_cdr3 = next((to_int(x["Unique_CDR3s"]) for x in cdrcounts if x["Sample"] == s), 0)
    lens   = [len(c) for c in cdr3_by_sample.get(s, [])]
    H_len  = round(shannon(lens), 3)
    of5    = to_int(r["Clusters_of_5"])
    total  = to_int(r["Clusters"])
    of1000 = to_int(r["Clusters_of_1000"])
    pct_exp   = round(of5/total*100, 1) if total > 0 else 0
    pct_large = round(of1000/total*100, 2) if total > 0 else 0
    row = {
        "Sample": s, "Unique_CDR3s": n_cdr3, "Total_Clusters": total,
        # Entropy of the CDR3 *length* distribution: a measure of how evenly the
        # paratope lengths are spread, not of repertoire diversity.
        "Shannon_len": H_len, "Pct_expanded": pct_exp, "Pct_large": pct_large
    }
    # Clonal abundance metrics, computed on the cluster sizes of the sample.
    row.update(abundance_metrics(counts_by_sample.get(s, [])))
    row["Total_Clusters"] = total or row["Clusters"]
    div_metrics.append(row)

# Sequencing depth: rarefaction and extrapolation of each sample on two units, the CDR3 of
# each sequence and the CD-HIT clusters (see bin/rarefaction.py).
SEQUENCES_SUFFIX = "_cdr3_sequences.tsv"
cdr3_tables = {}
for p in args.cdr3_sequences:
    with open(p, newline="") as handle:
        cdr3_tables[sample_name(p, SEQUENCES_SUFFIX)] = list(csv.DictReader(handle, delimiter="\t"))
rf_abundance = {
    "cdr3": {s: list(c.values()) for s, c in cdr3_abundances(cdr3_tables).items()},
    "cluster": cluster_abundances(clusterbig),
}
rf_samples, rf_common_depth, rf_summary = {}, {}, {}
for basis, _, _ in RF_BASES:
    rf_samples[basis] = [s for s in samples if sum(rf_abundance[basis].get(s, [])) > 0]
    rf_common_depth[basis] = min((sum(rf_abundance[basis][s]) for s in rf_samples[basis]), default=None)
    for s in rf_samples[basis]:
        summary = summarise_depth(rf_abundance[basis][s], rf_common_depth[basis])
        if basis == "cdr3":
            # sequences of the sample on which nanoCDR-X found no CDR3, from the CDR3 summary
            cs = cdr3_summary_by_sample.get(s, {})
            if cs.get("sequences") is not None and cs.get("sequences_with_cdr3") is not None:
                summary["without_cdr3"] = cs["sequences"] - cs["sequences_with_cdr3"]
        rf_summary[(s, basis)] = summary
rf_any = any(rf_samples.values())


def fmt_metric(value, digits=3, suffix=""):
    """Render a metric, or NA when it is not defined for this sample."""
    if value is None:
        return '<span class="na">NA</span>'
    if isinstance(value, int):
        return f"{value:,}{suffix}"
    return f"{value:.{digits}f}{suffix}"

# CDR3 histogram data per sample
hist_by_sample = defaultdict(lambda: defaultdict(int))
for r in cdrhists:
    hist_by_sample[r["Sample"]][to_int(r["Size"])] = to_int(r["Count"])

# ─────────────────────────────────────────────────────────────────────────────
# 2. BUILD PLOTLY TRACES AS JSON
# ─────────────────────────────────────────────────────────────────────────────

# ── Colour roles ──────────────────────────────────────────────────────────
# Colours are not written into the traces. Each trace carries its role in
# `meta` (a sample, a step of an ordered scale, a sequential scale) and the page
# paints it from the colour tokens of the light or dark theme (NR.paint below),
# so that a sample keeps the same colour in every figure and in both themes.
SAMPLE_INDEX = {s: i for i, s in enumerate(samples)}
N_SAMPLES = len(samples)


def sample_role(s, mark):
    return {"role": "sample", "i": SAMPLE_INDEX.get(s, 0), "n": N_SAMPLES, "mark": mark}


def colour_slot(s):
    """CSS slot of a sample: one hue per sample up to eight, then one hue for all."""
    return SAMPLE_INDEX.get(s, 0) + 1 if N_SAMPLES <= 8 else 1


# ── Fig 1: Cluster stacked bar ─────────────────────────────────────────────
fig1_traces = []
size_classes = [("singleton", "1–4 members"),
                ("small", "5–99 members"),
                ("medium", "100–999 members"),
                ("large", "≥1000 members")]
for k, (key, label) in enumerate(size_classes):
    fig1_traces.append({
        "x": samples,
        "y": [expansion[s][key] for s in samples],
        "name": label,
        "type": "bar",
        "meta": {"role": "ordinal", "k": k},
        "hovertemplate": "<b>%{x}</b><br>" + label + ": %{y:,} clusters<extra></extra>"
    })
fig1_layout = {
    "barmode": "stack",
    "bargap": 0.45,
    "xaxis": {"title": {"text": "Sample"}},
    "yaxis": {"title": {"text": "Number of Clusters"}, "tickformat": ",d"},
    "legend": {"title": {"text": "Size class"}, "traceorder": "normal"},
}

# ── Fig 2: Cluster count grouped bar (log scale) ───────────────────────────
thresholds = [
    ("Clusters",       "Total"),
    ("Clusters_of_5",  "≥5"),
    ("Clusters_of_100","≥100"),
    ("Clusters_of_1000","≥1000")
]
fig2_traces = []
cc_map = {r["Sample"]: r for r in clustercounts}
for k, (col, label) in enumerate(thresholds):
    fig2_traces.append({
        "x": samples,
        "y": [to_int(cc_map[s][col]) for s in samples],
        "name": label,
        "type": "bar",
        "meta": {"role": "ordinal", "k": k},
        "hovertemplate": "<b>%{x}</b><br>" + label + ": %{y:,} clusters<extra></extra>"
    })
fig2_layout = {
    "barmode": "group",
    "bargap": 0.3,
    "xaxis": {"title": {"text": "Sample"}},
    "yaxis": {"title": {"text": "Count (log scale)"}, "type": "log", "dtick": 1, "tickformat": ",d"},
    "legend": {"title": {"text": "Threshold"}, "traceorder": "normal"},
}

# ── Fig 3: CDR3 length violin ──────────────────────────────────────────────
fig3_traces = []
for s in samples:
    lens = [len(c) for c in cdr3_by_sample.get(s, []) if 1 <= len(c) <= 40]
    fig3_traces.append({
        "type": "violin",
        "y": lens,
        "name": s,
        "box": {"visible": True},
        "meanline": {"visible": True},
        "points": "outliers",
        "spanmode": "hard",
        "meta": sample_role(s, "violin"),
        "hovertemplate": f"<b>{s}</b><br>CDR3 Length: %{{y}} AA<extra></extra>"
    })
fig3_layout = {
    "yaxis": {"title": {"text": "CDR3 Length (AA)"}, "range": [0, 42]},
    "xaxis": {"title": {"text": "Sample"}},
    "violingap": 0.25,
    "showlegend": False,
}

# ── Fig 4: CDR3 length frequency area chart ───────────────────────────────
fig4_traces = []
for s in samples:
    sizes  = list(range(0, 46))
    counts = [hist_by_sample[s].get(sz, 0) for sz in sizes]
    fig4_traces.append({
        "x": sizes, "y": counts,
        "name": s,
        "type": "scatter", "mode": "lines",
        "fill": "tozeroy",
        "meta": sample_role(s, "area"),
        "hovertemplate": f"{s}: %{{y:,}}<extra></extra>"
    })
fig4_layout = {
    "xaxis": {"title": {"text": "CDR3 Length (AA)"}, "range": [0, 45], "dtick": 5},
    "yaxis": {"title": {"text": "Unique CDR3s"}, "tickformat": ",d"},
    "hovermode": "x unified",
    "legend": {"title": {"text": "Sample"}},
}

# ── Fig 5: Unique CDR3s bar ────────────────────────────────────────────────
cdr_map = {r["Sample"]: to_int(r["Unique_CDR3s"]) for r in cdrcounts}
fig5_traces = [{
    "x": samples,
    "y": [cdr_map.get(s, 0) for s in samples],
    "type": "bar",
    "meta": {"role": "samplebars", "idx": [SAMPLE_INDEX[s] for s in samples], "n": N_SAMPLES},
    "text": [f"{cdr_map.get(s,0):,}" for s in samples],
    "textposition": "outside",
    "cliponaxis": False,
    "hovertemplate": "<b>%{x}</b><br>Unique CDR3s: %{y:,}<extra></extra>"
}]
fig5_layout = {
    "bargap": 0.45,
    "xaxis": {"title": {"text": "Sample"}},
    "yaxis": {"title": {"text": "Unique CDR3s"}, "tickformat": ",d"},
    "showlegend": False,
}

# ── Fig 6: AA heatmap ─────────────────────────────────────────────────────
z_matrix = [[aa_freq_by_sample.get(s, {}).get(aa, 0) for aa in AA_ORDER] for s in samples]
fig6_traces = [{
    "type": "heatmap",
    "z": z_matrix,
    "x": AA_ORDER,
    "y": samples,
    "xgap": 2, "ygap": 2,
    "meta": {"role": "sequential"},
    "hovertemplate": "<b>%{y}</b><br>%{x}: %{z:.2f}%<extra></extra>",
    "colorbar": {"title": {"text": "Freq (%)"}, "thickness": 12}
}]
fig6_layout = {
    "xaxis": {"title": {"text": "Amino Acid"}, "showgrid": False, "showline": False, "ticks": ""},
    "yaxis": {"title": {"text": "Sample"}, "showgrid": False, "showline": False, "ticks": "",
              "autorange": "reversed"},
    "showlegend": False,
}

# ── Fig 7: AA grouped bar ─────────────────────────────────────────────────
fig7_traces = []
for s in samples:
    freq = aa_freq_by_sample.get(s, {})
    fig7_traces.append({
        "x": AA_ORDER,
        "y": [round(freq.get(aa, 0), 2) for aa in AA_ORDER],
        "name": s,
        "type": "bar",
        "meta": sample_role(s, "bar"),
        "hovertemplate": f"<b>{s}</b><br>%{{x}}: %{{y:.2f}}%<extra></extra>"
    })
fig7_layout = {
    "barmode": "group",
    "bargap": 0.25, "bargroupgap": 0.06,
    "xaxis": {"title": {"text": "Amino Acid"}},
    "yaxis": {"title": {"text": "Frequency (%)"}},
    "legend": {"title": {"text": "Sample"}},
}

# ── Fig 8: Diversity bubble chart ─────────────────────────────────────────
# Samples for which the abundance metrics are defined (at least two clusters
# holding at least one sequence).
fig8_metrics = [m for m in div_metrics
                if m["Shannon_abundance"] is not None and m["Clonality"] is not None]
fig8_x = [m["Shannon_abundance"] for m in fig8_metrics]
fig8_max = max([m["Unique_CDR3s"] for m in fig8_metrics] + [1])
if fig8_x:
    pad = max((max(fig8_x) - min(fig8_x)) * 0.25, 0.3)
    fig8_xrange = [min(fig8_x) - pad, max(fig8_x) + pad]
else:
    fig8_xrange = None
fig8_traces = [{
    "x": fig8_x,
    "y": [m["Clonality"] for m in fig8_metrics],
    "mode": "markers+text",
    "type": "scatter",
    "text": [m["Sample"] for m in fig8_metrics],
    "textposition": "top center",
    "cliponaxis": False,
    "marker": {
        "size": [max(m["Unique_CDR3s"], 1) for m in fig8_metrics],
        "sizemode": "area",
        "sizeref": 2.0 * fig8_max / (40 ** 2),
        "sizemin": 8,
    },
    "meta": {"role": "single"},
    "customdata": [[m["Unique_CDR3s"], m["Sample"], m["Clusters_per_1k_seqs"] or 0,
                    m["Top1_pct"] or 0] for m in fig8_metrics],
    "hovertemplate": (
        "<b>%{customdata[1]}</b><br>"
        "Shannon H' (abundance): %{x:.3f}<br>"
        "Clonality: %{y:.3f}<br>"
        "Clusters per 1k sequences: %{customdata[2]:.2f}<br>"
        "Largest clone: %{customdata[3]:.2f}% of sequences<br>"
        "Unique CDR3s: %{customdata[0]:,}<extra></extra>"
    )
}]
fig8_layout = {
    "xaxis": {"title": {"text": "Shannon Diversity Index (clone abundances)"}},
    "yaxis": {"title": {"text": "Clonality (1 − Pielou evenness)"}, "range": [-0.12, 1.08]},
    "showlegend": False,
}
if fig8_xrange:
    fig8_layout["xaxis"]["range"] = fig8_xrange

# ── Fig 9: Identity to representative histogram (intra-clonal homogeneity) ─
# One value per *cluster*, not per sequence: Identity is the mean identity of
# the non-representative members of that cluster. Singleton clusters carry NA
# (no member to compare with the representative) and are excluded here rather
# than being coerced to 0, which would create a spurious peak at the origin.
def parse_identity(value):
    """Return the mean identity of a cluster, or None when it is not defined."""
    if value is None:
        return None
    value = str(value).strip()
    if value in ("", "NA", "NaN", "nan", "None"):
        return None
    try:
        return float(value)
    except ValueError:
        return None

ident_by_sample = defaultdict(list)
for r in clusterbig:
    val = parse_identity(r.get("Identity"))
    if val is not None:
        ident_by_sample[r["Sample"]].append(val)

n_informative = sum(len(v) for v in ident_by_sample.values())

# The same bins for every sample, so that the overlaid histograms line up.
identity_bin = max((100.0 - identity_threshold) / 40.0, 0.05)
fig9_traces = []
for s in samples:
    vals = ident_by_sample.get(s, [])
    fig9_traces.append({
        "x": vals,
        "type": "histogram",
        "name": f"{s} (n = {len(vals):,})",
        "xbins": {"start": identity_threshold, "end": 100.0 + identity_bin, "size": identity_bin},
        "meta": sample_role(s, "hist"),
        "hovertemplate": f"<b>{s}</b><br>Mean identity: %{{x}}%<br>Clusters: %{{y:,}}<extra></extra>"
    })
fig9_layout = {
    "barmode": "overlay",
    "xaxis": {"title": {"text": "Mean % Identity of Members to Representative"},
              "range": [identity_threshold - 1, 100.5]},
    "yaxis": {"title": {"text": "Number of Clusters"}, "tickformat": ",d"},
    "legend": {"title": {"text": "Sample"}},
}

# ── Fig 11: CDR3 boundary QC ──────────────────────────────────────────────
# Compares the CDR3 called by nanoCDR-X with the motif-based definition
# (start after the YYC anchor, end before the WGQ anchor). This measures the
# annotation, it does not change it. One panel per terminus, one colour per sample.
boundary_qc = summarise_boundaries(
    (r.get("Sample", r.get("sample", "Unknown")), r.get("CDR3"), r.get("sequence"))
    for r in fastaseq
)
# One bar per offset from -3 to 3 and grouped bars beyond: a large repertoire has over a hundred
# distinct offsets, and one category each made every bar narrower than a pixel. The exact offsets
# are written to cdr3_boundary_offsets.tsv.
offset_bins = [("<= -10", None, -10), ("-9 to -4", -9, -4), ("-3", -3, -3), ("-2", -2, -2),
               ("-1", -1, -1), ("0", 0, 0), ("1", 1, 1), ("2", 2, 2), ("3", 3, 3),
               ("4 to 9", 4, 9), (">= 10", 10, None)]
offset_labels = [label for label, _, _ in offset_bins]


def binned_offsets(dist):
    """Sequences in each offset bin, from a {offset: sequences} distribution."""
    return [sum(n for off, n in dist.items()
                if (low is None or off >= low) and (high is None or off <= high))
            for _, low, high in offset_bins]


fig11_traces = []
for s in samples:
    qc = boundary_qc.get(s)
    if not qc or not qc["compared"]:
        continue
    for terminus, dist, xaxis in (("N", qc["n_offset_distribution"], "x"),
                                  ("C", qc["c_offset_distribution"], "x2")):
        total = sum(dist.values()) or 1
        fig11_traces.append({
            "x": offset_labels,
            "y": [100.0 * n / total for n in binned_offsets(dist)],
            "name": s,
            "legendgroup": s,
            "showlegend": terminus == "N",
            "xaxis": xaxis, "yaxis": "y",
            "type": "bar",
            "meta": sample_role(s, "bar"),
            "hovertemplate": (f"<b>{s}</b><br>{terminus}-terminal offset: %{{x}} residues"
                              "<br>%{y:.2f}% of compared sequences<extra></extra>")
        })
fig11_axis = {"type": "category", "categoryorder": "array", "categoryarray": offset_labels}
fig11_layout = {
    "barmode": "group",
    "bargap": 0.3,
    "xaxis":  dict(fig11_axis, domain=[0, 0.47], title={"text": "N-terminal offset (residues)"}),
    "xaxis2": dict(fig11_axis, domain=[0.53, 1], anchor="y", title={"text": "C-terminal offset (residues)"}),
    "yaxis": {"title": {"text": "% of compared sequences (log scale)"}, "type": "log", "dtick": 1},
    "legend": {"title": {"text": "Sample"}},
}

boundary_rows = ""
for s in samples:
    qc = boundary_qc.get(s)
    if not qc:
        continue
    conc = qc["exact_concordance_pct"]
    boundary_rows += (
        f"<tr><td><strong>{s}</strong></td>"
        f"<td>{qc['compared']:,} / {qc['sequences']:,}</td>"
        f"<td>{'NA' if conc is None else f'{conc:.2f}%'}</td>"
        f"<td>{fmt_metric(qc['median_n_offset'], 1)}</td>"
        f"<td>{fmt_metric(qc['median_c_offset'], 1)}</td>"
        f"<td>{fmt_metric(qc['median_called_length'], 1)}</td>"
        f"<td>{fmt_metric(qc['median_reference_length'], 1)}</td></tr>"
    )
boundary_table = f"""
<div class="table-wrap">
<table class="metrics-table">
  <thead><tr>
    <th>Sample</th><th>Sequences compared</th><th>Exact agreement</th>
    <th>Median N-terminal offset</th><th>Median C-terminal offset</th>
    <th>Median called length</th><th>Median reference length</th>
  </tr></thead>
  <tbody>{boundary_rows}</tbody>
</table>
</div>"""

# ── Fig 10: Top-10 clusters per sample, one small panel per sample ─────────
top10_by_sample = defaultdict(list)
for r in clusterbig:
    top10_by_sample[r["Sample"]].append((to_int(r.get("Count",0)), r.get("Representative","?")))


def top10_panel(desc, title):
    """The ten largest clusters of each sample, as one small ranked list per sample."""
    cards = ""
    for s in samples:
        top = sorted(top10_by_sample[s], reverse=True)[:10]
        if not top:
            continue
        clustered = sum(counts_by_sample.get(s, [])) or 1
        largest = top[0][0] or 1
        rows = ""
        for rank, (cnt, rep) in enumerate(top, 1):
            rows += (
                f'<li><span class="t10-rank">{rank}</span>'
                f'<span class="t10-id" title="Representative {html_escape(str(rep))}">{html_escape(str(rep))}</span>'
                f'<span class="t10-bar"><span style="width:{100.0 * cnt / largest:.1f}%"></span></span>'
                f'<span class="t10-val">{cnt:,}</span>'
                f'<span class="t10-pct">{100.0 * cnt / clustered:.1f}%</span></li>'
            )
        cards += (
            f'<div class="t10-card" style="--c:var(--series-{colour_slot(s)})">'
            f'<div class="t10-head"><span class="swatch"></span>{html_escape(s)}</div>'
            f'<div class="t10-cols"><span>#</span><span>Representative</span><span></span>'
            f'<span>Members</span><span>Share</span></div>'
            f'<ol>{rows}</ol></div>'
        )
    return f"""
<figure class="chart-card">
  <figcaption class="chart-head"><h3>{title}</h3><p>{desc}
  Share is the fraction of the clustered sequences of the sample held by the cluster.</p></figcaption>
  <div class="t10-grid">{cards}</div>
</figure>
"""

# ── Fig 12 and 13: Rarefaction and extrapolation, CDR3 of each sequence and clusters ──
def rarefaction_figure(basis, unit):
    traces, ymax = [], 0
    for s in rf_samples[basis]:
        observed, extrapolated = rarefaction_curve(rf_abundance[basis][s])
        ymax = max(ymax, extrapolated[-1][1])
        traces.append({
            "x": [d for d, _ in observed], "y": [round(v, 1) for _, v in observed],
            "name": s, "legendgroup": s, "type": "scatter", "mode": "lines",
            "meta": sample_role(s, "line"),
            "hovertemplate": f"<b>{s}</b><br>%{{x:,}} sequences: %{{y:,.0f}} distinct {unit}<extra></extra>"
        })
        traces.append({
            "x": [d for d, _ in extrapolated], "y": [round(v, 1) for _, v in extrapolated],
            "name": s, "legendgroup": s, "showlegend": False, "type": "scatter", "mode": "lines",
            "meta": sample_role(s, "dash"),
            "hovertemplate": f"<b>{s}</b> (extrapolated)<br>%{{x:,}} sequences: %{{y:,.0f}} distinct {unit}<extra></extra>"
        })
        traces.append({
            "x": [observed[-1][0]], "y": [round(observed[-1][1], 1)],
            "name": s, "legendgroup": s, "showlegend": False, "type": "scatter", "mode": "markers",
            "meta": sample_role(s, "dot"),
            "hovertemplate": f"<b>{s}</b>: sequenced depth<br>%{{x:,}} sequences, %{{y:,}} distinct {unit}<extra></extra>"
        })
    depth = rf_common_depth[basis]
    if depth:
        traces.append({
            "x": [depth, depth], "y": [0, ymax],
            "name": "Common depth", "showlegend": False, "type": "scatter", "mode": "lines",
            "meta": {"role": "guide"},
            "hovertemplate": f"Common depth: {depth:,} sequences<extra></extra>"
        })
    layout = {
        "xaxis": {"title": {"text": "Sequences drawn"}, "tickformat": ",d", "rangemode": "tozero"},
        "yaxis": {"title": {"text": f"Distinct {unit}"}, "tickformat": ",d", "rangemode": "tozero"},
        "hovermode": "closest",
        "legend": {"title": {"text": "Sample"}},
    }
    return traces, layout


fig12_traces, fig12_layout = rarefaction_figure("cdr3", "CDR3s")
fig13_traces, fig13_layout = rarefaction_figure("cluster", "clusters")

# Beyond eight samples every sample has the same colour, so a legend would not tell
# them apart: the samples are then named in the tooltips and in the tables.
if N_SAMPLES > 8:
    for lay in (fig4_layout, fig7_layout, fig9_layout, fig11_layout, fig12_layout, fig13_layout):
        lay["showlegend"] = False
    fig5_traces[0]["textposition"] = "none"

# ─────────────────────────────────────────────────────────────────────────────
# 3. HELPER: JSON‐serialize a figure pair
# ─────────────────────────────────────────────────────────────────────────────
# Height of each plot in pixels; the heatmap grows with the number of samples.
FIG_HEIGHT = {"fig1": 400, "fig2": 400, "fig3": 400, "fig4": 380, "fig5": 400,
              "fig6": max(240, 110 + 38 * N_SAMPLES), "fig7": 380, "fig8": 420,
              "fig9": 420, "fig11": 380, "fig12": 460, "fig13": 460}


def make_fig(fig_id, traces, layout, desc="", title=""):
    head = (f'<figcaption class="chart-head"><h3>{title}</h3><p>{desc}</p></figcaption>'
            if title else "")
    return f"""
<figure class="chart-card">
  {head}
  <div class="chart-body" id="{fig_id}" style="height:{FIG_HEIGHT.get(fig_id, 420)}px"></div>
</figure>
<script>
  Plotly.newPlot('{fig_id}', ...NR.prepare('{fig_id}', {json.dumps(traces)}, {json.dumps(layout)}, {json.dumps(title or fig_id)}));
</script>
"""

# ─────────────────────────────────────────────────────────────────────────────
# 4. METRICS TABLE
# ─────────────────────────────────────────────────────────────────────────────
table_rows = ""
for m in div_metrics:
    table_rows += (
        f"<tr><td><strong>{m['Sample']}</strong></td>"
        f"<td>{m['Unique_CDR3s']:,}</td>"
        f"<td>{m['Total_Clusters']:,}</td>"
        f"<td>{m['Total_sequences']:,}</td>"
        f"<td>{fmt_metric(m['Clusters_per_1k_seqs'], 2)}</td>"
        f"<td>{fmt_metric(m['Shannon_abundance'])}</td>"
        f"<td>{fmt_metric(m['Clonality'])}</td>"
        f"<td>{fmt_metric(m['Simpson'])}</td>"
        f"<td>{fmt_metric(m['Gini'])}</td>"
        f"<td>{fmt_metric(m['D50'])}</td>"
        f"<td>{fmt_metric(m['Top1_pct'], 2, '%')}</td>"
        f"<td>{fmt_metric(m['Top10_pct'], 2, '%')}</td>"
        f"<td>{m['Shannon_len']:.3f}</td>"
        f"<td>{m['Pct_expanded']}%</td>"
        f"<td>{m['Pct_large']:.2f}%</td></tr>"
    )

metrics_table = f"""
<div class="table-wrap">
<table class="metrics-table">
  <thead><tr>
    <th>Sample</th><th>Unique CDR3s</th><th>Clusters</th><th>Clustered sequences</th>
    <th title="Number of clusters per 1000 clustered sequences: richness normalised for sequencing depth">Clusters / 1k seqs</th>
    <th title="Shannon index computed on clone abundances">Shannon H' (abundance)</th>
    <th title="1 - Pielou evenness of the clone abundances">Clonality</th>
    <th title="Gini-Simpson index, 1 - sum(p²)">Simpson</th>
    <th title="Gini coefficient of the cluster size distribution">Gini</th>
    <th title="Smallest number of clones covering 50% of the sequences">D50</th>
    <th title="Share of the sequences carried by the largest clone">Top1</th>
    <th title="Share of the sequences carried by the ten largest clones">Top10</th>
    <th title="Shannon entropy of the CDR3 length distribution: evenness of lengths, not repertoire diversity">CDR3 length evenness (H')</th>
    <th>% Expanded (≥5)</th><th>% Large (≥1000)</th>
  </tr></thead>
  <tbody>{table_rows}</tbody>
</table>
</div>"""

# Sequencing depth table, one row per sample.
def fmt_count(value):
    return f"{round(value):,}" if value is not None else '<span class="na">NA</span>'


rf_rows = ""
for s in samples:
    for basis, label, unit in RF_BASES:
        r = rf_summary.get((s, basis))
        if r is None:
            continue
        gain = (f' <span class="acc-pct">(+{r["gain_at_double_pct"]:.0f}%)</span>'
                if r["gain_at_double_pct"] is not None else "")
        rf_rows += (
            f"<tr><td><strong>{s}</strong></td>"
            f"<td>{label}</td>"
            f"<td>{r['sequences']:,}</td>"
            f"<td>{r['distinct']:,} {unit}</td>"
            f"<td>{r['coverage_pct']:.1f}%</td>"
            f"<td>{r['new_per_1000']:.1f}</td>"
            f"<td>{fmt_count(r['expected_at_double'])}{gain}</td>"
            f"<td>{fmt_count(r['distinct_at_common_depth'])} at {r['common_depth']:,}</td></tr>"
        )
rf_table = f"""
<div class="table-wrap">
<table class="metrics-table">
  <thead><tr>
    <th>Sample</th><th>Unit</th><th>Sequences</th><th>Distinct</th>
    <th title="Estimated probability that one more sequence belongs to a CDR3 or cluster already seen">Sample coverage</th>
    <th title="Distinct CDR3s or clusters expected among 1000 more sequences than the sequenced depth">New per 1000 more sequences</th>
    <th title="Extrapolated number of distinct CDR3s or clusters at twice the sequenced depth, and the gain over the observed number">Expected distinct at twice the depth</th>
    <th title="Expected number of distinct CDR3s or clusters at the depth of the shallowest sample, for the same unit">Distinct at the common depth</th>
  </tr></thead>
  <tbody>{rf_rows}</tbody>
</table>
</div>""" if rf_any else (
    '<p class="section-intro">The rarefaction could not be computed: no sample has clustered sequences.</p>')

# CDR3 families: one row per sample, then the largest families of each sample
families_section = ""
if families_by_sample:
    fam_rows, top_rows = "", ""
    for s in sorted(families_by_sample):
        fams = families_by_sample[s]
        seqs = sum(to_int(f["sequences"]) for f in fams)
        multi = [f for f in fams if to_int(f["cdr3s"]) > 1]
        in_multi = sum(to_int(f["sequences"]) for f in multi)
        summary = cdr3_summary_by_sample.get(s, {})
        own, same = summary.get("sequences_with_cdr3"), summary.get("sequences_with_cluster_cdr3")
        same_pct = f"{100 * same / own:.1f}%" if own and same is not None else '<span class="na">NA</span>'
        top = fams[0] if fams else None
        fam_rows += (
            f"<tr><td><strong>{html_escape(s)}</strong></td>"
            f"<td>{sum(to_int(f['cdr3s']) for f in fams):,}</td>"
            f"<td>{len(fams):,}</td><td>{len(multi):,}</td>"
            f"<td>{100 * in_multi / seqs if seqs else 0:.1f}%</td>"
            f"<td>{to_float(top['percent']) if top else 0:.1f}%</td>"
            f"<td>{same_pct}</td></tr>")
        for f in fams[:5]:
            top_rows += (
                f"<tr><td>{html_escape(s)}</td><td>{html_escape(f['family'])}</td>"
                f"<td><code>{html_escape(f['top_cdr3'])}</code></td><td>{to_int(f['length'])}</td>"
                f"<td>{to_int(f['cdr3s']):,}</td><td>{to_int(f['sequences']):,}</td>"
                f"<td>{to_float(f['percent']):.2f}%</td></tr>")
    families_section = f"""
  <div id="families" class="section-header" style="margin-top:34px">
    <h2 style="font-size:1.15em">CDR3 families</h2>
  </div>
  <div class="section-intro">
    CD-HIT groups whole VHH sequences, so variants of one CDR3 can fall into several clusters when the rest of the
    VHH differs. Here the CDR3s themselves are grouped, each sequence with its own CDR3: two CDR3s of the same length
    are linked when at least {family_identity} of their positions are identical, and a family is a connected group of
    linked CDR3s (single linkage), the usual definition of a clonal family when no germline genes are used. CDR3s
    shorter than {family_min_length} residues are linked only to identical CDR3s. The last column is the share of the
    sequences with a CDR3 whose own CDR3 is the one reported for their cluster. The families of each sample, their
    members and trees of the largest families are in <code>cdr3_families/</code>.
  </div>
  <div class="table-wrap">
  <table class="metrics-table">
    <thead><tr>
      <th>Sample</th><th>Distinct CDR3s</th><th>Families</th><th>Families with more than one CDR3</th>
      <th>Sequences in those families</th><th>Largest family</th>
      <th title="Sequences whose own CDR3 is the CDR3 reported for their cluster, among the sequences with a CDR3">Sequences with the CDR3 of their cluster</th>
    </tr></thead>
    <tbody>{fam_rows}</tbody>
  </table>
  </div>
  <div class="table-wrap">
  <table class="metrics-table">
    <thead><tr>
      <th>Sample</th><th>Family</th><th>Most frequent CDR3</th><th>Length</th><th>Distinct CDR3s</th>
      <th>Sequences</th><th>Share of the sequences with a CDR3</th>
    </tr></thead>
    <tbody>{top_rows}</tbody>
  </table>
  </div>"""

# Sequence accounting table: one column per sample, steps in bold, the losses
# between two steps indented below them.
accounting_section = ""
if accounting:
    acc_samples = sorted(accounting)
    acc_rows = ""
    for key, description, unit, kind in shown_rows(accounting):
        if key == "read_pairs":
            acc_rows += f'<tr class="acc-block"><td colspan="{len(acc_samples) + 1}">Reads</td></tr>'
        if key == "clusters":
            acc_rows += (f'<tr class="acc-block"><td colspan="{len(acc_samples) + 1}">'
                         f'Clusters</td></tr>')
        cells = ""
        for s in acc_samples:
            value = accounting[s].get(key)
            if value is None:
                cells += '<td><span class="na">NA</span></td>'
            elif kind == "step":
                pct = percentage(accounting[s], key)
                cells += f"<td><strong>{value:,}</strong>" + (f" <span class=\"acc-pct\">({pct:.1f}%)</span>" if pct is not None else "") + "</td>"
            else:
                cells += f"<td>{value:,}</td>"
        label = {"step": f"<strong>{description}</strong>",
                 "loss": f"− {description}",
                 "note": description}[kind]
        acc_rows += f'<tr class="acc-{kind}"><td>{label} <span class="acc-unit">{unit}</span></td>{cells}</tr>'
    warning_items = "".join(f"<li><strong>{s}</strong>: {w}</li>"
                            for s in acc_samples for w in accounting_warnings[s])
    acc_warnings = (f'<div class="acc-warning"><strong>Counts that do not chain:</strong><ul>{warning_items}</ul></div>'
                    if warning_items else "")
    accounting_section = f"""
<div id="accounting" class="section">
  <div class="section-header">
    <h2>Sequence accounting</h2>
  </div>
  <div class="section-intro">
    How many sequences of each sample reach every step of the pipeline, and where the others were lost.
    Rows in bold are the steps; the rows below a step, marked with −, are the sequences lost before the next one,
    with the reason. The upper block counts reads: read pairs until FLASH merges each pair into one read, then
    reads and translated sequences. The lower block counts <strong>clusters</strong>: each cluster reports the CDR3
    of its most abundant sequence, so these numbers are not comparable with the upper block. Percentages are relative to the first row of each block. NA means that the
    count could not be read. The same counts are written to <code>sequence_accounting.tsv</code> next to this report.
  </div>
  {acc_warnings}
  <div class="table-wrap">
  <table class="metrics-table accounting-table">
    <thead><tr><th>Step</th>{"".join(f"<th>{s}</th>" for s in acc_samples)}</tr></thead>
    <tbody>{acc_rows}</tbody>
  </table>
  </div>
</div>"""

# ─────────────────────────────────────────────────────────────────────────────
# 5. CSS
# ─────────────────────────────────────────────────────────────────────────────
CSS = """
:root{
  color-scheme:light;
  --page:#f4f4f1; --surface-1:#fcfcfb; --surface-2:#f0efec;
  --text-primary:#0b0b0b; --text-secondary:#52514e; --text-muted:#6f6e69;
  --grid:#e1e0d9; --axis:#c3c2b7; --border:rgba(11,11,11,.10); --border-strong:rgba(11,11,11,.18);
  --accent:#2a78d6; --critical:#d03b3b; --critical-wash:rgba(208,59,59,.08);
  --series-1:#2a78d6; --series-2:#eb6834; --series-3:#1baf7a; --series-4:#eda100;
  --series-5:#e87ba4; --series-6:#008300; --series-7:#4a3aa7; --series-8:#e34948;
  --ordinal-1:#86b6ef; --ordinal-2:#3987e5; --ordinal-3:#1c5cab; --ordinal-4:#0d366b;
  --seq-1:#cde2fb; --seq-2:#86b6ef; --seq-3:#3987e5; --seq-4:#1c5cab; --seq-5:#0d366b;
  --font:system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;
  --mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
}
@media (prefers-color-scheme:dark){
  :root:where(:not([data-theme="light"])){
    color-scheme:dark;
    --page:#0d0d0d; --surface-1:#1a1a19; --surface-2:#242422;
    --text-primary:#ffffff; --text-secondary:#c3c2b7; --text-muted:#9a9890;
    --grid:#2c2c2a; --axis:#46463f; --border:rgba(255,255,255,.10); --border-strong:rgba(255,255,255,.20);
    --accent:#3987e5; --critical:#e66767; --critical-wash:rgba(230,103,103,.10);
    --series-1:#3987e5; --series-2:#d95926; --series-3:#199e70; --series-4:#c98500;
    --series-5:#d55181; --series-6:#008300; --series-7:#9085e9; --series-8:#e66767;
    --ordinal-1:#184f95; --ordinal-2:#2a78d6; --ordinal-3:#6da7ec; --ordinal-4:#b7d3f6;
    --seq-1:#1f2a3a; --seq-2:#184f95; --seq-3:#2a78d6; --seq-4:#6da7ec; --seq-5:#cde2fb;
  }
}
:root[data-theme="dark"]{
  color-scheme:dark;
  --page:#0d0d0d; --surface-1:#1a1a19; --surface-2:#242422;
  --text-primary:#ffffff; --text-secondary:#c3c2b7; --text-muted:#9a9890;
  --grid:#2c2c2a; --axis:#46463f; --border:rgba(255,255,255,.10); --border-strong:rgba(255,255,255,.20);
  --accent:#3987e5; --critical:#e66767; --critical-wash:rgba(230,103,103,.10);
  --series-1:#3987e5; --series-2:#d95926; --series-3:#199e70; --series-4:#c98500;
  --series-5:#d55181; --series-6:#008300; --series-7:#9085e9; --series-8:#e66767;
  --ordinal-1:#184f95; --ordinal-2:#2a78d6; --ordinal-3:#6da7ec; --ordinal-4:#b7d3f6;
  --seq-1:#1f2a3a; --seq-2:#184f95; --seq-3:#2a78d6; --seq-4:#6da7ec; --seq-5:#cde2fb;
}

*{box-sizing:border-box;margin:0;padding:0}
html{scroll-behavior:smooth;scroll-padding-top:64px}
body{font-family:var(--font);background:var(--page);color:var(--text-primary);font-size:15px;line-height:1.55;-webkit-font-smoothing:antialiased}
strong{font-weight:600}
code{font-family:var(--mono);font-size:.88em;background:var(--surface-2);padding:1px 5px;border-radius:4px}
a{color:var(--accent)}

/* Header */
.report-header{background:var(--surface-1);border-bottom:1px solid var(--border)}
.header-inner{max-width:1240px;margin:0 auto;padding:36px 32px 26px}
.header-top{display:flex;align-items:flex-start;justify-content:space-between;gap:24px}
.report-header h1{font-size:2rem;font-weight:650;letter-spacing:-.02em;line-height:1.15}
.report-header .subtitle{color:var(--text-secondary);margin-top:6px;font-size:1rem}
.run-meta{display:flex;flex-wrap:wrap;gap:12px 40px;margin-top:22px;padding-top:18px;border-top:1px solid var(--border)}
.run-meta dt{font-size:.72rem;text-transform:uppercase;letter-spacing:.07em;color:var(--text-muted);font-weight:600}
.run-meta dd{font-size:.92rem;color:var(--text-primary);margin-top:2px}
.theme-toggle{font:inherit;font-size:.82rem;color:var(--text-secondary);background:var(--surface-2);border:1px solid var(--border);
  border-radius:8px;padding:6px 12px;cursor:pointer;white-space:nowrap}
.theme-toggle:hover{color:var(--text-primary);border-color:var(--border-strong)}

/* Navigation */
.nav-bar{position:sticky;top:0;z-index:100;background:color-mix(in srgb,var(--surface-1) 92%,transparent);
  backdrop-filter:saturate(1.4) blur(8px);border-bottom:1px solid var(--border)}
.nav-inner{max-width:1240px;margin:0 auto;padding:0 20px;display:flex;overflow-x:auto;scrollbar-width:none}
.nav-bar a{color:var(--text-secondary);text-decoration:none;padding:13px 12px 11px;font-size:.86rem;font-weight:500;
  white-space:nowrap;border-bottom:2px solid transparent;display:inline-flex;align-items:center;gap:7px}
.nav-bar a:hover{color:var(--text-primary)}
.nav-bar a.active{color:var(--text-primary);border-bottom-color:var(--accent)}
.nav-num{font-size:.72rem;font-weight:650;color:var(--text-muted);border:1px solid var(--border-strong);border-radius:5px;
  min-width:20px;height:20px;display:inline-flex;align-items:center;justify-content:center}
.nav-bar a.active .nav-num{color:var(--accent);border-color:var(--accent)}

/* Layout */
.container{max-width:1240px;margin:0 auto;padding:36px 32px 24px}
.section{margin-bottom:56px}
.section-header{display:flex;align-items:center;gap:12px;margin-bottom:14px}
.section-number{font-size:.8rem;font-weight:650;color:var(--accent);border:1.5px solid var(--accent);border-radius:7px;
  width:28px;height:28px;display:flex;align-items:center;justify-content:center;flex-shrink:0}
.section-header h2{font-size:1.4rem;font-weight:650;letter-spacing:-.01em}
.section-intro{color:var(--text-secondary);font-size:.95rem;line-height:1.65;max-width:92ch;margin-bottom:22px}
.section-intro cite{display:block;margin-top:8px;font-style:normal;font-size:.82rem;color:var(--text-muted)}
.grid-2{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:20px}

/* Summary tiles */
.kpi-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:14px}
.kpi-card{background:var(--surface-1);border:1px solid var(--border);border-radius:12px;padding:18px 18px 16px}
.kpi-label{font-size:.74rem;text-transform:uppercase;letter-spacing:.06em;color:var(--text-muted);font-weight:600}
.kpi-value{font-size:2rem;font-weight:650;letter-spacing:-.02em;line-height:1.1;margin-top:8px}
.kpi-sub{font-size:.8rem;color:var(--text-secondary);margin-top:6px;line-height:1.4}

/* Figures */
.chart-card{background:var(--surface-1);border:1px solid var(--border);border-radius:12px;margin:0 0 20px;overflow:hidden;break-inside:avoid}
.chart-head{padding:16px 20px 4px}
.chart-head h3{font-size:1rem;font-weight:600}
.chart-head p{font-size:.86rem;color:var(--text-secondary);margin-top:4px;line-height:1.5;max-width:110ch}
.chart-body{padding:4px 8px 8px}

/* Top-10 panels */
.t10-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(320px,1fr));gap:12px;padding:12px 20px 20px}
.t10-card{border:1px solid var(--border);border-radius:10px;padding:12px 14px;background:var(--surface-1)}
.t10-head{font-weight:600;font-size:.92rem;display:flex;align-items:center;gap:8px;margin-bottom:8px}
.swatch{width:10px;height:10px;border-radius:3px;background:var(--c)}
.t10-cols,.t10-card li{display:grid;grid-template-columns:22px minmax(64px,1fr) 1.4fr 68px 52px;gap:8px;align-items:center}
.t10-cols{font-size:.7rem;text-transform:uppercase;letter-spacing:.05em;color:var(--text-muted);padding-bottom:4px;border-bottom:1px solid var(--border)}
.t10-cols span:nth-child(n+4){text-align:right}
.t10-card ol{list-style:none}
.t10-card li{font-size:.84rem;padding:4px 0;border-bottom:1px solid var(--border)}
.t10-card li:last-child{border-bottom:none}
.t10-rank{color:var(--text-muted);font-variant-numeric:tabular-nums}
.t10-id{font-family:var(--mono);font-size:.8rem;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.t10-bar{height:8px;background:var(--surface-2);border-radius:4px;overflow:hidden}
.t10-bar span{display:block;height:100%;background:var(--c);border-radius:0 4px 4px 0}
.t10-val,.t10-pct{text-align:right;font-variant-numeric:tabular-nums}
.t10-pct{color:var(--text-secondary)}

/* Tables */
.table-wrap{overflow-x:auto;background:var(--surface-1);border:1px solid var(--border);border-radius:12px;margin-bottom:20px}
.metrics-table{width:100%;border-collapse:collapse;font-size:.86rem;font-variant-numeric:tabular-nums}
.metrics-table th{text-align:right;font-weight:600;font-size:.74rem;text-transform:uppercase;letter-spacing:.04em;
  color:var(--text-muted);padding:11px 11px;border-bottom:1px solid var(--border-strong);background:var(--surface-1);vertical-align:bottom}
.metrics-table td{text-align:right;padding:9px 11px;border-bottom:1px solid var(--border);white-space:nowrap}
.metrics-table th:first-child,.metrics-table td:first-child{text-align:left;position:sticky;left:0;background:var(--surface-1)}
.metrics-table tbody tr:last-child td{border-bottom:none}
.metrics-table tbody tr:hover td{background:var(--surface-2)}
.na{color:var(--text-muted)}

.accounting-table tr.acc-block td{background:var(--surface-2);font-weight:600;color:var(--text-secondary);font-size:.74rem;
  text-transform:uppercase;letter-spacing:.06em;padding-top:8px;padding-bottom:8px}
.accounting-table tr.acc-loss td,.accounting-table tr.acc-note td{color:var(--text-secondary);font-size:.92em}
.accounting-table tr.acc-loss td:first-child,.accounting-table tr.acc-note td:first-child{padding-left:32px}
.accounting-table td:first-child{white-space:normal;min-width:300px}
.acc-unit{color:var(--text-muted);font-size:.85em;font-weight:400}
.acc-pct{color:var(--text-muted);font-size:.9em}
.acc-warning{display:flex;gap:12px;background:var(--critical-wash);border:1px solid var(--critical);border-radius:10px;
  padding:12px 16px;font-size:.9rem;margin-bottom:16px}
.acc-warning::before{content:"!";flex-shrink:0;width:20px;height:20px;border-radius:50%;background:var(--critical);color:#fff;
  font-weight:700;font-size:.8rem;display:flex;align-items:center;justify-content:center;margin-top:1px}
.acc-warning ul{margin:6px 0 0 18px}

/* Methods */
.methods-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:20px;align-items:start}
.methods-card{background:var(--surface-1);border:1px solid var(--border);border-radius:12px;padding:20px 22px}
.methods-card h3{font-size:1rem;font-weight:600;margin-bottom:10px}
.methods-card p{color:var(--text-secondary);font-size:.9rem;line-height:1.65;margin-bottom:8px}
.methods-card ul{padding-left:18px;color:var(--text-secondary);font-size:.9rem;line-height:1.75}
.ref-list{list-style:none;padding-left:0!important}
.ref-list li{padding:4px 0;border-bottom:1px solid var(--border)}
.ref-list li:last-child{border-bottom:none}

.footer{max-width:1240px;margin:0 auto;padding:22px 32px 40px;color:var(--text-muted);font-size:.8rem;border-top:1px solid var(--border)}

@media (max-width:900px){
  .header-inner,.container{padding-left:16px;padding-right:16px}
  .grid-2,.methods-grid{grid-template-columns:1fr}
  .t10-grid{padding:10px 12px 14px}
  .report-header h1{font-size:1.6rem}
}
@media print{
  .nav-bar,.theme-toggle{display:none}
  body{background:#fff}
  .chart-card,.kpi-card,.methods-card,.table-wrap{border-color:#ccc}
  .section{break-inside:auto}
}
"""

# Plotly.js is embedded in the page when the plotly package is installed (it ships the
# library), so that the report opens without a network connection; otherwise it is
# loaded from the Plotly CDN as before.
try:
    from plotly.offline import get_plotlyjs
    _plotly_js = get_plotlyjs()
    _plotly_version = re.search(r"plotly\.js v([0-9.]+)", _plotly_js[:600])
    PLOTLY_VERSION = _plotly_version.group(1) if _plotly_version else "embedded"
    PLOTLY_TAG = f"<script>{_plotly_js}</script>"
except ImportError:
    PLOTLY_VERSION = "2.27.0"
    PLOTLY_TAG = '<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>'

# Figure theme: reads the colour tokens of the page, paints every trace by its role and
# repaints all figures when the light or dark theme changes.
NR_JS = """
window.NR = (function () {
  var specs = {};
  var root = document.documentElement;
  function tok(name) { return getComputedStyle(root).getPropertyValue(name).trim(); }
  function palette() {
    var range = function (n, prefix) { var out = []; for (var i = 1; i <= n; i++) out.push(tok(prefix + i)); return out; };
    return {
      series: range(8, '--series-'), ordinal: range(4, '--ordinal-'), seq: range(5, '--seq-'),
      surface: tok('--surface-1'), ink: tok('--text-primary'), ink2: tok('--text-secondary'),
      muted: tok('--text-muted'), grid: tok('--grid'), axis: tok('--axis'), border: tok('--border-strong')
    };
  }
  function rgba(hex, a) {
    var h = hex.replace('#', '');
    if (h.length === 3) h = h.split('').map(function (c) { return c + c; }).join('');
    var v = parseInt(h, 16);
    return 'rgba(' + ((v >> 16) & 255) + ',' + ((v >> 8) & 255) + ',' + (v & 255) + ',' + a + ')';
  }
  function slot(p, i, n) { return n <= 8 ? p.series[i % 8] : p.series[0]; }
  function clone(x) { return JSON.parse(JSON.stringify(x)); }
  function paint(traces, p) {
    return traces.map(function (t0) {
      var t = clone(t0), m = t.meta || {}, c;
      if (m.role === 'sample') {
        c = slot(p, m.i, m.n);
        if (m.mark === 'bar') t.marker = {color: c, line: {color: p.surface, width: 1}};
        if (m.mark === 'hist') t.marker = {color: rgba(c, m.n <= 8 ? 0.5 : 0.2), line: {color: c, width: 1}};
        if (m.mark === 'area') {
          if (m.n <= 8) { t.line = {color: c, width: 2}; t.fillcolor = rgba(c, 0.10); }
          else { t.line = {color: rgba(c, 0.6), width: 1.5}; t.fillcolor = rgba(c, 0.03); }
        }
        if (m.mark === 'line') t.line = {color: m.n <= 8 ? c : rgba(c, 0.6), width: m.n <= 8 ? 2 : 1.5};
        if (m.mark === 'dash') t.line = {color: m.n <= 8 ? c : rgba(c, 0.6), width: m.n <= 8 ? 2 : 1.5, dash: 'dot'};
        if (m.mark === 'dot') t.marker = {color: c, size: m.n <= 8 ? 8 : 6, line: {color: p.surface, width: 1.5}};
        if (m.mark === 'violin') { t.line = {color: c, width: 1.5}; t.fillcolor = rgba(c, 0.28); t.marker = {color: c, size: 3}; }
      } else if (m.role === 'samplebars') {
        t.marker = {color: m.idx.map(function (i) { return slot(p, i, m.n); }), line: {color: p.surface, width: 1}};
        t.textfont = {color: p.ink2, size: 12};
      } else if (m.role === 'ordinal') {
        t.marker = {color: p.ordinal[m.k], line: {color: p.surface, width: 1.5}};
      } else if (m.role === 'sequential') {
        t.colorscale = p.seq.map(function (col, i) { return [i / (p.seq.length - 1), col]; });
        var cb = t.colorbar || {};
        cb.outlinewidth = 0; cb.tickfont = {color: p.muted, size: 11};
        cb.title = Object.assign({}, cb.title, {font: {color: p.ink2, size: 12}});
        t.colorbar = cb;
      } else if (m.role === 'guide') {
        t.line = {color: p.muted, width: 1, dash: 'dash'};
      } else if (m.role === 'single') {
        t.marker = Object.assign({}, t.marker, {color: rgba(p.series[0], 0.7), line: {color: p.surface, width: 2}});
        t.textfont = {color: p.ink, size: 12};
      }
      return t;
    });
  }
  function axis(p, a) {
    a = a || {};
    var out = Object.assign({
      gridcolor: p.grid, linecolor: p.axis, showline: true, zeroline: false, ticks: 'outside',
      tickcolor: p.axis, ticklen: 4, tickfont: {color: p.muted, size: 11}, automargin: true
    }, a);
    out.title = Object.assign({font: {color: p.ink2, size: 12}, standoff: 10}, a.title);
    return out;
  }
  function layout(spec, p) {
    var l = clone(spec);
    Object.keys(l).forEach(function (k) { if (/^[xy]axis[0-9]*$/.test(k)) l[k] = axis(p, l[k]); });
    if (!l.xaxis) l.xaxis = axis(p, {});
    if (!l.yaxis) l.yaxis = axis(p, {});
    var legend = Object.assign({orientation: 'h', x: 0, xanchor: 'left', y: 1.02, yanchor: 'bottom',
      bgcolor: 'rgba(0,0,0,0)', font: {color: p.ink2, size: 12}}, spec.legend || {});
    legend.title = Object.assign({font: {color: p.muted, size: 12}}, (spec.legend || {}).title);
    return Object.assign(l, {
      paper_bgcolor: p.surface, plot_bgcolor: p.surface,
      font: {family: getComputedStyle(document.body).fontFamily, color: p.ink2, size: 12},
      margin: Object.assign({t: spec.showlegend === false ? 14 : 44, r: 18, b: 50, l: 60}, spec.margin || {}),
      legend: legend,
      hoverlabel: {bgcolor: p.surface, bordercolor: p.border, font: {color: p.ink, size: 12}}
    });
  }
  function config(name) {
    return {
      responsive: true, displaylogo: false, displayModeBar: 'hover',
      modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d', 'toggleSpikelines',
                               'hoverClosestCartesian', 'hoverCompareCartesian'],
      toImageButtonOptions: {format: 'svg', filename: String(name).replace(/[^A-Za-z0-9]+/g, '_').toLowerCase()}
    };
  }
  function prepare(id, traces, spec, name) {
    specs[id] = {traces: traces, spec: spec, name: name};
    var p = palette();
    return [paint(traces, p), layout(spec, p), config(name)];
  }
  function repaint() {
    var p = palette();
    Object.keys(specs).forEach(function (id) {
      var s = specs[id];
      Plotly.react(id, paint(s.traces, p), layout(s.spec, p), config(s.name));
    });
  }
  var LABELS = {auto: 'Theme: auto', light: 'Theme: light', dark: 'Theme: dark'};
  function readPref() { try { return localStorage.getItem('nr-theme') || 'auto'; } catch (e) { return 'auto'; } }
  function setTheme(pref, persist) {
    if (pref === 'auto') root.removeAttribute('data-theme'); else root.setAttribute('data-theme', pref);
    if (persist) { try { localStorage.setItem('nr-theme', pref); } catch (e) {} }
    var b = document.getElementById('theme-toggle');
    if (b) b.textContent = LABELS[pref];
    if (Object.keys(specs).length) repaint();
  }
  setTheme(readPref(), false);
  document.addEventListener('DOMContentLoaded', function () {
    var b = document.getElementById('theme-toggle');
    if (b) {
      b.textContent = LABELS[readPref()];
      b.addEventListener('click', function () {
        var order = ['auto', 'light', 'dark'];
        setTheme(order[(order.indexOf(readPref()) + 1) % 3], true);
      });
    }
    if (window.matchMedia) {
      var mq = window.matchMedia('(prefers-color-scheme: dark)');
      var onChange = function () { if (readPref() === 'auto') repaint(); };
      if (mq.addEventListener) mq.addEventListener('change', onChange); else if (mq.addListener) mq.addListener(onChange);
    }
    // Highlight, in the navigation bar, the section being read.
    var links = Array.prototype.slice.call(document.querySelectorAll('.nav-bar a'));
    if ('IntersectionObserver' in window && links.length) {
      var byId = {};
      links.forEach(function (a) { byId[a.getAttribute('href').slice(1)] = a; });
      var obs = new IntersectionObserver(function (entries) {
        entries.forEach(function (e) {
          if (e.isIntersecting && byId[e.target.id]) {
            links.forEach(function (a) { a.classList.remove('active'); });
            byId[e.target.id].classList.add('active');
          }
        });
      }, {rootMargin: '-45% 0px -50% 0px'});
      Object.keys(byId).forEach(function (id) { var el = document.getElementById(id); if (el) obs.observe(el); });
    }
  });
  return {prepare: prepare, repaint: repaint, setTheme: setTheme};
})();
"""

# ─────────────────────────────────────────────────────────────────────────────
# 6. ASSEMBLE HTML
# ─────────────────────────────────────────────────────────────────────────────
now = datetime.now().strftime("%B %d, %Y")

sample_list = ", ".join(html_escape(s) for s in samples) if len(samples) <= 6 else f"{len(samples)} samples"

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width,initial-scale=1.0">
  <title>Nanobody Repertoire Report</title>
  {PLOTLY_TAG}
<style>{CSS}</style>
<script>{NR_JS}</script>
</head>
<body>

<!-- HEADER ─────────────────────────────────────────── -->
<header class="report-header">
  <div class="header-inner">
    <div class="header-top">
      <div>
        <h1>Nanorepertoire</h1>
        <p class="subtitle">Nanobody Repertoire Analysis (VHH Sequencing · Clonotype &amp; CDR3 Analysis Report)</p>
      </div>
      <button class="theme-toggle" id="theme-toggle" type="button">Theme: auto</button>
    </div>
    <dl class="run-meta">
      <div><dt>Report generated</dt><dd>{now}</dd></div>
      <div><dt>Samples</dt><dd>{sample_list}</dd></div>
      <div><dt>Clustering</dt><dd>CD-HIT, {identity_pct} identity, word size {word_size}</dd></div>
    </dl>
  </div>
</header>

<!-- NAVIGATION ─────────────────────────────────────── -->
<nav class="nav-bar"><div class="nav-inner">
  <a href="#summary">Summary</a>
  {'<a href="#accounting">Sequence accounting</a>' if accounting else ''}
  <a href="#clusters"><span class="nav-num">1</span>Clonal Clusters</a>
  <a href="#cdr3"><span class="nav-num">2</span>CDR3 Diversity</a>
  <a href="#aminoacids"><span class="nav-num">3</span>Amino Acids</a>
  <a href="#clonality"><span class="nav-num">4</span>Clonality</a>
  <a href="#methods"><span class="nav-num">5</span>Methods</a>
</div></nav>

<div class="container">

<!-- SECTION 0: KPI CARDS ══════════════════════════════════════════════════ -->
<div id="summary" class="section">
  <div class="section-header">
    <h2>Summary</h2>
  </div>
  <div class="kpi-grid">
    <div class="kpi-card">
      <div class="kpi-label">Clusters with a CDR3</div>
      <div class="kpi-value">{reps_with_cdr3:,}</div>
      <div class="kpi-sub">CDR3 of their most abundant sequence, all samples</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Total Clusters (CD-HIT)</div>
      <div class="kpi-value">{total_clusters:,}</div>
      <div class="kpi-sub">{identity_pct} identity threshold</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Distinct CDR3 sequences</div>
      <div class="kpi-value">{total_cdr3:,}</div>
      <div class="kpi-sub">All samples, each CDR3 counted once</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Mean CDR3 Length</div>
      <div class="kpi-value">{mean_len:.1f} AA</div>
      <div class="kpi-sub">SD: {sd_len:.1f} · Median: {median_len} · distinct CDR3s of each sample</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Samples Analysed</div>
      <div class="kpi-value">{len(samples)}</div>
      <div class="kpi-sub">Libraries in this report</div>
    </div>
  </div>
</div>

{accounting_section}

<!-- ══════════════════════════════════════════════════
     SECTION 1: CLONAL CLUSTERS
══════════════════════════════════════════════════ -->
<div id="clusters" class="section">
  <div class="section-header">
    <div class="section-number">1</div>
    <h2>Clonal Cluster Analysis</h2>
  </div>
  <div class="section-intro">
    Amino acid sequences were clustered using <strong>CD-HIT</strong> at {identity_pct} identity; Deschaght et al. (2017) clustered nanobody sequences in the same way, at 90% identity.
    The size of a cluster is the number of sequences assigned to it, and clusters are grouped into four size classes: 1 to 4, 5 to 99, 100 to 999 and at least 1000 members.
    A large cluster can arise from several causes that this report cannot tell apart: clonal expansion of B cells in the animal, enrichment during a selection step
    such as phage display panning, differences in transcript abundance between cells, PCR amplification bias, and repeated sequencing of the same molecule,
    since reads are not deduplicated. Which cause prevails depends on the type of sample, and the size of a cluster does not measure binding affinity.
    <br><cite>Deschaght et al. 2017. Front. Immunol. doi:10.3389/fimmu.2017.00420 · Li &amp; Godzik 2006 (CD-HIT). Bioinformatics. doi:10.1093/bioinformatics/btl158</cite>
  </div>

  {metrics_table}

  <div class="grid-2">
  {make_fig("fig1", fig1_traces, fig1_layout,
    "Clusters of each sample split into four size classes: 1 to 4, 5 to 99, 100 to 999 and at least 1000 members. "
    "The height of the bars grows with sequencing depth, so compare the proportions between samples rather than the counts.",
    "Cluster Size Classes")}
    {make_fig("fig2", fig2_traces, fig2_layout,
      "Cluster counts at four size thresholds (log scale). Reveals the hierarchical repertoire structure from singletons to dominant clones.",
      "Cluster Abundance at Size Thresholds")}
  </div>
  {top10_panel(
      "The 10 most abundant clusters per sample. Their size counts sequences, not binding affinity, and can come from any of the causes listed above; "
      "their representatives are a starting list for expression and binding tests.",
      "Top-10 Largest Clonotypes per Sample")}
</div>

<!-- ══════════════════════════════════════════════════
     SECTION 2: CDR3 DIVERSITY
══════════════════════════════════════════════════ -->
<div id="cdr3" class="section">
  <div class="section-header">
    <div class="section-number">2</div>
    <h2>CDR3 Diversity Analysis</h2>
  </div>
  <div class="section-intro">
    The <strong>CDR3</strong> (Complementarity-Determining Region 3) is one of the three hypervariable loops that contribute to the antigen-binding surface of a VHH.
    In 90 antigen-bound crystal structures, nanobody CDR3s were on average longer than those of conventional VH domains (15.2 against 12.1 residues)
    and more diverse in sequence and in structure (Mitchell &amp; Colwell 2018). Those lengths follow the loop definition of that study,
    so they are not directly comparable with the CDR3 lengths called in this report.
    <br><cite>Mitchell &amp; Colwell 2018. Proteins. doi:10.1002/prot.25497</cite>
  </div>
  <div class="grid-2">
    {make_fig("fig5", fig5_traces, fig5_layout,
      "Number of distinct CDR3 sequences per sample, among the CDR3s of the clusters: a CDR3 carried by several "
      "clusters of the sample is counted once. Like every raw count it grows with sequencing depth, so samples "
      "sequenced at different depths are compared with the clusters per 1000 sequences of section 1.",
      "Unique CDR3 Sequences per Sample")}
    {make_fig("fig3", fig3_traces, fig3_layout,
      "Violin plot of CDR3 length distribution per sample. Box shows IQR; line shows median. "
      "Each distinct CDR3 of a sample counts once, whatever the size of its cluster.",
      "CDR3 Length Distribution (Violin)")}
  </div>
  {make_fig("fig4", fig4_traces, fig4_layout,
    "Area chart of CDR3 length frequency per sample, counting each distinct CDR3 of a sample once, whatever the size of its cluster.",
    "CDR3 Length Frequency Profile")}

  <div id="depth" class="section-header" style="margin-top:34px">
    <h2 style="font-size:1.15em">Sequencing depth and rarefaction</h2>
  </div>
  <div class="section-intro">
    Has each sample been sequenced deeply enough to see its repertoire, and can samples sequenced at different depths
    be compared? The question is asked on two units. <strong>CDR3 of each sequence</strong>: every sequence counts with
    the CDR3 found on its own amino-acid sequence, so the abundance of a CDR3 is the number of sequences that carry it;
    this is the clonotype defined on the CDR3, the unit of most repertoire studies; sequences without a CDR3 are left
    out. <strong>CD-HIT clusters</strong>: the whole VHH grouped at the clustering identity, the unit of the rest of
    this report; the abundance of a cluster is its number of sequences. The two answers differ: variants of a CDR3
    within a cluster count as separate CDR3s in the first and as one cluster in the second, so the CDR3 curve is
    higher and saturates later. The rarefaction curve gives, for any number of sequences drawn at random from a sample,
    the expected number of distinct CDR3s or clusters, computed exactly from these abundances (Hurlbert 1971); its
    dotted part extrapolates the curve to twice the sequenced depth (Chao et al. 2014), beyond which the extrapolation
    is not reliable. A curve still rising at the sequenced depth means that more sequencing would find more. The sample
    coverage is the estimated probability that one more sequence belongs to a CDR3 or cluster already seen (Chao &amp;
    Jost 2012): a coverage close to 100% on a curve that still rises means that the abundant ones have been seen and
    those still missing are rare. CDR3s and clusters seen only once include sequencing errors as well as rare clones,
    which this report cannot tell apart, so the extrapolation can overstate what is still to be found; they are kept,
    because the extrapolation and the coverage are computed from them. The same numbers are written to
    <code>cdr3_rarefaction.tsv</code> next to this report.
    <br><cite>Hurlbert 1971. Ecology. doi:10.2307/1934145 · Chao &amp; Jost 2012. Ecology. doi:10.1890/11-1952.1 ·
    Chao et al. 2014. Ecol. Monogr. doi:10.1890/13-0133.1</cite>
  </div>
  {rf_table}
  {make_fig("fig12", fig12_traces, fig12_layout,
    "Expected number of distinct CDR3s (y) against the number of sequences with a CDR3 drawn from the sample (x), one "
    "curve per sample, counting the CDR3 of each sequence. Solid line: rarefaction up to the sequenced depth, marked "
    "by a dot; dotted line: extrapolation to twice that depth. The vertical line marks the depth of the shallowest "
    "sample, at which the last column of the table compares all samples.",
    "Rarefaction and Extrapolation: CDR3 of Each Sequence") if rf_samples["cdr3"] else ""}
  {make_fig("fig13", fig13_traces, fig13_layout,
    "Expected number of distinct CD-HIT clusters (y) against the number of clustered sequences drawn from the sample "
    "(x), one curve per sample. Solid line: rarefaction up to the sequenced depth, marked by a dot; dotted line: "
    "extrapolation to twice that depth. The vertical line marks the depth of the shallowest sample.",
    "Rarefaction and Extrapolation: CD-HIT Clusters") if rf_samples["cluster"] else ""}
  {families_section}

  <div class="section-header" style="margin-top:34px">
    <h2 style="font-size:1.15em">CDR3 annotation QC</h2>
  </div>
  <div class="section-intro">
    Every length and composition figure above depends on where the CDR3 boundaries were placed, so the calls of the
    deep-learning annotator are compared here against the IMGT definition of the CDR3 (CDR3-IMGT, Lefranc et al. 2003),
    with its two anchors located by sequence motifs: the loop starts immediately after the cysteine of the framework-3 anchor (<code>T..Y.C</code>, the <code>YYC</code>
    motif) and ends immediately before the tryptophan of the framework-4 anchor (<code>WG.G</code>, the <code>WGQ</code>
    motif; reads in which that tryptophan is substituted are anchored on the C-terminal <code>TVSS</code> motif instead).
    An offset of 0 at both ends means the two definitions agree residue for residue. A systematically <em>positive</em>
    C-terminal offset would mean the annotated CDR3 extends into framework 4, which is rich in A, T and V, and would
    inflate those residues in the composition panels. Sequences in which neither anchor can be located are not comparable
    and are counted separately. The full offset distribution is written to <code>cdr3_boundary_qc.tsv</code> and
    <code>cdr3_boundary_offsets.tsv</code> next to this report.
  </div>
  {boundary_table}
  {make_fig("fig11", fig11_traces, fig11_layout,
    "Distribution of the offsets between the called and the motif-based boundaries, per sample and per terminus, "
    "as a percentage of the sequences that could be compared. The y axis is logarithmic so that rare disagreements "
    "remain visible next to the dominant zero-offset bar. Offsets of four residues or more are grouped.",
    "CDR3 Boundary Offsets")}
</div>

<!-- ══════════════════════════════════════════════════
     SECTION 3: AMINO ACID COMPOSITION
══════════════════════════════════════════════════ -->
<div id="aminoacids" class="section">
  <div class="section-header">
    <div class="section-number">3</div>
    <h2>CDR3 Amino Acid Composition</h2>
  </div>
  <div class="section-intro">
    Frequency of each standard amino acid (AA) among the residues of the CDR3s of each sample.
    The composition depends on where the CDR3 boundaries were placed, so it is read together with the annotation QC of section 2.
    A difference between samples describes the CDR3 sequences found in them; this report does not test what causes it.
  </div>
  {make_fig("fig6", fig6_traces, fig6_layout,
    "Heatmap of amino acid frequency (% of all CDR3 residues) per sample, computed on the distinct CDR3s of the sample, "
    "each counted once whatever the size of its cluster. The colour bar gives the scale.",
    "Amino Acid Frequency Heatmap")}
  {make_fig("fig7", fig7_traces, fig7_layout,
    "Side-by-side comparison of amino acid usage per sample, computed on the same distinct CDR3s as the heatmap.",
    "Side-by-Side Amino Acid Usage")}
</div>

<!-- ══════════════════════════════════════════════════
     SECTION 4: CLONALITY & SHM
══════════════════════════════════════════════════ -->
<div id="clonality" class="section">
  <div class="section-header">
    <div class="section-number">4</div>
    <h2>Clonality &amp; Intra-clonal Homogeneity</h2>
  </div>
  <div class="section-intro">
    The mean identity of the members of a cluster to its representative is a <strong>descriptive measure of
    intra-clonal homogeneity</strong>: clusters close to 100% are internally uniform, clusters closer to the
    clustering threshold group sequences that differ more from their representative.
    <strong>This quantity is truncated by construction</strong>: CD-HIT admits a sequence into a cluster only if
    its identity to the representative is at least {identity_pct}, so no value below that threshold can be
    observed and the distribution is bounded on the left by the clustering parameter itself.
    It is therefore <em>not</em> an estimate of somatic hypermutation, and it is not equivalent to the V-gene
    mutation frequency reported by MiXCR or IMGT/V-QUEST, which is measured against an inferred germline
    reference rather than against an empirically chosen cluster member; the analogy is conceptual only.
    Sequence-level differences within a cluster may equally reflect somatic mutation, PCR and sequencing error,
    or repeated sampling of the same molecule, which this workflow does not deduplicate and therefore cannot tell apart.
    <br><cite>Li &amp; Godzik 2006 (CD-HIT). Bioinformatics. doi:10.1093/bioinformatics/btl158 · Bolotin et al. 2015 (MiXCR). Nature Methods. doi:10.1038/nmeth.3364</cite>
  </div>
  <div class="grid-2">
    {make_fig("fig9", fig9_traces, fig9_layout,
      f"Distribution of the mean identity of cluster members to their representative, one value per cluster "
      f"(n = {n_informative:,} multi-member clusters; singletons are excluded because the quantity is undefined for them). "
      f"Values are bounded below by the {identity_pct} clustering threshold, so the panel describes homogeneity within that window only.",
      "Mean Member Identity to Cluster Representative")}
    {make_fig("fig8", fig8_traces, fig8_layout,
      "Bubble chart: Shannon index of the clone abundances (x) against clonality, 1 − Pielou evenness (y); "
      "bubble size = unique CDR3 count. Samples move to the lower right as sequences are spread evenly over many "
      "clones, and to the upper left as they concentrate into a few dominant lineages. Both axes are computed on "
      "cluster sizes, so they are comparable across samples only alongside the depth-normalised richness "
      "(clusters per 1000 sequences) reported in the table above.",
      "Repertoire Diversity Landscape")}
  </div>
</div>

<!-- ══════════════════════════════════════════════════
     SECTION 5: METHODS
══════════════════════════════════════════════════ -->
<div id="methods" class="section">
  <div class="section-header">
    <div class="section-number">5</div>
    <h2>Methods Summary</h2>
  </div>
  <div class="methods-grid">

    <div class="methods-card">
      <h3>Pre-processing &amp; Translation</h3>
      <p>Paired-end FASTQ reads were adapter-trimmed with <strong>Cutadapt</strong> and merged with <strong>FLASH</strong>
      with a maximum expected overlap of 180 bp (<code>-M 180</code>, suited to 2&times;300 reads over a VHH amplicon) and
      otherwise its default settings (minimum overlap 10 bp, maximum mismatch density 0.25) and one thread, so that the reads keep their input order.
      {translation_methods}</p>
      <p>Every distinct translated sequence was annotated with <strong>nanoCDR-X</strong> (Bagordo et al. 2026),
      a deep-learning model for nanobody CDR annotation; each cluster is reported with its most abundant sequence
      and the CDR3 of that sequence.</p>
    </div>

    <div class="methods-card">
      <h3>CD-HIT Clustering</h3>
      <p>Translated amino acid sequences were clustered with <strong>CD-HIT</strong>:</p>
      <ul>
        <li>Identity threshold: {identity_threshold/100:.2f} ({identity_pct})</li>
        <li>Word size: {word_size}</li>
        <li>Global identity alignment (CD-HIT default <code>-G 1</code>); no minimum alignment coverage is imposed</li>
        <li>Each sequence joins the cluster of its most similar representative (<code>-g 1</code>); identity ties go to the cluster created first (<code>-det 1</code>, reproducible build of CD-HIT 4.8.1 in lescailab/cdhit), so that the clusters do not depend on the number of threads or on the memory available</li>
        <li>Four size thresholds analysed: 1, ≥5, ≥100, ≥1000</li>
      </ul>
      <p>Deschaght et al. (2017) clustered nanobody sequences with CD-HIT at 0.90 identity, the default of this pipeline, and grouped the clusters into three size classes (1, 2 to 10 and more than 10 members); the four size classes used here are a different grouping.</p>
    </div>

    <div class="methods-card">
      <h3>Diversity Metrics</h3>
      <p><strong>Shannon H' (abundance):</strong> −Σ p<sub>i</sub> ln p<sub>i</sub> over the clone frequencies p<sub>i</sub> = cluster size / clustered sequences. <strong>Clonality</strong> is 1 − H'/ln(S), with S the number of clusters: 0 when every clone is equally abundant, approaching 1 as the library concentrates into one lineage (undefined, and reported as NA, when S = 1). <strong>Simpson</strong> is the Gini–Simpson index 1 − Σ p<sub>i</sub>², <strong>Gini</strong> the Gini coefficient of the cluster sizes, <strong>D50</strong> the smallest number of clones covering half of the sequences, and <strong>Top1/Top10</strong> the share of the library held by the largest one or ten clones.</p>
      <p><strong>Clusters per 1000 sequences:</strong> richness normalised by sequencing depth. Absolute cluster counts are not comparable between libraries sequenced at different depths; this ratio is.</p>
      <p><strong>CDR3 length evenness (H'):</strong> Shannon entropy of the CDR3 <em>length</em> distribution. It measures how evenly paratope lengths are spread and is reported separately from the abundance-based indices above, which it must not be confused with.</p>
      <p><strong>% Expanded Clonotypes:</strong> fraction of clusters with ≥5 members. It describes how the sequences are distributed among the clusters; the possible causes of a large cluster are listed in section 1.</p>
      <p><strong>CDR3 families:</strong> two CDR3s of the same length are linked when at least {family_identity} of their positions are identical; a family is a connected group of linked CDR3s (single linkage). CDR3s shorter than {family_min_length} residues are linked only to identical CDR3s.</p>
      <p><strong>Intra-clonal homogeneity:</strong> distribution, across clusters, of the mean percent identity of the non-representative members to the cluster representative. Singleton clusters are excluded, the quantity being undefined for them. It is a descriptive summary bounded below by the {identity_pct} clustering threshold, not a germline-referenced mutation rate.</p>
    </div>

    <div class="methods-card">
      <h3>Pipeline Execution Metrics</h3>
      <p>Start and end times and CPU usage of every task are in the Nextflow execution report and timeline, in <code>pipeline_info/</code>. Estimated energy use and CO₂ emissions are in the reports of the <strong>nf-co2footprint plugin</strong> (Carl et al.), which follows the Green Algorithms method (Lannelongue et al. 2021). We sincerely thank the authors of the <strong>nf-co2footprint plugin</strong> and the Green Algorithms project for enabling these measurements.</p>
    </div>

    <div class="methods-card">
      <h3>Key References</h3>
      <ul class="ref-list">
        <li>Deschaght et al. 2017. <em>Front. Immunol.</em> doi:10.3389/fimmu.2017.00420</li>
        <li>Martin 2011. <em>EMBnet.journal</em>. doi:10.14806/ej.17.1.200 (Cutadapt)</li>
        <li>Magoč &amp; Salzberg 2011. <em>Bioinformatics</em>. doi:10.1093/bioinformatics/btr507 (FLASH)</li>
        <li>Li &amp; Godzik 2006. <em>Bioinformatics</em>. doi:10.1093/bioinformatics/btl158 (CD-HIT)</li>
        <li>Ye et al. 2013. <em>Nucleic Acids Res.</em> doi:10.1093/nar/gkt382 (IgBLAST)</li>
        <li>Bagordo et al. 2026. <em>J. Chem. Inf. Model.</em> doi:10.1021/acs.jcim.6c00716 (nanoCDR-X)</li>
        <li>Lefranc et al. 2003. <em>Dev. Comp. Immunol.</em> doi:10.1016/s0145-305x(02)00039-3 (IMGT numbering)</li>
        <li>Mitchell &amp; Colwell 2018. <em>Proteins</em>. doi:10.1002/prot.25497</li>
        <li>Bolotin et al. 2015. <em>Nature Methods</em>. doi:10.1038/nmeth.3364 (MiXCR)</li>
        <li>Lannelongue et al. 2021. <em>Adv. Sci.</em> doi:10.1002/advs.202100707 (Green Algorithms)</li>
      </ul>
    </div>

  </div>
</div>

</div><!-- /container -->

<footer class="footer">
  Nanobody Repertoire Report &nbsp;·&nbsp; lescailab/nanorepertoire pipeline &nbsp;·&nbsp; {now}<br>
  Charts powered by Plotly.js {PLOTLY_VERSION}
</footer>

</body>
</html>"""

print(f"Writing report to {output_html} ...")
with open(output_html, "w", encoding="utf-8") as f:
    f.write(html)

# Tabular companion of the CDR3 annotation QC panel, published alongside the report.
qc_dir = os.path.dirname(os.path.abspath(output_html))
write_summary_tsv(boundary_qc, os.path.join(qc_dir, "cdr3_boundary_qc.tsv"))
write_distribution_tsv(boundary_qc, os.path.join(qc_dir, "cdr3_boundary_offsets.tsv"))
print("Writing CDR3 boundary QC to cdr3_boundary_qc.tsv and cdr3_boundary_offsets.tsv ...")
# Written in every run, with only the header when no sample has clustered sequences.
write_rarefaction_tsv(rf_summary, os.path.join(qc_dir, "cdr3_rarefaction.tsv"))
print("Writing the rarefaction (CDR3 of each sequence and clusters) to cdr3_rarefaction.tsv ...")
if accounting:
    write_accounting_tsv(accounting, os.path.join(qc_dir, "sequence_accounting.tsv"))
    print("Writing the sequence accounting to sequence_accounting.tsv ...")
print(f"Done. Open: {output_html}")

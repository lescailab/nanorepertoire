<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-nanorepertoire_logo_dark.png">
    <img alt="nf-core/nanorepertoire" src="docs/images/nf-core-nanorepertoire_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://github.com/codespaces/new/nf-core/nanorepertoire)
[![GitHub Actions CI Status](https://github.com/nf-core/nanorepertoire/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/nanorepertoire/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/nanorepertoire/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/nanorepertoire/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/nanorepertoire/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.17379842-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.17379842)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.4.1-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.4.1)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/nanorepertoire)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23nanorepertoire-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/nanorepertoire)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**lescailab/nanorepertoire** is a Nextflow-based bioinformatics pipeline designed to characterise _nanobody repertoires_ from raw sequencing data (FASTQ files).
It performs quality control, read preprocessing, translation, clustering, and CDR3 extraction, producing comprehensive reports that describe nanobody diversity and repertoire composition.

<p align="center">
  <img src="docs/images/nanorepertoire_metro_map.png" width="900" alt="Metro map of nanorepertoire 3.0.0">
</p>

The workflow is divided into three main subworkflows, shown as coloured areas in this map:

<p align="center">
  <img src="docs/images/nanorepertoire_metro_map_subworkflows.png" width="900" alt="Metro map of nanorepertoire 3.0.0 with its three subworkflows">
</p>

### 1. `fastq_to_fasta`

Turns the raw read pairs into translated VHH sequences:

- **Cutadapt** – adapter trimming, with the adapters given in `--adapterfile`
- **FLASH** – merging of each read pair into one read, with a maximum expected overlap of 180 bp (`-M 180`), because 2x300 reads over a VHH amplicon overlap by more than the default 65 bp
- **Rename** – standardized renaming of merged reads
- **IgBLAST** – alignment of each merged read to the IMGT germline genes of the alpaca (or to the references given in `--igblast_references`), in chunks of `--igblast_chunk_size` reads, and translation of the productive VHH region (default; `--translation nanotranslate` uses the in-house motif-based script instead, which needs no germline reference)

**FastQC** checks the quality of the raw reads alongside this subworkflow; its reports are gathered by MultiQC.

### 2. `fasta_clustering`

Clusters and analyses translated nanobody sequences:

- **CD-HIT** – clustering of identical or highly similar sequences (identity threshold `--cdhit_identity`, 90% by default)
- **ReadCDHIT** – extraction and summarization of cluster statistics
- **Distinct sequences** – each distinct translated sequence is kept once, so that it is annotated once however many reads carry it
- **nanoCDR-X** – CDR3 annotation of every distinct translated sequence, in chunks of `--nanocdrx_chunk_size` sequences
- **Cluster CDR3** – every sequence takes the CDR3 of its own amino-acid sequence; each cluster is reported with its most abundant sequence and the CDR3 of that sequence
- **CDR3 families** – grouping of similar CDR3s (same length, at least 80% identity, single linkage), with trees of the largest families

### 3. `repertoire_report`

Generates the reports. Statistical aggregation and visualisation are separate steps, so new panels can be added to the interactive report without touching the analytical modules:

- **Aggregate Stats (R-based)** – statistical data engine for production of summary tables (`.csv`, `.tsv`), serialized objects (`.RData`), and static scientific summaries.
- **Nanorepertoire Report (Python-based)** – generation of a modern, interactive HTML dashboard based on the aggregated metrics.

**MultiQC**, run at the end of the workflow, gathers the FastQC reports of all samples.

## Parameters

| Parameter                  | Default                                      | Description                                                                                                                                                            |
| :------------------------- | :------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--adapterfile`            | none, required                               | FASTA file of the adapters removed by Cutadapt.                                                                                                                        |
| `--translation`            | `igblast`                                    | How the merged reads are translated: `igblast` (germline alignment) or `nanotranslate` (motif-based, no germline reference).                                           |
| `--igblast_references`     | alpaca references in `assets/igblast/alpaca` | Folder of the IgBLAST germline references (`databases/` and `igdata/`), used with `--translation igblast`.                                                             |
| `--igblast_chunk_size`     | `50000`                                      | Number of reads in each chunk annotated by a separate IgBLAST task.                                                                                                    |
| `--cdhit_identity`         | `0.9`                                        | Sequence identity threshold for CD-HIT clustering. Also reported verbatim in the HTML report.                                                                          |
| `--cdhit_word_size`        | `5`                                          | Word size (`-n`) used by CD-HIT. Must be compatible with `--cdhit_identity`.                                                                                           |
| `--nanocdrx_chunk_size`    | `100000`                                     | Number of distinct translated sequences in each chunk annotated by a separate nanoCDR-X task.                                                                          |
| `--cdr3_family_identity`   | `0.8`                                        | Minimum identity between two CDR3s of the same length linked in a CDR3 family.                                                                                         |
| `--cdr3_family_min_length` | `8`                                          | CDR3s shorter than this are linked only to identical CDR3s.                                                                                                            |
| `--cluster_size_threshold` | `1`                                          | Minimum sequences per cluster for inclusion in reports.                                                                                                                |
| `--calculate_tree`         | `false`                                      | In the static report, align the CDR3s of the clusters larger than `--cluster_size_threshold` for each individual with Clustal Omega and draw a neighbour-joining tree. |

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

1. Prepare a samplesheet (`samplesheet.csv`):

```csv
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
```

2. Run the pipeline:

> [!WARNING]
> The pipeline is developed and tested with **Nextflow 25.04** (25.04.8 in our runs); newer Nextflow releases have not been tested. Set the version with the `NXF_VER` environment variable, as in the example below.
> We run the pipeline with the `docker` profile; the `singularity`, `apptainer` and `conda` profiles are also available. On Google Cloud we run it on Google Batch, with the executor settings in a configuration file given with `-c`.

```bash
NXF_VER=25.04.8 nextflow run lescailab/nanorepertoire \
  -profile docker \
  --input samplesheet.csv \
  --adapterfile adapters.fa \
  --outdir results/
```

## Pipeline output

The pipeline produces:

- **Translated Sequences**: Amino acid sequences in FASTA format (`igblast/`, or `nanotranslate/` with `--translation nanotranslate`).
- **Cluster Stats**: Detailed statistics on nanobody clusters.
- **CDR3 annotation** (`nanocdrx/`): the CDR3 of every cluster and of every sequence (`*_cdr3_sequences.tsv`).
- **CDR3 families** (`cdr3_families/`): families of similar CDR3s, with trees of the largest ones.
- **QC Reports**: `multiqc_report.html` for technical quality metrics.
- **Hybrid Reports**:
  - `analysis_report.html`: Static scientific summary (R/Quarto).
  - `nanorepertoire_report.html`: Interactive dashboard (Python/Plotly), a single file that opens without a network connection when the plotly package is installed, as in the pipeline container.
  - `nanobodies_report.RData`: Serialized R object for downstream analysis.
- **Annotation QC**: `cdr3_boundary_qc.tsv` and `cdr3_boundary_offsets.tsv`, comparing the called CDR3 boundaries with the IMGT definition of the CDR3 (CDR3-IMGT).
- **Report tables**: `sequence_accounting.tsv` (reads and clusters kept and lost at each step) and `cdr3_rarefaction.tsv` (rarefaction and coverage on the two units).

The file-by-file description of the output directories, including the schema of every table, is in [`docs/output.md`](docs/output.md).

## What the interactive report shows

`nanorepertoire_report.html` contains a sequence accounting table and thirteen panels. This section states, for each one, what is plotted, how it is computed, how it should be read, and what it cannot support. Symbols used throughout: `S` is the number of CD-HIT clusters of a sample, `c_i` the number of sequences in cluster `i`, `N = Σ c_i` the number of clustered sequences, and `p_i = c_i / N` the frequency of clone `i`.

### Summary cards

Five figures at the top of the report: the number of clusters with a CDR3, that of their most abundant sequence (rows of `fastaSeq.csv` whose `CDR3` is not `NA`); the total number of clusters over all samples, annotated with the identity threshold actually used in the run; the number of **distinct** CDR3 sequences over all samples, in which a CDR3 found in several samples is counted once (summing `Unique_CDR3s` over the samples would count it once per sample); the mean CDR3 length, with its standard deviation and median, over the distinct CDR3s of each sample; and the number of libraries analysed. The first and third cards answer different questions and will not agree: one counts clusters, the other distinct CDR3 sequences. Neither counts reads: the reads behind each step are in the sequence accounting table.

### Sequence accounting

A table with one column per sample and one row per step of the pipeline: read pairs sequenced, read pairs after Cutadapt, reads merged by FLASH, translated VHH sequences, sequences in clusters, then clusters, clusters annotated by nanoCDR-X, clusters with a CDR3 and distinct CDR3s. Below each step, indented, are the sequences lost before the next one and the reason (pairs not merged, no V or J gene found by IgBLAST, V and J out of frame, no VHH motif, region out of frame, stop codon, undetermined residue, translation shorter than 70 or longer than 150 residues, translation running on after framework 4, clusters with no CDR3 called on any sequence, and so on). Percentages are relative to the first row of each block. The upper block counts reads; the lower one counts clusters, so the two are not comparable. If two neighbouring counts do not agree (for example if the CDR3 summary counts fewer clusters than CD-HIT produced) the report says so above the table. The counts are also written to `sequence_accounting.tsv`.

### 1. Clonal cluster analysis

**Diversity metrics table.** One row per sample, computed by `bin/repertoire_metrics.py` from the cluster sizes in `clusterbig.csv`. It reports cluster richness `S`, the number of clustered sequences `N`, the depth-normalised richness `1000·S/N`, the Shannon index of the clone abundances `H' = −Σ p_i ln p_i`, clonality `1 − H'/ln(S)`, the Gini–Simpson index `1 − Σ p_i²`, the Gini coefficient of the cluster sizes, `D50` (the smallest number of clones covering half of the sequences), the fraction of the library held by the largest clone and by the ten largest clones, the Shannon entropy of the CDR3 _length_ distribution, and the proportion of clusters with ≥ 5 and ≥ 1000 members.

_How to read it._ Clonality is 0 when every clone is equally abundant and approaches 1 as the library concentrates into a single lineage; like the size of a cluster, it does not tell which of the causes listed under _Cluster Size Classes_ produced the concentration. `D50` and the Top1/Top10 fractions say the same thing in units a wet-lab reader can act on ("the dominant clone is X% of the library"). Richness (`S`) rises with sequencing depth, so **only the depth-normalised richness should be compared between libraries** sequenced at different depths.

_Caveats._ Clonality and evenness are undefined for a single cluster (`ln(S) = 0`) and are reported as `NA` rather than as 0 or 1. All abundance metrics are sensitive to the clustering threshold: a lower threshold merges clones and mechanically increases clonality. "CDR3 length evenness (H')" measures how evenly paratope **lengths** are spread and must not be read as a diversity index; it is kept because it is informative about length selection, and it is labelled separately for exactly that reason.

**Cluster Size Classes** (stacked bar). Clusters of each sample split into four size classes: 1–4, 5–99, 100–999, ≥ 1000 members. These thresholds come from an earlier version of this pipeline; Deschaght et al. 2017 used three classes (1, 2 to 10 and more than 10 members). A large cluster can arise from several causes that the pipeline cannot tell apart: clonal expansion of B cells in the animal, enrichment during a selection step such as phage display panning, differences in transcript abundance between cells, PCR amplification bias, and repeated sequencing of the same molecule, since reads are not deduplicated. Which cause prevails depends on the type of sample, and the size of a cluster does not measure binding affinity. The absolute height of the bars scales with sequencing depth and carries no biological meaning on its own.

**Cluster Abundance at Size Thresholds** (grouped bar, logarithmic y axis). The same information as cumulative counts (total, ≥ 5, ≥ 100, ≥ 1000), on a log scale so that four orders of magnitude are visible at once. The slope from one threshold to the next is the steepness of the clonal hierarchy: a shallow decay means abundance is spread over many lineages, a steep one means it is concentrated. A log axis cannot display a zero count, so a missing bar means "none", not "small".

**Top-10 Largest Clonotypes per Sample** (one ranked list per sample). The ten largest clusters of each sample, sorted by size, with the identifier of their representative sequence, the number of members and the share of the clustered sequences of the sample. Their size counts sequences, not binding affinity, so the representatives are a starting list for expression and binding tests rather than a ranking of binders: the representative identifiers map back to `clusterbig.csv` and to the sequences in `fastaSeq.csv`. The ratio between rank 1 and rank 10 quantifies how much the library is dominated by a single lineage. Rank order is stable, absolute sizes are not: they depend on depth and on PCR.

### 2. CDR3 diversity

**Unique CDR3 Sequences per Sample** (bar). Number of distinct CDR3 amino-acid sequences per sample, among the CDR3s of the clusters, from `cdrcounts.csv`: a CDR3 carried by several clusters of the sample is counted once. It is a richness measure of the CDR3 space and, like every raw count, it grows with sequencing depth; comparisons between libraries need the depth-normalised metrics of section 1. The length and composition panels below are computed on the same distinct CDR3s, each counted once whatever the size of its cluster.

**CDR3 Length Distribution (Violin)** (with embedded box plot). Distribution of the length in residues of the unique CDR3s of each sample; the box marks the interquartile range, the line the median, the width the density. In 90 antigen-bound crystal structures, nanobody CDR3s were on average longer than those of conventional VH domains (15.2 against 12.1 residues; Mitchell & Colwell 2018, _Proteins_ 86:697–706, doi:10.1002/prot.25497), with the loop definition of that study, which is not directly comparable with the lengths called here. Compare _medians and spread_ between samples: a shift describes a change in the CDR3s found, not its cause. Only lengths of 1–40 residues are drawn, and the length depends on where the boundaries were called, which is why the annotation QC below matters.

**CDR3 Length Frequency Profile** (filled line chart). The same distribution as a frequency profile over lengths 0–45, from `cdrhists.csv`, with one curve per sample. Better than the violin for spotting multiple modes and for comparing the shoulders of two samples directly. Counts are of unique CDR3s, not of sequences, so a highly expanded clone contributes one observation, not thousands.

**Sequencing depth and rarefaction** (table and two line charts, Rarefaction and Extrapolation: CDR3 of Each Sequence, and: CD-HIT Clusters). Computed by `bin/rarefaction.py` on two units. With the CDR3 of each sequence, every sequence counts with the CDR3 found on its own amino-acid sequence, so the abundance `a` of a CDR3 is the number of sequences that carry it (`nanocdrx/*_cdr3_sequences.tsv`); this is the clonotype defined on the CDR3, the unit of most repertoire studies, and sequences without a CDR3 are left out. With the CD-HIT clusters, the whole VHH grouped at the clustering identity, the abundance of a cluster is its number of sequences (`clusterbig.csv`). Variants of a CDR3 within a cluster count as separate CDR3s in the first and as one cluster in the second, so the CDR3 curve is higher and saturates later. With `N` sequences and `S` distinct units, the rarefaction curve is the expected number of distinct units among `n` sequences drawn without replacement, `S(n) = Σ [1 − C(N − a, n) / C(N, n)]` over the units (Hurlbert 1971), computed exactly rather than by random subsampling, so it is the same in every run. Beyond `N` the curve is extrapolated to `2N`, the limit within which the extrapolation is reliable, as `S(N + m) = S + f0 [1 − (1 − f1 / (N f0 + f1))^m]`, where `f1` and `f2` are the units seen once and twice and `f0 = (N − 1)/N · f1² / (2 f2)` is the estimated number of units not yet seen (Chao et al. 2014, _Ecological Monographs_ 84:45–67). The sample coverage `1 − (f1/N) · (N − 1) f1 / ((N − 1) f1 + 2 f2)` is the estimated probability that one more sequence belongs to a unit already seen (Chao & Jost 2012, _Ecology_ 93:2533–2547). The table gives, per sample and unit, the sequences, the distinct units, the coverage, the units expected among 1000 more sequences, the units expected at twice the depth, and the units expected at the depth of the shallowest sample, the only column that compares samples sequenced at different depths. A curve still rising at the sequenced depth means that more sequencing would find more; a high coverage on such a curve means that what is still missing is rare. Units seen once include sequencing errors as well as rare clones, so the extrapolation can overstate what is still to be found; they are kept, because the extrapolation and the coverage are computed from them.

**CDR3 families** (two tables). From the CDR3 of every sequence, not of its cluster, `bin/cdr3_families.py` links two CDR3s of the same length with at least 80% identical positions (`--cdr3_family_identity`) and groups linked CDR3s into families (single linkage); CDR3s shorter than 8 residues (`--cdr3_family_min_length`) are linked only to identical ones. The first table gives, per sample, the distinct CDR3s, the families, those with more than one CDR3 and the sequences they hold, the share of the largest family, and the share of the sequences whose own CDR3 is the CDR3 of their cluster. The second lists the five largest families of each sample with their most frequent CDR3. The family tables and trees of the largest families are in `cdr3_families/`.

_How to read it._ A family groups variants of one CDR3 that CD-HIT may have put in different clusters, because CD-HIT compares the whole VHH. With single linkage, chains of single substitutions can join CDR3s that differ in more positions than the threshold; the trees show how the CDR3s of a family join as the identity decreases.

**CDR3 annotation QC — summary table and CDR3 Boundary Offsets.** For every sequence with a called CDR3, `bin/cdr3_boundary_qc.py` re-derives the CDR3 as defined by IMGT (CDR3-IMGT, positions 105–117, between the conserved cysteine 104 and tryptophan 118, both excluded; Lefranc et al. 2003), locating the two anchors with sequence motifs — start immediately after the cysteine of the framework-3 anchor `T..Y.C` (the `YYC` motif), end immediately before the tryptophan of the framework-4 anchor `WG.G` (the `WGQ` motif), falling back to the C-terminal `TVSS` motif in reads where that tryptophan is substituted — and compares it residue by residue with the boundaries called by nanoCDR-X. The table reports the number of comparable sequences, the exact agreement, and the median offset at each terminus; the CDR3 Boundary Offsets panel shows the full offset distribution per sample, in one panel per terminus, on a logarithmic y axis so that rare disagreements stay visible next to the dominant zero-offset bar.

_How to read it._ An offset of 0 means the two definitions agree exactly. A systematically **positive C-terminal offset** means the called CDR3 extends into framework 4, which is rich in alanine, threonine and valine and would inflate those residues in the composition panels and lengthen the length distributions. A negative N-terminal offset means the call reaches back into framework 3. Sequences in which neither anchor can be located are not comparable and are counted separately: they are not evidence of agreement. The reference locates the IMGT anchors with sequence motifs rather than by alignment, so it is an approximation, not ground truth, and this panel measures _consistency between two annotations_, not accuracy against a curated reference.

### 3. CDR3 amino-acid composition

**Amino Acid Frequency Heatmap.** Frequency of each of the twenty standard amino acids as a percentage of all residues of the unique CDR3s of a sample; rows are samples, columns are residues, colour is the percentage. **Side-by-Side Amino Acid Usage** (grouped bar) shows the same matrix per residue, which is the better view for reading off a difference between two samples at a single position.

_How to read them._ Compare samples residue by residue. A difference describes the CDR3s found in the two samples; the report does not test what causes it.

_Caveats._ Frequencies are computed over unique CDR3s, so they describe the sequence space rather than the abundance-weighted repertoire: a dominant clone counts once. Composition is conditional on the annotated boundaries, so it must be read together with the annotation QC above. Non-standard characters are excluded from both the numerator and the denominator.

### 4. Clonality

**Mean Member Identity to Cluster Representative** (overlaid histograms). One value per cluster: the mean percent identity, as reported by CD-HIT, of the non-representative members of a cluster to its representative. Singleton clusters are excluded, the quantity being undefined for them, and the number of informative clusters is stated in the caption; the x axis starts just below the clustering threshold.

_How to read it._ This is a descriptive measure of **intra-clonal homogeneity**: values near 100% mean the members of a cluster are near-identical to their representative, lower values mean the cluster groups more heterogeneous sequences. A shift of the distribution towards 100% between conditions means the surviving lineages are internally more uniform.

_Caveats — this panel is the easiest one to over-read._ The distribution is **truncated by construction**: CD-HIT admits no member below the identity threshold, so nothing can be observed to the left of it and the metric cannot quantify diversification beyond that window. Identity is measured against an empirically chosen cluster member, not against an inferred germline, so this is **not** a somatic hypermutation rate and is not equivalent to the V-gene mutation frequency of MiXCR or IMGT/V-QUEST; the analogy is conceptual only. Finally, without upstream deduplication, identity at 100% cannot be attributed to clonal expansion rather than to PCR duplication, and differences below 100% cannot be attributed to somatic mutation rather than to sequencing error.

**Repertoire Diversity Landscape** (bubble chart). Each sample is one bubble: the Shannon index of the clone abundances on the x axis, clonality (1 − Pielou evenness) on the y axis, and the number of unique CDR3s as bubble area. Samples move to the lower right as sequences spread evenly over many clones and to the upper left as they concentrate into a few dominant lineages. Both axes derive from the same abundance vector and are therefore not independent; the hover text carries the depth-normalised richness and the dominant-clone fraction, which is what makes a comparison between libraries of different size legitimate. Samples for which the metrics are undefined are omitted from the panel and shown as `NA` in the table.

### 5. Methods summary

A summary of the pre-processing, clustering and metric definitions, with the identity threshold and word size of the run substituted into the text, and the key references.

## Credits

**lescailab/nanorepertoire** was originally written by Francesco Lescai.
Key contributors: Davide Bagordo.

## Citations

If you use lescailab/nanorepertoire, please cite: [10.5281/zenodo.17379842](https://doi.org/10.5281/zenodo.17379842)

An extensive list of references for the tools used can be found in [`CITATIONS.md`](CITATIONS.md).

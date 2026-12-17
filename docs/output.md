# nf-core/nanorepertoire: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

<!-- TODO nf-core: Write this documentation describing your workflow's output -->

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [FastQC](#fastqc) - Raw read QC
- [Clustering summaries](#clustering-summaries) - Per-cluster tables produced from the CD-HIT output
- [CDR3 annotation](#cdr3-annotation) - Per-sample CDR3 calls from nanoCDR-X: the CDR3 of every cluster and of every sequence
- [CDR3 families](#cdr3-families) - Per-sample families of similar CDR3s, with trees of the largest ones
- [Aggregated statistics](#aggregated-statistics) - Tabular exports shared by the two reports
- [Repertoire report](#repertoire-report) - Interactive HTML report and its QC tables
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

### Clustering summaries

<details markdown="1">
<summary>Output files</summary>

- `readcdhit/`
  - `*_clusters.summary`: one row per CD-HIT cluster, in CSV format.

</details>

`*_clusters.summary` is produced by `bin/readcdout.py` from the `.clstr` file written by CD-HIT and has the following schema:

| Column           | Type          | Description                                                                                                                                                                                                                                                   |
| :--------------- | :------------ | :------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `Representative` | string        | Identifier of the sequence CD-HIT chose as the cluster representative.                                                                                                                                                                                        |
| `Count`          | integer       | Number of sequences in the cluster, representative included.                                                                                                                                                                                                  |
| `Identity`       | float or `NA` | Mean percent identity of the **non-representative** members to the representative, as reported by CD-HIT. `NA` for singleton clusters: with a single member there is nothing to compare against the representative, so the mean is undefined. It is not 100%. |
| `Identity_n`     | integer       | Number of members contributing to `Identity`, i.e. `Count - 1`. `0` for singletons.                                                                                                                                                                           |

Because `Identity` is nullable, any downstream consumer must exclude `NA` rather than coerce it to a number: coercing to `0` places singletons at the origin of the identity histogram, and coercing to `100` asserts a perfect identity that was never measured. Values are bounded below by the clustering threshold (`--cdhit_identity`), since CD-HIT does not admit a sequence into a cluster below it.

### CDR3 annotation

<details markdown="1">
<summary>Output files</summary>

- `nanocdrx/`
  - `*_cdr3.tsv`: one row per cluster, named after its representative, with its most abundant sequence, the CDR3 of that sequence and its status.
  - `*_cdr3.fasta`: the unique CDR3 sequences of the clusters, one record per first occurrence.
  - `*_cdr3.hist`: number of unique CDR3s of the clusters per length, from 0 to 50 residues.
  - `*_cdr3_summary.tsv`: one row counting the clusters by outcome, and the sequences with a CDR3.
  - `*_cdr3_sequences.tsv`: one row per distinct CDR3 of the sample, counted on the CDR3 of every sequence.

</details>

`bin/cluster_cdr3.py distinct` writes each distinct translated sequence once, and `bin/run_nanocdrx.py` runs nanoCDR-X on them, in chunks of `--nanocdrx_chunk_size` sequences annotated in parallel. Sequences shorter than 70 or longer than 150 residues (150 is the input length of the nanoCDR-X model), and sequences containing a residue outside the 20 standard amino acids, such as the `X` produced when a codon contains an undetermined base, are not sent to the model; the translation already discards both, so this does not happen with the translations of the pipeline. If nanoCDR-X fails, or does not return a result for every sequence it was given, the step stops with an error instead of producing partial output.

`bin/cluster_cdr3.py assign` then gives every translated sequence the CDR3 of its amino-acid sequence and, for each CD-HIT cluster, counts the members carrying each amino-acid sequence. Each cluster is reported with its most abundant sequence and the CDR3 of that sequence; on a tie, the sequence of the CD-HIT representative if it is among the tied ones, otherwise the one that comes first in the CD-HIT cluster. When nanoCDR-X found no CDR3 on the most abundant sequence, the most abundant sequence with a CDR3 is taken, with the same tie rules. CD-HIT chooses the longest sequence of a cluster as its representative, often present once, and its CDR3 is often a minor variant of the cluster.

`*_cdr3.tsv` has the following schema:

| Column              | Type           | Description                                                                                                                                |
| :------------------ | :------------- | :----------------------------------------------------------------------------------------------------------------------------------------- |
| `ID`                | string         | Identifier of the cluster representative, as in the CD-HIT output: it names the cluster.                                                   |
| `CDR3`              | string or `NA` | CDR3 of `sequence`. `NA` when no sequence of the cluster has a CDR3.                                                                       |
| `sequence`          | string         | The most abundant amino-acid sequence of the cluster (see above).                                                                          |
| `unique`            | string         | Status of the cluster, one of the values below. Despite its name, the column holds a status, not a flag.                                   |
| `cdr3_sequences`    | integer        | Sequences of the cluster carrying its CDR3.                                                                                                |
| `cluster_sequences` | integer        | Sequences in the cluster.                                                                                                                  |
| `cluster_cdr3s`     | integer        | Distinct CDR3s among the sequences of the cluster.                                                                                         |
| `sequence_count`    | integer        | Sequences of the cluster identical to `sequence`.                                                                                          |
| `sequence_rule`     | string         | `most_abundant`, or `most_abundant_with_cdr3` when the most abundant sequence has no CDR3 and the most abundant one with a CDR3 was taken. |

| Status                 | Meaning                                                                                                                                         |
| :--------------------- | :---------------------------------------------------------------------------------------------------------------------------------------------- |
| `unique`               | The cluster has a CDR3; first cluster of the sample with this CDR3. Counted in `*_cdr3.hist` and written to `*_cdr3.fasta`.                     |
| `non-unique`           | The cluster has a CDR3; an earlier cluster of the sample has the same one.                                                                      |
| `cdr3-too-long`        | The CDR3 of the cluster is longer than 50 residues; kept out of the histogram.                                                                  |
| `no-cdr3`              | No sequence of the cluster has a CDR3; the representative was sent to the model and no CDR3 was called.                                         |
| `excluded-length`      | No sequence of the cluster has a CDR3; the representative was not sent to the model: shorter than 70 or longer than 150 residues.               |
| `excluded-nonstandard` | No sequence of the cluster has a CDR3; the representative was not sent to the model: it contains a residue outside the 20 standard amino acids. |

`*_cdr3_summary.tsv` holds one row per sample:

| Column                                    | Description                                                                                       |
| :---------------------------------------- | :------------------------------------------------------------------------------------------------ |
| `sample`                                  | Sample identifier.                                                                                |
| `input_sequences`                         | Clusters read from the CD-HIT output (the name is that of the former per-representative summary). |
| `excluded_length`, `excluded_nonstandard` | Clusters without a CDR3 whose representative was not sent to the model, by reason.                |
| `sent_to_model`                           | `input_sequences − excluded_length − excluded_nonstandard`.                                       |
| `with_cdr3`, `no_cdr3`                    | Clusters with and without a CDR3: `sent_to_model = with_cdr3 + no_cdr3`.                          |
| `unique`, `non_unique`, `cdr3_too_long`   | Breakdown of `with_cdr3` by status.                                                               |
| `sequences`                               | Translated sequences of the sample.                                                               |
| `sequences_with_cdr3`                     | Sequences with a CDR3 of their own.                                                               |
| `sequences_with_cluster_cdr3`             | Sequences whose own CDR3 is the CDR3 of their cluster.                                            |

`sequences_with_cluster_cdr3 / sequences_with_cdr3` measures how well the CDR3 of a cluster stands for the CDR3s of its sequences.

`*_cdr3_sequences.tsv` has one row per distinct CDR3 of the sample, counted on the CDR3 of every sequence (not on the CDR3 of its cluster), by decreasing number of sequences: `CDR3`, `sequences` (sequences carrying it) and `clusters` (clusters with at least one sequence carrying it).

### CDR3 families

<details markdown="1">
<summary>Output files</summary>

- `cdr3_families/`
  - `*_cdr3_families.tsv`: one row per family.
  - `*_cdr3_family_members.tsv`: one row per CDR3, with its family and number of sequences.
  - `*_family_F<n>.svg`: tree of the CDR3s with most sequences of each of the three largest families with more than one CDR3.

</details>

`bin/cdr3_families.py` groups the CDR3s of `*_cdr3_sequences.tsv`. Two CDR3s are linked when they have the same length and at least `--cdr3_family_identity` (default 0.8) of their positions identical, i.e. at most floor((1 − identity) × length) substitutions: 3 for a CDR3 of 15 to 19 residues. A family is a connected group of linked CDR3s (single linkage): A linked to B and B to C puts A, B and C in one family. CDR3s shorter than `--cdr3_family_min_length` residues (default 8) are linked only to identical CDR3s, because with few residues one substitution already links unrelated CDR3s and chains of such links merge them into large artificial families. Families are named F1, F2, ... by decreasing number of sequences. CD-HIT clusters and CDR3 families answer different questions: a family can span many clusters, when the rest of the VHH differs, and a cluster can hold CDR3s of more than one family.

`*_cdr3_families.tsv` columns: `family`, `length` (of its CDR3s), `cdr3s` (distinct CDR3s), `sequences`, `percent` (of the sequences with a CDR3), `top_cdr3` (the CDR3 with most sequences) and `top_cdr3_sequences`.

In the trees, the 40 CDR3s with most sequences of a family are joined by average linkage (UPGMA) on the Hamming distance: the most similar CDR3s join first, and the x axis gives the identity at which two branches join. Each leaf shows the CDR3 and its number of sequences.

### Aggregated statistics

<details markdown="1">
<summary>Output files</summary>

- `aggregate_stats/`
  - `analysis_report.html`: static scientific summary rendered from `assets/analysis_report.qmd`.
  - `nanobodies_report.RData`: serialised R workspace for downstream analysis.
  - `clustercounts.csv`, `cdrcounts.csv`, `cdrhists.csv`, `clusterbig.csv`, `fastaSeq.csv`: tabular exports consumed by the interactive report.
  - `cdr3_boost_overview_table.tsv`, `sampledata.tsv`: merged CDR3 and sample metadata tables.

</details>

`clustercounts.csv` holds one row per sample:

| Column                                                 | Description                                                                                          |
| :----------------------------------------------------- | :--------------------------------------------------------------------------------------------------- |
| `Sample`                                               | Sample identifier.                                                                                   |
| `Clusters`                                             | Number of clusters.                                                                                  |
| `Clusters_of_5`, `Clusters_of_100`, `Clusters_of_1000` | Number of clusters with at least 5, 100 and 1000 members.                                            |
| `Total_sequences`                                      | Total number of clustered sequences, `sum(Count)`. This is the denominator of every clonal fraction. |
| `Top1_count`                                           | Size of the largest cluster.                                                                         |
| `Top10_count`                                          | Combined size of the ten largest clusters.                                                           |

`clusterbig.csv` is the concatenation of the per-sample `*_clusters.summary` files, with a `Sample` column and the three size-class flags used by the report; it therefore carries the `Identity`/`Identity_n` semantics described above.

### Repertoire report

<details markdown="1">
<summary>Output files</summary>

- `report/`
  - `nanorepertoire_report.html`: interactive HTML report.
  - `cdr3_boundary_qc.tsv`: per-sample summary of the CDR3 annotation QC.
  - `cdr3_boundary_offsets.tsv`: full distribution of the CDR3 boundary offsets.
  - `sequence_accounting.tsv`: number of sequences of each sample at every step of the pipeline, and of those lost between steps.
  - `cdr3_rarefaction.tsv`: rarefaction and extrapolation of each sample, on the CDR3 of each sequence and on the CD-HIT clusters.

</details>

`sequence_accounting.tsv` has one line per sample and step, with the columns `Sample`, `Step`, `Description`, `Unit` and `Count`. The steps, in order, are the read pairs sequenced and after Cutadapt, the reads merged by FLASH, the translated VHH sequences (with those cut after the first framework 4 when IgBLAST translates the reads, or rescued by tolerant anchors with `--translation nanotranslate`), the sequences in clusters, the clusters, the representatives annotated by nanoCDR-X, those with a CDR3 and the distinct CDR3s; between two steps come the sequences lost and why (for example `not_merged`, `no_v_gene`, `vj_frameshift`, `stop_codon`, `excluded_length`, `no_cdr3`; the rows of the other translation, such as `no_motif`, are left out). The counts are read from the Cutadapt reports, the translation logs (`*_AA_translated.fasta.log`), the cluster sizes and `*_cdr3_summary.tsv`. From `clusters` on the unit is the cluster representative, not the read. A count that cannot be read is `NA`.

`cdr3_rarefaction.tsv` has one line per sample and unit, with the columns `Sample`, `Unit` (`cdr3`, the CDR3 of each sequence, or `cluster`, the CD-HIT clusters), `Sequences`, `Distinct`, `Seen_once`, `Seen_twice`, `Sample_coverage_pct`, `New_per_1000_more_sequences`, `Expected_distinct_at_twice_the_depth`, `Gain_at_twice_the_depth_pct`, `Common_depth`, `Distinct_at_common_depth` and `Sequences_without_CDR3`. For `cdr3`, `Sequences` counts the sequences with a CDR3 and `Sequences_without_CDR3` those without one, from `*_cdr3_summary.tsv`; for `cluster`, `Sequences` counts the clustered sequences and `Sequences_without_CDR3` is `NA`. `Common_depth` is the `Sequences` of the shallowest sample for the same unit. The file has only its header when no sample has clustered sequences. The quantities are defined in the [README](../README.md#2-cdr3-diversity).

Every figure of the report is described in the [README](../README.md#what-the-interactive-report-shows).

The diversity metrics table at the top of section 1 reports, for each sample, the quantities defined below. Metrics that are undefined for a sample are shown as `NA` rather than as a number. Throughout, `S` is the number of clusters of the sample, `c_i` the size of cluster `i`, `N = Σ c_i` the number of clustered sequences and `p_i = c_i / N` the clonal frequency.

| Metric                  | Definition                                                             | Notes                                                                                                                                               |
| :---------------------- | :--------------------------------------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Clusters`              | `S`                                                                    | Cluster richness. Not comparable between libraries sequenced at different depths.                                                                   |
| `Clustered sequences`   | `N`                                                                    | Denominator of every fraction below.                                                                                                                |
| `Clusters_per_1k_seqs`  | `1000 · S / N`                                                         | Richness normalised by sequencing depth. This is the readout to use when comparing libraries of different size.                                     |
| `Shannon_abundance`     | `H' = −Σ p_i ln p_i`                                                   | Shannon index over clone abundances. `NA` when `N = 0`.                                                                                             |
| `Shannon_norm`          | `H' / ln(S)`                                                           | Pielou's evenness. `NA` when `S = 1`, where `ln(S) = 0`.                                                                                            |
| `Clonality`             | `1 − Shannon_norm`                                                     | `0` when every clone is equally abundant, approaching `1` as the library concentrates into one lineage. `NA` when `Shannon_norm` is.                |
| `Simpson`               | `1 − Σ p_i²`                                                           | Gini–Simpson index: probability that two sequences drawn at random belong to different clones.                                                      |
| `Gini`                  | Gini coefficient of `{c_i}`                                            | `0` for equally sized clusters, approaching `1` as the sequences concentrate into one cluster.                                                      |
| `D50`                   | `min{k : Σ_{i≤k} c_(i) ≥ N/2}` over clusters sorted by decreasing size | Smallest number of clones covering half of the sequences.                                                                                           |
| `Top1_pct`, `Top10_pct` | `100 · c_(1) / N`, `100 · Σ_{i≤10} c_(i) / N`                          | Share of the library held by the largest one and ten clones, the standard AIRR clonal-fraction readout.                                             |
| `Shannon_len`           | `−Σ q_l ln q_l` over the CDR3 **length** distribution                  | Labelled "CDR3 length evenness (H')" in the report. It measures how evenly paratope lengths are spread and is **not** a repertoire diversity index. |
| `Pct_expanded`          | `100 · Clusters_of_5 / S`                                              | Proportion of clusters with at least 5 members.                                                                                                     |
| `Pct_large`             | `100 · Clusters_of_1000 / S`                                           | Proportion of clusters with at least 1000 members.                                                                                                  |

`cdr3_boundary_qc.tsv` compares the CDR3 called by nanoCDR-X with the IMGT definition of the CDR3 (CDR3-IMGT, Lefranc et al. 2003), with its anchors located by sequence motifs (start after the framework-3 `T..Y.C` anchor, end before the framework-4 `WG.G` anchor, falling back to the C-terminal `TVSS` motif when the conserved tryptophan is substituted). Offsets are in residues, relative to that reference: a positive C-terminal offset means the called CDR3 extends into framework 4. `Compared` counts the sequences for which both anchors could be located and the called CDR3 was found in the sequence; the three `Skipped_*` columns account for the remainder.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the nf-co2footprint plugin: `co2footprint_report_<date>.html`, `co2footprint_summary_<date>.txt` and `co2footprint_trace_<date>.txt`, with the estimated energy use and CO₂ emissions of the run and of each task.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

# nf-core/nanorepertoire: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 3.0.0 - 2026-12-10 Dromedary

### `Added`

- Added a "Sequencing depth and rarefaction" section to the interactive report, and `report/cdr3_rarefaction.tsv`: for each sample and for two units, the CDR3 of each sequence and the CD-HIT clusters, the exact rarefaction curve, its extrapolation to twice the sequenced depth, the sample coverage and the distinct units at the depth of the shallowest sample, computed by `bin/rarefaction.py` from `nanocdrx/*_cdr3_sequences.tsv` and the cluster sizes.

- Added the translation of the reads with IgBLAST 1.22.0 (`IGBLASTN`, `IGBLAST_TRANSLATE`, `bin/igblast_translate.py`), now the default (`--translation igblast`). Each read is aligned to the IMGT germline genes of the alpaca (`assets/igblast/alpaca`, built from IMGT/GENE-DB release 202649-1 by `assets/igblast/build_references.py`; `--igblast_references`), in chunks of `--igblast_chunk_size` reads; the VHH is the translation of the productive V(D)J alignment, cut at the first framework 4 and filtered as the in-house translation filters its own. The CDR3 is still annotated by nanoCDR-X. The in-house translation remains available with `--translation nanotranslate`. The sequence accounting table counts the reads lost because IgBLAST found no V or J gene, V and J out of frame, or another non-productive call.

- Added the CDR3 families (`CDR3_FAMILIES`, `bin/cdr3_families.py`): the CDR3s of the sequences of each sample are grouped into families of CDR3s of the same length with at least `--cdr3_family_identity` (0.8) identical positions, linked by single linkage; CDR3s shorter than `--cdr3_family_min_length` (8) are linked only to identical ones. Outputs in `cdr3_families/` (families, members, trees of the three largest families) and a "CDR3 families" section in the interactive report.

### `Changed`

- nanoCDR-X now annotates every distinct translated sequence (`DISTINCT_SEQUENCES`, in chunks of `--nanocdrx_chunk_size` sequences), not only the cluster representatives, and each cluster is reported with its most abundant sequence and the CDR3 of that sequence (`CLUSTER_CDR3`, `bin/cluster_cdr3.py`) instead of the representative chosen by CD-HIT, the longest sequence of the cluster. `nanocdrx/*_cdr3.tsv` gains the columns `cdr3_sequences`, `cluster_sequences`, `cluster_cdr3s`, `sequence_count` and `sequence_rule`, the CDR3 summary counts the sequences with a CDR3 and those with the CDR3 of their cluster, and `nanocdrx/*_cdr3_sequences.tsv` counts the sequences of every CDR3.
- The methods summary of the interactive report describes the translation actually used (IgBLAST or the in-house script).

- FLASH now runs with `-M 180` (maximum expected overlap 180 bp instead of the default 65 bp), so that 2×300 read pairs over a VHH amplicon, which overlap by more than 65 bp, are merged.

## 2.0.0 - 2026-10-27

Second major release focused on repertoire analysis robustness, reporting refactor, ARM64 and container compatibility, and sustainability reporting.

### `Added`

- Replaced deprecated `getcdr3` path with `nanocdr-x` integration using `run_nanocdrx.py`, preserving pipeline I/O compatibility.
- Added CO2 footprint reporting with `nf-co2footprint` plugin and documentation for generated trace artifacts.
- Added support for remote CSV test input from bucket-based test data.
- Added `<sample>_cdr3_summary.tsv` to `NANOCDRX`, counting the cluster representatives excluded by length, excluded for non-standard residues, sent to nanoCDR-X, and with or without a CDR3.
- Added a sequence accounting table to the interactive report, and `report/sequence_accounting.tsv`: for each sample, the number of read pairs, merged reads, translated sequences, clustered sequences, clusters, annotated representatives and distinct CDR3s, with the sequences lost between two steps and the reason. The counts are read from the Cutadapt reports, the translation logs, the cluster sizes and the nanoCDR-X summaries, and the report flags neighbouring counts that do not agree.

### `Changed`

- Refactored reporting by introducing `repertoire_report` subworkflow and hybrid reporting integration.
- Parameterized CD-HIT and renamed report stage to `AGGREGATE_STATS` for clearer module semantics.
- `CDHIT_CDHIT`, the slowest step of the pipeline, uses up to 16 CPUs, capped by `check_max` and the resource limits of the profile: with `-g 1 -det 1` the clusters no longer depend on the number of threads.
- `CDHIT_CDHIT` runs with `-g 1`, which puts each sequence in the cluster of its most similar representative instead of the first one found above the identity threshold, as in Deschaght et al. 2017. The clusters and their representatives are unchanged; the cluster sizes change (on the llama `before` sample, Shannon 6.372 with the previous setting, 6.644 with `-g 1`).
- Updated pipeline ownership references from `nf-core` to `lescailab` metadata where applicable.
- `run_nanocdrx.py` writes every cluster representative to `<sample>_cdr3.tsv` exactly once, with the new statuses `cdr3-too-long`, `excluded-length` and `excluded-nonstandard`. Representatives containing non-standard residues are now excluded instead of having those residues deleted, which shortened their CDR3.
- `run_nanocdrx.py` calls `predict_cdrs` once per sample instead of once per 500 sequences.
- `NANOTRANSLATE` is faster and uses less memory: the start and end motifs are built from their amino acids instead of being listed one by one, each motif is searched once, reads are processed in groups instead of being loaded all at once, and the script uses the CPUs assigned by Nextflow instead of all those of the machine. The output is unchanged (verified byte by byte on two llama samples and an alpaca subset).
- Redesigned the interactive report page (`nanorepertoire_report.html`) without changing its data: each sample keeps one colour across all figures, from a palette checked for colour blindness (a single colour above eight samples, without legends); light and dark themes; the Top-10 clusters are one ranked list per sample with the share of its clustered sequences; the identity histograms share their bins; the CDR3 boundary offsets have one panel per terminus. Plotly.js is embedded in the page when the plotly package is installed, as in the module container, so the report opens without a network connection; `plotly=6.7.0` is added to the conda environment of `NANOREPERTOIRE_REPORT`.
- The interactive report cites every tool and method it names (Cutadapt, FLASH, nanoCDR-X, IMGT, Green Algorithms), no longer attributes its cluster size classes to Deschaght et al. 2017, and says where the execution and CO₂ reports are; `CITATIONS.md` lists nf-co2footprint and Green Algorithms.

### `Fixed`

- Fixed the Quarto report (`AGGREGATE_STATS`) stopping on samples whose names are digits only, for example `101` and `102`: the `ID` column of the sample metadata was read as a number while the `Sample` column, read from the file names, is text, and the two could not be joined. `ID` is now read as text, which also keeps leading zeros (`007`), and the module test renders the report with numeric sample names.
- Fixed the full-pipeline test failing with the conda profile, which the CI runs on the pull requests towards `master`, for three reasons that had nothing to do with the pipeline's own output. The snapshot held the version of the interpreters, which depends on the profile (the containers ship Python 3.9.1 and 3.14.4 and Quarto 1.4.550, the conda environments solve to Python 3.9.23, 3.11.18 and 3.12.16): these versions are now replaced by a fixed word before the comparison, and each module's own test still checks the version of its tools. The snapshot also held the names of the static plots MultiQC exports, which MultiQC writes only when its environment can: the three folders are still listed, their files are not. Last, the snapshot still recorded the pipeline as `v1.0.0`, from before the version was set to 3.0.0.
- Fixed the Quarto report (`AGGREGATE_STATS`) failing with the conda profile while compiling the theme of the report (`color.red() is no longer supported`): the environment did not pin `dart-sass`, and the version conda installs (2.1.0) has removed the colour functions the theme of Quarto 1.8.27 uses. `dart-sass` is pinned to 1.99.0, the last version before that change.
- Fixed `NANOTRANSLATE` writing translations with a tail after framework 4: when the `TVSS` 7 residues after `WG.G` differed by one residue (for example `WGQGTQVTVAS`), the translation ran on to the next exact `TVSS` of the read. Because CD-HIT makes the longest sequence of a cluster its representative, these few translations became the representatives of large clusters, and nanoCDR-X read on them a CDR3 running into framework 4 or none at all (in the llama `after` sample, 55 such translations were the representatives of the clusters holding 69.9% of the sequences). The VHH now ends at its first framework 4 (`[WR]G.GTQV`, `WGQ.TQV`, or at most two residues away from `WGQGTQV`) when it is followed by a `TVSS` with at most one substitution; translations longer than 150 residues (two VHH joined, also the nanoCDR-X limit) and translations running on for more than two residues after a complete framework 4 are discarded and counted in the translation log. On the llama `before` sample, the sequences whose cluster representative gets a CDR3 that runs into framework 4 or is shorter than three residues fall from 24.5% to 0.59%.
- Fixed `NANOCDRX` silently discarding whole 500-sequence batches: a single sequence longer than 150 residues, the input length of the nanoCDR-X model, made `predict_cdrs` fail on its batch, and the failure was ignored. The length filter is now 70-150 residues, and a failing or incomplete `predict_cdrs` run stops the step with an error.
- Fixed CDR3s longer than 50 residues being labelled `non-unique`.
- Fixed the nanoCDR-X version recorded in `versions.yml`, which was read from a `--version` option that `predict_cdrs` does not have.
- Fixed `NANOTRANSLATE` discarding merged reads that hold the VHH on the reverse strand, as half of the reads of a non-directional library do: when the start or end motif is missing on the forward strand, the reverse complement is searched too. The translation log reports how many reads were reverse-complemented.
- Fixed translations containing undetermined residues (`X`, from codons with an `N`) being kept: they are now discarded and counted in the translation log, like those with a stop codon. Reads with many `X` formed spurious singleton clusters.
- Fixed `FLASH` writing the merged reads in a different order on every run when it used more than one thread, which changed the read numbering of `RENAME` and the CD-HIT clusters between runs of the same data. FLASH now runs with `-t 1`, the setting its manual gives for deterministic output.
- Fixed the CD-HIT clusters depending on the number of threads and on the memory limit: with more than one thread CD-HIT assigns some sequences to different clusters depending on the thread count, and slightly differently on every run. `CDHIT_CDHIT` now uses CD-HIT 4.8.1 built from the reproducible branch of [lescailab/cdhit](https://github.com/lescailab/cdhit/tree/reproducible) (package `lescailab::cd-hit`), which adds the `-det` option, and runs with `-g 1 -det 1`: on the two llama samples the clusters are identical byte by byte with 1, 2, 4, 8 and 16 threads and with different memory limits, on macOS and on Linux. The `-T 0` and `-M 16000` options set in `conf/modules.config` had no effect, because the module appends its own `-T` and `-M`, and were removed.
- Fixed `NANOTRANSLATE` cutting the VHH at the first `TVSS` of the read when that motif also occurs inside the VHH (in a CDR or framework 3): the end is now the first in-frame `TVSS` that starts 7 residues after the tryptophan of `WG.G`, its position in the IMGT germline; when no `TVSS` is in that position the first one is kept, as before.
- Fixed `NANOTRANSLATE` discarding VHH whose first three residues or final `TVSS` differ by one amino acid from the start and end motifs (for example `QVR`, `QGQ`, `TVSA`, `IVSS`): reads with no exact motif on either strand are searched again in the six reading frames with anchors that tolerate one substitution, confirmed by residues conserved in the IMGT alpaca germline (the FR1 cysteine, the second cysteine and the `WG.G` motif of framework 4). The rescued reads are counted in the translation log and listed in a `.rescued` file next to `.notfound` and `.outframe`.
- Fixed an 11-nt end motif in `NANOTRANSLATE` (`CTGTTAGCTCA`, a truncated encoding of `TVSS`): it never matched its intended `ACTGTTAGCTCA` and could match elsewhere in a read, leaving the VHH region out of frame. All end motifs are now the 12-nt encodings of `TVSS`.
- The aggregated tables and the Quarto report list the samples sorted by name, instead of in the order in which the samples finished clustering.
- Fixed the nf-co2footprint reports being written in the launch directory: they are now written in `pipeline_info/`, next to the Nextflow execution reports, and listed in `docs/output.md`.
- Fixed the software versions report, which listed only FastQC and the reports: the versions of the `FASTQ_TO_FASTA` and `FASTA_CLUSTERING` steps were never collected. Also fixed the seqtk version recorded by `RENAME` and removed the pandas and plotly versions from `NANOREPERTOIRE_REPORT`, which does not use them.
- Improved Docker compatibility on Apple Silicon and fixed ARM64 Wave container handling for report rendering.
- Fixed resource-limit guard logic (`check_max`) and conda channel checks for Nextflow `25.10.4` + micromamba.
- Addressed nf-core compliance and linting issues across templates/modules/subworkflows.
- Fixed `AGGREGATE_STATS` writing `null` as the sample ID in `sampledata.tsv`: it read the key `sampleID`, which is never set (the sample name is `meta.id`), so the sample metadata never joined the clusters and individual, immunisation and boost were `NA` in every row of `cdr3_boost_overview_table.tsv`. Samplesheet columns left empty are now written as `NA` instead of `[]`. The alignment and tree step of the Quarto report, which the fix made run on every sample with metadata, now runs only with `--calculate_tree`, which already controlled the drawing of the trees.
- Fixed the methods text of both reports, which described FLASH with a 300 bp maximum overlap (the pipeline uses the FLASH defaults) and the translation with the old fixed motifs `ATGGCACAG` and `ACCGTCTCCTCA`; it now describes the current start and end motifs, the framework-4 end rule and the rescue with tolerant anchors. The Quarto report quotes the CD-HIT identity threshold and word size of the run instead of a fixed 0.9, and no longer prints debugging lines, a sentence left from development and two unfinished sections.
- Fixed the cluster size plot of the Quarto report, which drew only part of the clusters: its axes were fixed at 0-500 members and 0-5,000 clusters, and ggplot2 silently drops what falls outside, so the bar of the clusters with 1-8 members and every cluster above 500 members were never drawn (542 of 4,194 clusters drawn for the June llama `after` sample). The plot now shows, on logarithmic axes, how many clusters have each size, and draws every cluster.
- Fixed `AGGREGATE_STATS` failing when the work directory is mounted with Fusion, as on Google Batch with the lab configuration: Quarto searches the folder of the report and every folder above it for a `_quarto.yml` project file, and the search fails at the root of the bucket (`Invalid argument (os error 22): stat '/fusion/gs/_quarto.yml'`), so no report was written. The report is now rendered in a local temporary folder and its outputs are copied back. The stylesheet `nibsc_report.css`, which the report never used and which was linked from a path of the machine launching the pipeline, is removed.
- Fixed the CDR3 boundary offsets plot of the interactive report, which drew one category per distinct offset: on large repertoires (153 distinct offsets on three alpaca) every bar was narrower than a pixel and the plot looked empty. Offsets from -3 to 3 keep a bar each and larger ones are grouped in four classes; the exact offsets are still written to `cdr3_boundary_offsets.tsv`.
- Fixed the Quarto report (`aggregate_stats/analysis_report.html`) showing no figures and no styling: the page linked them from an `analysis_report_files/` folder that the pipeline does not publish. The page now embeds its figures, styles and scripts (`embed-resources: true`).
- Fixed `NANOTRANSLATE` writing empty translations and fragments as translated VHH. When a read's first end motif came before its first start motif, the region between them was empty and an empty sequence was written; the end motif is now searched after the start, so such reads are tried on the other strand and with the tolerant anchors like any read without an end. Translations shorter than 70 residues (primer dimers such as `MAQVTVSS`, and fragments ending on a `TVSS` inside the VHH or starting at an `LQL` of framework 3) are now discarded and counted in the translation log. CD-HIT used to drop the empty and 8-residue translations, which is why a few translated sequences were missing from the clusters.
- Fixed the "Unique CDR3 Sequences – Distinct paratopes" card of the interactive report, which summed the distinct CDR3s of each sample and so counted a CDR3 found in several samples once per sample: it now counts the distinct CDR3s of all samples, and is labelled "Distinct CDR3 sequences". The card "Sequences with a called CDR3" counted cluster representatives, not sequences, and is now labelled "Representatives with a CDR3". The descriptions of the CDR3 panels say that they count each distinct CDR3 of a sample once, whatever the size of its cluster.
- Fixed the interpretation of cluster sizes in the reports. The interactive report described clusters with at least 5 members as B-cell lineages that had undergone antigen-driven somatic expansion, clusters with at least 1000 members as prime candidates for high-affinity nanobodies and the largest clusters as the most affinity-matured binders, and the Quarto report stated that it showed which lineages were affinity matured. The reports now list the possible causes of a large cluster (clonal expansion, a selection step such as phage display panning, transcript abundance, PCR bias, repeated sequencing of the same molecule), which they cannot tell apart, and state that cluster size does not measure binding affinity. Statements on CDR3 length classes, loop shapes and amino acid composition that no cited source supported are removed. The citation of Spinelli et al. 2022, whose DOI does not resolve, is removed, and the CDR3 length comparison now reports the values of Mitchell & Colwell 2018; the citations of Desmyter et al. 2002 and Muyldermans 2013, given with DOIs that do not resolve, are removed. The class of clusters with fewer than 5 members is labelled "1–4 members" instead of "Singletons (<5)".

### `Dependencies`

- Updated nf-core template baseline to `nf-core/tools 3.4.1`.
- Updated module set and subworkflows to newer nf-core revisions.
- Added `nf-co2footprint@1.0.0-beta` plugin.
- Updated Plotly-related container setup for reporting components.
- Aligned the container images with the conda environments: cutadapt 4.9, seqtk 1.4 and biopython 1.78 for every container engine, so that all profiles run the same tool versions.

### `Deprecated`

- Deprecated legacy `getcdr3`-driven CDR3 extraction path in favor of `nanocdr-x`.
- Removed the unused `GETCDR3` module and its test.
- Removed `bin/getcdr3.py`, used only by the removed `GETCDR3` module.

## 1.0.0 - 2025-10-17 Alpaca Lypse

Initial release of nf-core/nanorepertoire, created with the [nf-core](https://nf-co.re/) template.

### `Added`

### `Fixed`

No fixes in this initial release

### `Dependencies`

- Uses `nf-schema@2.1.x` plugin for parameter schema validation
- Standardizes container registries on `quay.io`
- Requires Nextflow ≥ 24.10.5

### `Deprecated`

No deprecations in this release

# IgBLAST references of the alpaca

Germline references used by `IGBLASTN` when `--translation igblast` (the default), built by
`assets/igblast/build_references.py` from IMGT/GENE-DB release 202649-1 (see `imgt/BUILD_INFO`):

    PATH=<folder with makeblastdb>:$PATH python3 assets/igblast/build_references.py assets/igblast/alpaca

- `imgt/`: the IGHV, IGHD and IGHJ alleles of the alpaca (_Vicugna pacos_) downloaded from IMGT/GENE-DB
  (functional, ORF and in-frame pseudogene alleles; V genes with the IMGT gaps), the release and the
  makeblastdb version.
- `databases/imgt_alpaca_ighv`, `imgt_alpaca_ighd`, `imgt_alpaca_ighj`: the same alleles without gaps,
  as FASTA files and BLAST databases (`-germline_db_V`, `-germline_db_D`, `-germline_db_J`).
- `igdata/internal_data/alpaca/`: the V database and the FR1, CDR1, FR2, CDR2 and FR3 boundaries of each
  V allele (`alpaca.ndm.imgt`), computed from the IMGT gapped sequences; IgBLAST reads them through
  `IGDATA` with `-organism alpaca`.
- `igdata/optional_file/alpaca_gl.aux`: the coding frame of each J allele and the end of the CDR3,
  the nucleotide before the J-TRP codon of the WGxG motif.

The germline sequences come from IMGT®, the international ImMunoGeneTics information system®
(https://www.imgt.org; Giudicelli et al. 2005, doi: 10.1093/nar/gki010), distributed under the
Creative Commons Attribution 4.0 licence (CC BY 4.0).

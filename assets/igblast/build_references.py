#!/usr/bin/env python3
"""Build the IgBLAST germline references of the alpaca from IMGT/GENE-DB.

Run once by the developers; its outputs are committed in assets/igblast/alpaca/ and used by the
IGBLASTN module, so that every run of the pipeline uses the same references whatever the current
IMGT release.

1. Downloads from IMGT/GENE-DB the IGHV, IGHD and IGHJ genes of Vicugna pacos (query 7.1: functional,
   ORF and in-frame pseudogene alleles, nucleotide sequences, V genes with the IMGT gaps), the same
   query Immcantation uses for the species it supports (scripts/fetch_imgtdb.sh), and the IMGT
   release number. The downloads are kept in imgt/.
2. Writes the germline FASTA files (allele name only in the header, no gaps) and builds their BLAST
   databases with makeblastdb, as IgBLAST expects for -germline_db_V/D/J (database format 4, the
   smallest, read by IgBLAST 1.22.0).
3. Writes the two annotation files IgBLAST needs for a species it does not ship:
   - igdata/internal_data/alpaca/alpaca.ndm.imgt: for each V allele, the first and last nucleotide
     (1-based, on the sequence without gaps) of FR1, CDR1, FR2, CDR2 and FR3, from the IMGT gapped
     sequence (IMGT unique numbering: FR1 codons 1-26, CDR1 27-38, FR2 39-55, CDR2 56-65, FR3 66-104),
     then the chain type and the coding frame (0);
   - igdata/optional_file/alpaca_gl.aux: for each J allele, the coding frame (0-based, from the
     "codon start" field of IMGT), the chain type and the last nucleotide of the CDR3 (0-based), i.e.
     the one before the codon of the J-TRP of the J-region motif WGxG. An allele without WGxG in
     frame (IGHJ1*01, an ORF) gets the J-TRP at the distance from its 3' end found in most J alleles
     (34 nucleotides: W, G, x, G, then 7 codons to TVSS and one nucleotide; IGHJ5*01 is shorter at 3').
   with the V database also in igdata/internal_data/alpaca/alpaca_V, where IgBLAST looks for it.

Requirements: Python 3 (standard library only) and makeblastdb (BLAST+) on the PATH.
Usage: build_references.py <output folder>      e.g. build_references.py assets/igblast/alpaca
"""

import collections
import http.cookiejar
import os
import re
import subprocess
import sys
import urllib.request

SPECIES = "Vicugna+pacos"
ORGANISM = "alpaca"
GENEDB = "https://www.imgt.org/genedb/GENElect?query=7.1+{gene}&species={species}"
RELEASE = "https://www.imgt.org/download/GENE-DB/RELEASE"
# IMGT unique numbering, in codons: last codon of FR1, CDR1, FR2, CDR2 and FR3 (2nd-CYS, 104)
REGION_ENDS = (26, 38, 55, 65, 104)


def download(url, opener):
    with opener.open(url) as response:
        return response.read().decode("utf-8")


def parse_genedb(page):
    """Return [(header fields, sequence)] from the FASTA block of an IMGT/GENE-DB result page."""
    records = []
    for line in page.splitlines():
        line = line.strip()
        if line.startswith(">"):
            records.append((line[1:].split("|"), []))
        elif records and re.fullmatch(r"[acgtn.]+", line):
            records[-1][1].append(line)
    return [(fields, "".join(parts)) for fields, parts in records]


def v_regions(gapped):
    """1-based (start, end) of FR1, CDR1, FR2, CDR2 and FR3 on the V sequence without gaps."""
    regions, start = [], 0
    for codon in REGION_ENDS:
        end = codon * 3
        before = len(gapped[:start].replace(".", ""))
        inside = len(gapped[start:end].replace(".", ""))
        regions.append((before + 1, before + inside))
        start = end
    return regions


def j_trp(sequence, frame):
    """0-based position of the TGG of the WGxG motif of a J allele in its coding frame, or None."""
    for pos in range(frame, len(sequence) - 11, 3):
        codons = [sequence[pos + 3 * i:pos + 3 * i + 3] for i in range(4)]
        if codons[0] == "tgg" and codons[1][:2] == "gg" and codons[3][:2] == "gg":
            return pos
    return None


def j_cdr3_ends(records):
    """{allele: (frame, 0-based last CDR3 nucleotide)} of the J alleles."""
    frames = {fields[1]: int(fields[7]) - 1 for fields, _ in records}   # IMGT "codon start", 1-based
    trp = {fields[1]: j_trp(sequence, frames[fields[1]]) for fields, sequence in records}
    lengths = {fields[1]: len(sequence) for fields, sequence in records}
    from_end = collections.Counter(lengths[a] - pos for a, pos in trp.items() if pos is not None)
    (distance, alleles), *others = from_end.most_common()
    if others and others[0][1] == alleles:
        sys.exit(f"build_references.py: no prevailing distance of the J-TRP from the 3' end ({dict(from_end)})")
    print(f"J-TRP distance from the 3' end of the J alleles with WGxG: {dict(from_end)}")
    for allele, pos in trp.items():
        if pos is None:
            print(f"{allele}: no WGxG in frame, J-TRP set {distance} nucleotides before the 3' end")
            trp[allele] = lengths[allele] - distance
    return {allele: (frames[allele], pos - 1) for allele, pos in trp.items()}


def write_fasta(path, records):
    with open(path, "w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n{sequence}\n")


def makeblastdb(fasta, out):
    subprocess.run(["makeblastdb", "-parse_seqids", "-dbtype", "nucl", "-blastdb_version", "4",
                    "-in", fasta, "-out", out], check=True, stdout=subprocess.DEVNULL)


def main(outdir):
    for sub in ("imgt", "databases", f"igdata/internal_data/{ORGANISM}", "igdata/optional_file"):
        os.makedirs(os.path.join(outdir, sub), exist_ok=True)
    opener = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(http.cookiejar.CookieJar()))
    release = download(RELEASE, opener).strip()
    genes = {}
    for gene in ("IGHV", "IGHD", "IGHJ"):
        page = download(GENEDB.format(gene=gene, species=SPECIES), opener)
        records = parse_genedb(page)
        if not records:
            sys.exit(f"build_references.py: no {gene} sequence in the IMGT/GENE-DB answer")
        with open(os.path.join(outdir, "imgt", f"imgt_{ORGANISM}_{gene.lower()}_gapped.fasta"), "w") as handle:
            for fields, sequence in records:
                handle.write(">" + "|".join(fields) + "\n" + sequence + "\n")
        genes[gene] = records
    blast = subprocess.run(["makeblastdb", "-version"], check=True, capture_output=True, text=True)
    with open(os.path.join(outdir, "imgt", "BUILD_INFO"), "w") as handle:
        handle.write(f"IMGT/GENE-DB release {release}, species {SPECIES.replace('+', ' ')}, query 7.1\n"
                     f"{blast.stdout.splitlines()[0]}\n")

    for gene, records in genes.items():
        fasta = os.path.join(outdir, "databases", f"imgt_{ORGANISM}_{gene.lower()}")
        write_fasta(fasta, [(fields[1], sequence.replace(".", "")) for fields, sequence in records])
        makeblastdb(fasta, fasta)

    internal = os.path.join(outdir, "igdata", "internal_data", ORGANISM)
    write_fasta(os.path.join(internal, f"{ORGANISM}_V"),
                [(fields[1], sequence.replace(".", "")) for fields, sequence in genes["IGHV"]])
    makeblastdb(os.path.join(internal, f"{ORGANISM}_V"), os.path.join(internal, f"{ORGANISM}_V"))
    os.remove(os.path.join(internal, f"{ORGANISM}_V"))
    with open(os.path.join(internal, f"{ORGANISM}.ndm.imgt"), "w") as handle:
        for fields, sequence in genes["IGHV"]:
            bounds = [str(x) for region in v_regions(sequence) for x in region]
            handle.write("\t".join([fields[1]] + bounds + ["VH", "0"]) + "\n")

    with open(os.path.join(outdir, "igdata", "optional_file", f"{ORGANISM}_gl.aux"), "w") as handle:
        handle.write("# The allele, first coding frame start position, chain type, CDR3 stop.\n"
                     "# positions are 0-based\n\n")
        for allele, (frame, cdr3_end) in j_cdr3_ends(genes["IGHJ"]).items():
            handle.write(f"{allele}\t{frame}\tJH\t{cdr3_end}\n")
    print(f"IMGT/GENE-DB release {release}: " +
          ", ".join(f"{len(r)} {g} alleles" for g, r in genes.items()))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__.rsplit("Usage: ", 1)[1])
    main(sys.argv[1])

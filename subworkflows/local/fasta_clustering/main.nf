// this subworkflow use fasta file input to analyse and study cd loop of nanobodies
// modules to include in this subworkflow

include { CDHIT_CDHIT        } from '../../../modules/nf-core/cdhit/cdhit/main.nf'
include { READCDHIT          } from '../../../modules/local/readcdhit/main.nf'
include { DISTINCT_SEQUENCES } from '../../../modules/local/distinct_sequences/main.nf'
include { NANOCDRX           } from '../../../modules/local/nanocdrx/main.nf'
include { CLUSTER_CDR3       } from '../../../modules/local/cluster_cdr3/main.nf'
include { CDR3_FAMILIES      } from '../../../modules/local/cdr3_families/main.nf'

// main workflow
workflow FASTA_CLUSTERING {
    take:
    input // channel: [[id], translated FASTA]

    main:
    // define the channels that will be used to store the versions of the software

    ch_versions = Channel.empty()
    input_ch = input

    CDHIT_CDHIT(input_ch)
    ch_versions = ch_versions.mix(CDHIT_CDHIT.out.versions.first())

    READCDHIT(CDHIT_CDHIT.out.clusters)
    ch_versions = ch_versions.mix(READCDHIT.out.versions.first())

    // nanoCDR-X annotates every distinct translated sequence once, in chunks annotated in
    // parallel (zero-padded chunk numbers, so that the file names sort in chunk order)
    DISTINCT_SEQUENCES(input_ch)
    ch_versions = ch_versions.mix(DISTINCT_SEQUENCES.out.versions.first())

    ch_chunks = DISTINCT_SEQUENCES.out.fasta.flatMap { meta, fasta ->
        fasta.splitFasta(by: params.nanocdrx_chunk_size, file: true)
            .withIndex()
            .collect { chunk, i -> [ meta + [ chunk: String.format('%05d', i + 1) ], chunk ] }
    }
    NANOCDRX(ch_chunks)
    ch_versions = ch_versions.mix(NANOCDRX.out.versions.first())

    ch_cdr3_tables = NANOCDRX.out.tsv
        .map { meta, tsv -> [ meta.findAll { key, value -> key != 'chunk' }, tsv ] }
        .groupTuple(sort: { a, b -> a.name <=> b.name })

    // every sequence takes the CDR3 of its amino-acid sequence; each cluster is reported with
    // its most abundant sequence and the CDR3 of that sequence
    CLUSTER_CDR3(CDHIT_CDHIT.out.clusters.join(input_ch).join(ch_cdr3_tables))
    ch_versions = ch_versions.mix(CLUSTER_CDR3.out.versions.first())

    // families of similar CDR3s, from the CDR3 of every sequence
    CDR3_FAMILIES(CLUSTER_CDR3.out.sequences)
    ch_versions = ch_versions.mix(CDR3_FAMILIES.out.versions.first())

    emit:
    cluster = CDHIT_CDHIT.out.fasta // channel: [[id], [ fastq_merged ]]
    clusteread = READCDHIT.out.summaryonly // channel: [[id], [ fastq_renamed]]
    cdrpredicted = CLUSTER_CDR3.out.fasta
    cdrtsv = CLUSTER_CDR3.out.tsvonly
    cdrhistograms = CLUSTER_CDR3.out.histonly
    cdrsummary = CLUSTER_CDR3.out.summary // channel: [[id], [ cdr3_summary]]
    cdrsequences = CLUSTER_CDR3.out.sequences // channel: [[id], [ cdr3_sequences ]]
    families = CDR3_FAMILIES.out.families // channel: [[id], [ cdr3_families ]]
    versions = ch_versions // channel: [ versions.yml ]
}

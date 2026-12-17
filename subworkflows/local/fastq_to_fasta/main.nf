// this subworkflow prepares the inputs from fastq files and does the translation, in the meanwhile performs a fastqc
// modules to include in this subworkflow

include {CUTADAPT       } from '../../../modules/local/cutadapt/main.nf'
include {FLASH          } from '../../../modules/nf-core/flash/main.nf'
include {RENAME         } from '../../../modules/local/rename/main.nf'
include {NANOTRANSLATE  } from '../../../modules/local/nanotranslate/main.nf'
include {IGBLASTN       } from '../../../modules/local/igblastn/main.nf'
include {IGBLAST_TRANSLATE } from '../../../modules/local/igblast_translate/main.nf'


///Users/bagordo/Desktop/all/all_bioinformatics/nf-core-nanorepertoire/data/*_{1,2}_dummy2.fastq
// main workflow
workflow FASTQ_TO_FASTA {

    // with take we define the input channels
    take:
    input          // channel: [[id], [reads_forward, reads_reverse]]
    adapterfile    // channel: "adapter.fasta"
    igblast_refs   // path: folder of the IgBLAST references (used with params.translation = 'igblast')

    main:
    // define the channels that will be used to store the versions of the software

    ch_versions = Channel.empty()
    input_ch = input

    CUTADAPT(input_ch, adapterfile)
    ch_versions = ch_versions.mix(CUTADAPT.out.versions.first())

    FLASH(CUTADAPT.out.reads)
    ch_versions = ch_versions.mix(FLASH.out.versions.first())

    RENAME(FLASH.out.merged, single_end = true)
    ch_versions = ch_versions.mix(RENAME.out.versions.first())

    if (params.translation == 'nanotranslate') {
        // In-house translation with sequence motifs (bin/translate.py)
        NANOTRANSLATE(RENAME.out.renamed)
        ch_translated = NANOTRANSLATE.out.fasta
        ch_translog   = NANOTRANSLATE.out.log
        ch_versions   = ch_versions.mix(NANOTRANSLATE.out.versions.first())
    } else {
        // Translation with IgBLAST: the reads of each sample are split into chunks annotated in
        // parallel, then the IgBLAST tables of a sample are read in the order of the chunks
        // (zero-padded chunk numbers, so that the file names sort in that order)
        ch_chunks = RENAME.out.renamed.flatMap { meta, reads ->
            def chunks = reads.splitFastq(by: params.igblast_chunk_size, file: true, compress: true)
            // An empty merged file is split into no chunk at all, IgBLAST would never run for the sample and
            // the join below would drop it without a word: stop instead, naming the sample.
            if (!chunks) {
                error("No read pair of sample '${meta.id}' was merged by FLASH, so there is nothing to translate. " +
                      "Check the adapters (--adapterfile) and the read overlap of this sample.")
            }
            chunks.withIndex()
                .collect { chunk, i -> [ meta + [ chunk: String.format('%05d', i + 1) ], chunk ] }
        }
        IGBLASTN(ch_chunks, igblast_refs)
        ch_versions = ch_versions.mix(IGBLASTN.out.versions.first())

        ch_airr = IGBLASTN.out.airr
            .map { meta, airr -> [ meta.findAll { key, value -> key != 'chunk' }, airr ] }
            .groupTuple(sort: { a, b -> a.name <=> b.name })
        IGBLAST_TRANSLATE(RENAME.out.renamed.join(ch_airr))
        ch_translated = IGBLAST_TRANSLATE.out.fasta
        ch_translog   = IGBLAST_TRANSLATE.out.log
        ch_versions   = ch_versions.mix(IGBLAST_TRANSLATE.out.versions.first())
    }

    // defining the output channels that the workflow will
    emit:
    // emitted channels
    trimmed_fastq = CUTADAPT.out.reads              // channel: [[id], [reads_forward, reads_reverse]]
    cutadaptlog   = CUTADAPT.out.log                // channel: [[id], [ cutadapt_log]]
    merged        = FLASH.out.merged                // channel: [[id], [ fastq_merged ]]
    renamed       = RENAME.out.renamed              // channel: [[id], [ fastq_renamed]]
    translated    = ch_translated                   // channel: [[id], [ fasta]]
    translog      = ch_translog                     // channel: [[id], [ fastalog]]
    versions      = ch_versions                     // channel: [ versions.yml ]
}


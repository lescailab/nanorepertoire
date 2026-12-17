process IGBLASTN {
    tag "${meta.id}:${meta.chunk}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/igblast:1.22.0--h0bb26bb_2'
        : 'biocontainers/igblast:1.22.0--h0bb26bb_2'}"

    input:
    tuple val(meta), path(reads)   // one chunk of the merged reads (FASTQ, gzipped)
    path references                // folder with databases/ and igdata/ (see params.igblast_references)

    output:
    tuple val(meta), path('*.airr.tsv'), emit: airr
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.${meta.chunk}"
    """
    # IgBLAST reads FASTA: the header line without '@' and the sequence of every read
    gzip -cdf ${reads} | awk 'NR % 4 == 1 { print ">" substr(\$0, 2) } NR % 4 == 2 { print }' > reads.fasta

    export IGDATA=\$PWD/${references}/igdata
    igblastn \\
        -germline_db_V ${references}/databases/imgt_alpaca_ighv \\
        -germline_db_D ${references}/databases/imgt_alpaca_ighd \\
        -germline_db_J ${references}/databases/imgt_alpaca_ighj \\
        -auxiliary_data ${references}/igdata/optional_file/alpaca_gl.aux \\
        -organism alpaca \\
        -query reads.fasta \\
        -num_threads ${task.cpus} \\
        -outfmt 19 \\
        ${args} \\
        > ${prefix}.airr.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        igblast: \$(igblastn -version | sed -n 's/^igblastn: //p')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.${meta.chunk}"
    """
    touch ${prefix}.airr.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        igblast: 1.22.0
    END_VERSIONS
    """
}

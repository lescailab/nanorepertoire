process IGBLAST_TRANSLATE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/biopython:1.78'
        : 'biocontainers/biopython:1.78'}"

    input:
    tuple val(meta), path(reads), path(airr)   // merged reads and their IgBLAST tables, in the order of the chunks

    output:
    tuple val(meta), path('*_AA_translated.fasta'), emit: fasta
    tuple val(meta), path('*_AA_translated.fasta.log'), emit: log
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    igblast_translate.py \\
        ${reads} \\
        ${prefix}_AA_translated.fasta \\
        ${airr}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}

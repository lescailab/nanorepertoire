process CLUSTER_CDR3 {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/biopython:1.78'
        : 'biocontainers/biopython:1.78'}"

    input:
    tuple val(meta), path(clusters), path(translated), path(cdr3_tables)   // CD-HIT .clstr, translated FASTA, nanoCDR-X tables of the distinct sequences

    output:
    tuple val(meta), path('*_cdr3.tsv'), emit: tsv
    tuple val(meta), path('*_cdr3.hist'), emit: hist
    tuple val(meta), path('*_cdr3.fasta'), emit: fasta
    tuple val(meta), path('*_cdr3_summary.tsv'), emit: summary
    tuple val(meta), path('*_cdr3_sequences.tsv'), emit: sequences
    path '*_cdr3.tsv', emit: tsvonly
    path '*_cdr3.hist', emit: histonly
    path 'versions.yml', emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cluster_cdr3.py assign ${clusters} ${translated} ${prefix} ${cdr3_tables}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}

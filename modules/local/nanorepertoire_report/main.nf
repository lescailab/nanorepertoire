process NANOREPERTOIRE_REPORT {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/plotly:4.14.3--py_0' :
        'community.wave.seqera.io/library/pip_plotly:d3e69b73a405fb83' }"

    input:
    path clustercounts
    path cdrcounts
    path cdrhists
    path clusterbig
    path fastaseq
    path cutadapt_logs
    path translation_logs
    path cdr3_summaries
    path cdr3_sequences
    path cdr3_families

    output:
    path "*.html", emit: report
    path "cdr3_boundary_qc.tsv", emit: boundary_qc
    path "cdr3_boundary_offsets.tsv", emit: boundary_offsets
    path "sequence_accounting.tsv", emit: accounting
    path "cdr3_rarefaction.tsv", emit: rarefaction
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "nanorepertoire_report"
    """
    nanorepertoire_report.py \\
        --clustercounts ${clustercounts} \\
        --cdrcounts ${cdrcounts} \\
        --cdrhists ${cdrhists} \\
        --clusterbig ${clusterbig} \\
        --fastaseq ${fastaseq} \\
        --cutadapt-logs ${cutadapt_logs} \\
        --translation-logs ${translation_logs} \\
        --cdr3-summaries ${cdr3_summaries} \\
        --cdr3-sequences ${cdr3_sequences} \\
        --cdr3-families ${cdr3_families} \\
        --family-identity ${params.cdr3_family_identity} \\
        --family-min-length ${params.cdr3_family_min_length} \\
        --identity-threshold ${params.cdhit_identity * 100} \\
        --word-size ${params.cdhit_word_size} \\
        --output ${prefix}.html \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}

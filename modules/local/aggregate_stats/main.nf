process AGGREGATE_STATS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-biostrings_bioconductor-genomicfeatures_bioconductor-ggtree_bioconductor-gviz_pruned:d368c94e0967e319' :
        'community.wave.seqera.io/library/bioconductor-biostrings_bioconductor-genomicfeatures_bioconductor-ggtree_bioconductor-gviz_pruned:fdfe24a734a90d8f' }"

    input:
    path report
    path loop_tree
    path clustersummaries
    path cdr3histograms
    path cdr3tables
    val  metadata

    output:
    path '*.RData', emit: rdata
    path '*.html', emit: report
    path 'cdr3_boost_overview_table.tsv', emit: results
    path 'sampledata.tsv', emit: sampledata
    path 'clustercounts.csv', emit: clustercounts
    path 'cdrcounts.csv', emit: cdrcounts
    path 'cdrhists.csv', emit: cdrhists
    path 'clusterbig.csv', emit: clusterbig
    path 'fastaSeq.csv', emit: fastaseq
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def clusterList = clustersummaries.join(',')
    def histoList = cdr3histograms.join(',')
    def tableList = cdr3tables.join(',')
    // One line per sample; the sample name is meta.id. Columns left out of the samplesheet
    // arrive as null or as an empty list and are written as NA, which R reads as missing.
    def sampleRows = metadata.collect { map ->
        def fields = [map.id, map.individualID, map.immunisation, map.boost].collect { value ->
            (value == null || value == [] || value.toString().trim() == '') ? 'NA' : value
        }
        "echo '${fields.join('\t')}' >> sampledata.tsv"
    }.join('\n')

    """
    # Create sampledata.tsv within the task execution context
    echo "ID\tindividual\timmunisation\tboost" > sampledata.tsv
    ${sampleRows}

    # Quarto looks for a _quarto.yml project file in the folder of the document and in every folder
    # above it. In a work directory mounted with Fusion it reaches /fusion/gs, where the lookup fails
    # with "Invalid argument", so the report is rendered in a local temporary folder and its outputs
    # are copied back.
    render_dir=\$(mktemp -d)
    cp -L * "\$render_dir"/
    (
        cd "\$render_dir"
        quarto render analysis_report.qmd \\
            -P clusterList:'${clusterList}' \\
            -P histoList:'${histoList}' \\
            -P tableList:'${tableList}' \\
            -P sampleData:'sampledata.tsv' \\
            -P sizeThreshold:'${params.cluster_size_threshold}' \\
            -P cdhitIdentity:'${params.cdhit_identity}' \\
            -P cdhitWordSize:'${params.cdhit_word_size}' \\
            -P loopFile:'loop_tree.qmd' \\
            -P calcTree:'${params.calculate_tree}' \\
            -P translation:'${params.translation}' \\
            --output '${report.baseName}.html'
    )
    cp "\$render_dir"/*.RData "\$render_dir"/*.html "\$render_dir"/*.csv "\$render_dir"/cdr3_boost_overview_table.tsv .
    rm -rf "\$render_dir"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
END_VERSIONS
    """
}

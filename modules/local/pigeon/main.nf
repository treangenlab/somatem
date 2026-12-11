process PIGEON {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.output_dir}/pigeon/${meta.id}" }, mode: 'copy', pattern: "*.{html,json}"

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gfa), path(assembly), path(info), path(bins, stageAs: "bins/*")

    output:
    tuple val(meta), path("${prefix}_report.html")     , emit: report
    tuple val(meta), path("${prefix}_metrics.json")    , emit: metrics
    path "versions.yml"                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    
    """
    # Run pigeon analysis
    pigeon.py \\
      --gfa ${gfa} \\
      --assembly ${assembly} \\
      --contig-paths ${info} \\
      --bins_dir bins/ \\
      --outdir ./ \\
      --sample-id "${meta.id}" \\
      $args

    # Append prefix to outputs
    cp "report.html" "${prefix}_report.html"
    cp "novel_metrics.json" "${prefix}_metrics.json"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigeon: "1.0.0"
        sourmash: \$(sourmash --version 2>&1 | sed 's/sourmash //' | head -1)
        gfatools: \$(gfatools version 2>&1 | tail -n1 | sed 's/gfatools: //' || echo "unknown")
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    mkdir -p ${prefix}
    touch ${prefix}_report.html
    touch ${prefix}_metrics.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigeon: "1.0.0"
        sourmash: "4.8.6"
        gfatools: "0.5"
        python: "3.11.0"
    END_VERSIONS
    """
}
process SEMIBIN_SINGLEEASYBIN {
    tag "$meta.id"
    label 'process_medium'

    publishDir { "${params.output_dir}/binning/semibin2/${meta.id}" }, mode: 'copy', pattern: "*/**"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/semibin:2.2.0--pyhdfd78af_0':
        'biocontainers/semibin:2.2.0--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(fasta), path(bam)

    output:
    tuple val(meta), path("${prefix}/*.csv")              , emit: csv, optional: true
    tuple val(meta), path("${prefix}/*.h5")               , emit: model, optional: true
    tuple val(meta), path("${prefix}/*.tsv")              , emit: tsv, optional: true
    tuple val(meta), path("${prefix}/output_bins/*.fa.gz"), optional: true, emit: output_fasta
    path "versions.yml", emit: versions
    tuple val(meta), path("versions.yml"), path("binning_details.json"), emit: provenance

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ""
    prefix    = task.ext.prefix ?: "${meta.id}"
    """

    SemiBin2 \\
        $args \\
        single_easy_bin \\
        --input-fasta ${fasta} \\
        --input-bam ${bam} \\
        --output ${prefix} \\
        -t $task.cpus \\
        $args2

    cat <<'END_DETAILS' > binning_details.json
    ${groovy.json.JsonOutput.toJson([parameters: [args: args, args2: args2, threads: task.cpus, sample_environment: params.sample_environment, semibin2_seed: params.semibin2_random_seed]])}
    END_DETAILS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        SemiBin: \$( SemiBin2 --version )
    END_VERSIONS
    """
    stub:
    prefix    = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/{contig_bins,recluster_bins_info}.tsv
    touch ${prefix}/{data,data_split}.csv
    mkdir ${prefix}/output_bins
    touch ${prefix}/output_bins/SemiBin_{0,1,2,3}.fa
    gzip  ${prefix}/output_bins/SemiBin*

    echo '{"parameters": {"semibin2_seed": 42}}' > binning_details.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        SemiBin: \$( SemiBin2 --version )
    END_VERSIONS
    """
}

process MULTI_BINNER {
    tag "$meta.id"
    label 'process_high'

    conda "${projectDir}/modules/local/pigeon/iterate/environment.yml"
    publishDir { "${params.output_dir}/binning/multi_binner/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(assembly), path(bam)

    output:
    tuple val(meta), path("consensus/*_DASTool_bins/*.{fa,fna,fasta,fa.gz,fna.gz,fasta.gz}"), optional: true, emit: bins
    tuple val(meta), path("candidates/*/{semibin2/output_bins,metabat2_bins,vamb/bins}/*"), optional: true, emit: candidates
    tuple val(meta), path("candidates/metabat2/metabat2.depth.txt"), optional: true, emit: depth
    tuple val(meta), path("consensus/*", type: 'file'), optional: true, emit: consensus_tables
    tuple val(meta), path("candidate_contigs.tsv"), emit: assignments
    tuple val(meta), path("command_log.tsv"), path("binners.log"), emit: logs
    tuple val(meta), path("versions.yml"), path("binning_details.json"), emit: provenance
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    set -o pipefail
    pigeon_iterate.py --mode multi_binner --outdir . \\
        --assembly "${assembly}" --bam "${bam}" --sample-id "${meta.id}" \\
        --workflow-process "${task.process}" --threads ${task.cpus} \\
        ${args} 2>&1 | tee binners.log
    """

    stub:
    """
    mkdir -p consensus/${meta.id}_DASTool_bins
    printf '%s\\n' '>${meta.id}_contig' 'ACGT' > consensus/${meta.id}_DASTool_bins/stub.fa
    touch candidate_contigs.tsv command_log.tsv binners.log
    echo '{"enabled_binners":["semibin2","metabat2","vamb"],"attempts":[],"consensus_tool":"dastool","consensus_executed":true}' > binning_details.json
    echo '"${task.process}":' > versions.yml
    """
}

process MAG_BINNING_RECORD {
    tag "$meta.id"
    label 'process_single'
    conda 'conda-forge::python=3.12'
    publishDir { "${params.output_dir}/binning/benchmark/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(assembly), path(bam), path(versions), path(details), path(bins, stageAs: 'bins/*'), path(metrics)
    val mode

    output:
    tuple val(meta), path("binning_run.json"), emit: manifest
    tuple val(meta), path("final_contigs.tsv"), emit: membership

    script:
    """
    mag_binning_record.py --sample "${meta.id}" --mode "${mode}" --assembly "${assembly}" \\
        --bam "${bam}" --versions "${versions}" --details "${details}" ${metrics ? '--evaluated' : ''}
    """
}

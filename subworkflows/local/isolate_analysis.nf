#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Long-read-first bacterial isolate analysis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Initial isolate workflow route:

      ONT/PacBio long reads
        -> Autocycler long-read subsampling
        -> multiple assemblies from each selected long-read assembler
        -> Autocycler consensus assembly
        -> final long-read-first assembly

      Optional hybrid polishing when params.hybrid_assembly is true:
        -> BWA short-read alignments for Polypolish
        -> Polypolish
        -> Pypolca --careful
        -> final polished hybrid assembly

    Expected input channel:
      tuple val(meta), path(long_reads)
      OR
      tuple val(meta), path(long_reads), path(short_reads_1), path(short_reads_2),
            val(expected_genome_size), val(species)
      For long-read-only assembly, short_reads_1 and short_reads_2 may be empty
      placeholders because they are only consumed when params.hybrid_assembly is true.

    Expected meta:
      meta.id is required.
      Optional meta.shortread_depth / meta.short_read_depth / meta.illumina_depth can be
      used to skip Pypolca below params.min_shortread_depth_for_pypolca.
----------------------------------------------------------------------------------------
*/

include { AUTOCYCLER_SUBSAMPLE }   from '../../modules/local/autocycler/subsample/main'
include { FLYE_AUTOCYCLER }        from '../../modules/local/flye/autocycler/main'
include { MYLOASM_AUTOCYCLER }     from '../../modules/local/myloasm/autocycler/main'
include { METAMDBG_AUTOCYCLER }    from '../../modules/local/metamdbg/autocycler/main'
include { CANU_AUTOCYCLER }        from '../../modules/local/canu/autocycler/main'
include { HIFIASM_AUTOCYCLER }     from '../../modules/local/hifiasm/autocycler/main'
include { AUTOCYCLER_CONSENSUS }   from '../../modules/local/autocycler/consensus/main'
include { BWA_MEM_FOR_POLYPOLISH } from '../../modules/local/bwa/mem_for_polypolish/main'
include { POLYPOLISH_FILTER }      from '../../modules/local/polypolish/filter/main'
include { POLYPOLISH_POLISH }      from '../../modules/local/polypolish/polish/main'
include { PYPOLCA }                from '../../modules/local/pypolca/main'
include { FASTA_FINALIZE }         from '../../modules/local/fasta/finalize/main'
include { KRAKEN2_KRAKEN2 }        from '../../modules/nf-core/kraken2/kraken2/main'
include { BAKTA_BAKTA }            from '../../modules/local/bakta/bakta/main'
include { BTYPER3 }                from '../../modules/local/btyper3/main'
include { CHECKM2_PREDICT }        from '../../modules/nf-core/checkm2/predict/main'
include { MOB_SUITE_DATABASE_INIT; MOB_SUITE_RECON } from '../../modules/local/mob_suite/recon/main'
include { SOMATEM_SUMMARY_REPORT as ISOLATE_ANALYSIS_SUMMARY_REPORT } from '../../modules/local/somatem_summary_report/main.nf'

workflow ISOLATE_ANALYSIS {

    take:
    ch_reads
    ch_bakta_db
    ch_kraken2_db
    ch_checkm2_db // value channel: path(db), reusable across samples/tasks
    // tuple val(meta), path(long_reads), path(short_reads_1), path(short_reads_2),
    //       val(expected_genome_size), val(species)

    main:
    ch_versions = channel.empty()

    def subsamples = params.autocycler_subsamples?.toString()
    if (!subsamples?.isInteger() || subsamples.toInteger() < 1) {
        error('--autocycler_subsamples must be a positive integer.')
    }

    def max_contigs = params.autocycler_max_contigs?.toString()
    if (!max_contigs?.isLong() || max_contigs.toLong() < 1 || max_contigs.toLong() > 4294967295L) {
        error('--autocycler_max_contigs must be a positive integer (1 to 4294967295).')
    }

    def min_assemblies = params.autocycler_min_assemblies?.toString()
    if (min_assemblies != null && (!min_assemblies.isLong() || min_assemblies.toLong() < 1 || min_assemblies.toLong() > 4294967295L)) {
        error('--autocycler_min_assemblies must be a positive integer (1 to 4294967295).')
    }

    def min_genome_fraction = params.autocycler_min_genome_fraction?.toString()
    if (!min_genome_fraction?.isDouble() || !(min_genome_fraction.toDouble() > 0 && min_genome_fraction.toDouble() <= 1)) {
        error('--autocycler_min_genome_fraction must be greater than 0 and at most 1.')
    }

    def supported_assemblers = ['flye', 'myloasm', 'metamdbg', 'canu', 'hifiasm']
    def assemblers = (params.autocycler_assemblers ?: '').toString().split(',')
        .collect { it.trim().toLowerCase() }.findAll { it }.unique()
    if (!assemblers || assemblers.any { !supported_assemblers.contains(it) }) {
        error("--autocycler_assemblers must be a comma-separated selection of: ${supported_assemblers.join(', ')}")
    }

    def flye_mode = (params.autocycler_flye_mode ?: params.flye_mode ?: 'nano-hq').replaceFirst(/^--/, '')
    // --flye_mode defaults to an ONT preset, so a PacBio run that leaves it there means HiFi.
    def pacbio_default = params.sequencing_technology == 'pacbio' && !params.autocycler_flye_mode && !flye_mode.startsWith('pacbio')
    def read_type = params.autocycler_read_type ?: (pacbio_default ? 'pacbio_hifi' : [
        'nano-hq': 'ont_r10', 'nano-raw': 'ont_r9', 'nano-corr': 'ont_r9',
        'pacbio-hifi': 'pacbio_hifi', 'pacbio-raw': 'pacbio_clr', 'pacbio-corr': 'pacbio_clr'
    ][flye_mode])
    if (!(read_type in ['ont_r10', 'ont_r9', 'pacbio_hifi', 'pacbio_clr'])) {
        error('--autocycler_read_type must be ont_r10, ont_r9, pacbio_hifi, or pacbio_clr.')
    }
    if (read_type in ['ont_r9', 'pacbio_clr'] && assemblers.any { it in ['myloasm', 'metamdbg', 'hifiasm'] }) {
        error('Myloasm, metaMDBG and Hifiasm require high-accuracy reads. For ONT R9 or PacBio CLR, select --autocycler_assemblers flye,canu.')
    }

    def hybrid_assembly = params.hybrid_assembly instanceof Boolean
        ? params.hybrid_assembly
        : (params.hybrid_assembly == null ? false : params.hybrid_assembly.toString().toBoolean())

    def run_btyper3 = params.run_btyper3 instanceof Boolean
        ? params.run_btyper3
        : (params.run_btyper3 == null ? true : params.run_btyper3.toString().toBoolean())

    ch_isolate_input = ch_reads.map { record ->
        def values = record instanceof List ? record : [record]
        if (values.size() == 2) {
            return tuple(values[0], values[1], '', '', '', '')
        }
        if (values.size() >= 6) {
            return tuple(values[0], values[1], values[2] ?: '', values[3] ?: '', values[4] ?: '', values[5] ?: '')
        }
        error("ISOLATE_ANALYSIS expects [meta, long_reads] or [meta, long_reads, short_reads_1, short_reads_2, genome_size, species].")
    }

    ch_kraken_reads = ch_isolate_input.map { meta, long_reads, short_reads_1, short_reads_2, genome_size, species ->
        def kraken_meta = meta.single_end == null ? meta + [single_end: true] : meta
        tuple(kraken_meta, long_reads)
    }

    KRAKEN2_KRAKEN2(
        ch_kraken_reads,
        ch_kraken2_db,
        params.kraken2_save_output_fastqs,
        params.kraken2_save_reads_assignment
    )
    ch_versions = ch_versions.mix(KRAKEN2_KRAKEN2.out.versions)

    ch_autocycler_input = ch_isolate_input.map { meta, long_reads, short_reads_1, short_reads_2, genome_size, species ->
        tuple(meta, long_reads, genome_size ?: params.autocycler_genome_size ?: '', species ?: '')
    }

    AUTOCYCLER_SUBSAMPLE(ch_autocycler_input)
    ch_versions = ch_versions.mix(AUTOCYCLER_SUBSAMPLE.out.versions)

    ch_subsampled_reads = AUTOCYCLER_SUBSAMPLE.out.reads.flatMap { meta, subsample_reads, genome_size_file, species ->
        def reads = subsample_reads instanceof List ? subsample_reads : [subsample_reads]
        reads.withIndex().collect { read, idx ->
            def subsample_meta = meta + [subsample_id: String.format('subsample_%02d', idx + 1)]
            tuple(subsample_meta, read, genome_size_file, species, read_type)
        }
    }

    ch_assemblies = channel.empty()
    if ('flye' in assemblers) {
        FLYE_AUTOCYCLER(ch_subsampled_reads)
        ch_assemblies = ch_assemblies.mix(FLYE_AUTOCYCLER.out.assembly)
        ch_versions = ch_versions.mix(FLYE_AUTOCYCLER.out.versions)
    }
    if ('myloasm' in assemblers) {
        MYLOASM_AUTOCYCLER(ch_subsampled_reads)
        ch_assemblies = ch_assemblies.mix(MYLOASM_AUTOCYCLER.out.assembly)
        ch_versions = ch_versions.mix(MYLOASM_AUTOCYCLER.out.versions)
    }
    if ('metamdbg' in assemblers) {
        METAMDBG_AUTOCYCLER(ch_subsampled_reads)
        ch_assemblies = ch_assemblies.mix(METAMDBG_AUTOCYCLER.out.assembly)
        ch_versions = ch_versions.mix(METAMDBG_AUTOCYCLER.out.versions)
    }
    if ('canu' in assemblers) {
        CANU_AUTOCYCLER(ch_subsampled_reads)
        ch_assemblies = ch_assemblies.mix(CANU_AUTOCYCLER.out.assembly)
        ch_versions = ch_versions.mix(CANU_AUTOCYCLER.out.versions)
    }
    if ('hifiasm' in assemblers) {
        HIFIASM_AUTOCYCLER(ch_subsampled_reads)
        ch_assemblies = ch_assemblies.mix(HIFIASM_AUTOCYCLER.out.assembly)
        ch_versions = ch_versions.mix(HIFIASM_AUTOCYCLER.out.versions)
    }

    ch_grouped_assemblies = ch_assemblies
        .map { meta, assembly -> tuple(meta.id, assembly) }
        // Release ready samples immediately; retain partial groups at channel close.
        // ponytail: ignored assembler tasks leave partial groups until the assembly
        // channel closes; per-task completion records would remove that remaining barrier.
        .groupTuple(by: 0, size: ((params.autocycler_subsamples ?: 4) as int) * assemblers.size(), remainder: true)
        .join(AUTOCYCLER_SUBSAMPLE.out.reads.map { meta, reads, genome_size_file, species ->
            tuple(meta.id, meta, genome_size_file)
        }, by: 0, remainder: true)
        .map { sample_id, assemblies, meta, genome_size_file ->
            tuple(meta, assemblies ?: [], genome_size_file)
        }

    AUTOCYCLER_CONSENSUS(ch_grouped_assemblies)
    ch_versions = ch_versions.mix(AUTOCYCLER_CONSENSUS.out.versions)

    def run_polypolish = hybrid_assembly && (params.run_polypolish instanceof Boolean
        ? params.run_polypolish
        : (params.run_polypolish == null ? true : params.run_polypolish.toString().toBoolean()))

    def run_pypolca = hybrid_assembly && (params.run_pypolca instanceof Boolean
        ? params.run_pypolca
        : (params.run_pypolca == null ? true : params.run_pypolca.toString().toBoolean()))

    if (hybrid_assembly) {
        ch_short_reads = ch_isolate_input
            .filter { meta, long_reads, short_reads_1, short_reads_2, genome_size, species ->
                def paired = short_reads_1 && short_reads_2
                if (!paired) {
                    log.warn "Paired short reads are missing for sample '${meta.id}'; retaining the validated long-read assembly."
                }
                return paired
            }
            .map { meta, long_reads, short_reads_1, short_reads_2, genome_size, species ->
                tuple(meta.id, meta, short_reads_1, short_reads_2, genome_size ?: '', species ?: '')
            }

        ch_autocycler_with_short_reads = AUTOCYCLER_CONSENSUS.out.assembly
            .map { meta, assembly -> tuple(meta.id, meta, assembly) }
            .join(ch_short_reads, by: 0)
            .map { sample_id, meta, assembly, read_meta, short_reads_1, short_reads_2, genome_size, species ->
                tuple(meta, assembly, short_reads_1, short_reads_2)
            }
    } else {
        ch_autocycler_with_short_reads = channel.empty()
        ch_short_reads = channel.empty()
    }

    if (hybrid_assembly && !run_polypolish && run_pypolca) {
        ch_polished_with_short_reads = AUTOCYCLER_CONSENSUS.out.assembly
            .map { meta, assembly -> tuple(meta.id, meta, assembly) }
            .join(ch_short_reads, by: 0)
            .map { sample_id, meta, assembly, read_meta, short_reads_1, short_reads_2, genome_size, species ->
                tuple(meta, assembly, short_reads_1, short_reads_2)
            }
    } else {
        ch_polished_with_short_reads = channel.empty()
    }

    if (!hybrid_assembly) {
        ch_polished_assembly = AUTOCYCLER_CONSENSUS.out.assembly
    } else if (!run_polypolish) {
        ch_polished_assembly = AUTOCYCLER_CONSENSUS.out.assembly
    }

    if (hybrid_assembly && run_polypolish) {
        BWA_MEM_FOR_POLYPOLISH(ch_autocycler_with_short_reads)
        ch_versions = ch_versions.mix(BWA_MEM_FOR_POLYPOLISH.out.versions)

        ch_polypolish_filter_input = BWA_MEM_FOR_POLYPOLISH.out.alignments.map { meta, assembly, alignments_1, alignments_2 ->
            tuple(meta, alignments_1, alignments_2)
        }

        POLYPOLISH_FILTER(ch_polypolish_filter_input)
        ch_versions = ch_versions.mix(POLYPOLISH_FILTER.out.versions)

        ch_polypolish_assembly = BWA_MEM_FOR_POLYPOLISH.out.alignments.map { meta, assembly, alignments_1, alignments_2 ->
            tuple(meta.id, meta, assembly)
        }

        ch_polypolish_filtered_alignments = POLYPOLISH_FILTER.out.alignments.map { meta, filtered_1, filtered_2 ->
            tuple(meta.id, meta, filtered_1, filtered_2)
        }

        ch_polypolish_polish_input = ch_polypolish_assembly
            .join(ch_polypolish_filtered_alignments, by: 0)
            .map { sample_id, meta, assembly, filter_meta, filtered_1, filtered_2 ->
                tuple(meta, assembly, filtered_1, filtered_2)
            }

        POLYPOLISH_POLISH(ch_polypolish_polish_input)
        ch_versions = ch_versions.mix(POLYPOLISH_POLISH.out.versions)
        ch_polished_assembly = POLYPOLISH_POLISH.out.assembly
    }

    if (hybrid_assembly && run_pypolca) {
        def min_shortread_depth = (params.min_shortread_depth_for_pypolca ?: 25) as double

        if (run_polypolish) {
            ch_polished_with_short_reads = ch_polished_assembly
                .map { meta, assembly -> tuple(meta.id, meta, assembly) }
                .join(ch_short_reads, by: 0)
                .map { sample_id, meta, assembly, read_meta, short_reads_1, short_reads_2, genome_size, species ->
                    tuple(meta, assembly, short_reads_1, short_reads_2)
                }
        }

        ch_pypolca_input = ch_polished_with_short_reads.filter { meta, assembly, short_reads_1, short_reads_2 ->
            def depth = meta.shortread_depth ?: meta.short_read_depth ?: meta.illumina_depth
            depth == null || (depth as double) >= min_shortread_depth
        }

        ch_skip_pypolca = ch_polished_with_short_reads
            .filter { meta, assembly, short_reads_1, short_reads_2 ->
                def depth = meta.shortread_depth ?: meta.short_read_depth ?: meta.illumina_depth
                depth != null && (depth as double) < min_shortread_depth
            }
            .map { meta, assembly, short_reads_1, short_reads_2 -> tuple(meta, assembly) }

        PYPOLCA(ch_pypolca_input)
        ch_versions = ch_versions.mix(PYPOLCA.out.versions)
        ch_final_candidate_assembly = PYPOLCA.out.assembly.mix(ch_skip_pypolca)
    } else {
        ch_final_candidate_assembly = ch_polished_assembly
    }

    if (hybrid_assembly && (run_polypolish || run_pypolca)) {
        // Keep the validated assembly when a sample's optional polishing fails.
        // Successful pairs flow immediately; unmatched originals flow at channel close.
        ch_final_candidate_assembly = AUTOCYCLER_CONSENSUS.out.assembly
            .map { meta, assembly -> tuple(meta.id, meta, assembly) }
            .join(ch_final_candidate_assembly.map { meta, assembly -> tuple(meta.id, assembly) }, by: 0, remainder: true)
            .map { sample_id, meta, original, polished ->
                if (polished == null) {
                    log.warn "Optional polishing did not finish for sample '${sample_id}'; retaining the validated assembly."
                }
                tuple(meta, polished ?: original)
            }
    }

    FASTA_FINALIZE(ch_final_candidate_assembly)
    ch_versions = ch_versions.mix(FASTA_FINALIZE.out.versions)

    CHECKM2_PREDICT(FASTA_FINALIZE.out.assembly, ch_checkm2_db)
    ch_versions = ch_versions.mix(CHECKM2_PREDICT.out.versions)

    MOB_SUITE_DATABASE_INIT(file(params.mob_suite_db ?: "${params.db_base_dir}/mob_suite").toString())
    ch_versions = ch_versions.mix(MOB_SUITE_DATABASE_INIT.out.versions)
    MOB_SUITE_RECON(FASTA_FINALIZE.out.assembly, MOB_SUITE_DATABASE_INIT.out.db)
    ch_versions = ch_versions.mix(MOB_SUITE_RECON.out.versions)

    ch_bakta_input = FASTA_FINALIZE.out.assembly.map { meta, assembly ->
        def bakta_meta = meta.sample_id == null ? meta + [sample_id: meta.id] : meta
        tuple(bakta_meta, assembly)
    }

    BAKTA_BAKTA(ch_bakta_input, ch_bakta_db, [], [])
    ch_versions = ch_versions.mix(BAKTA_BAKTA.out.versions)

    if (run_btyper3) {
        BTYPER3(BAKTA_BAKTA.out.fna)
        ch_versions = ch_versions.mix(BTYPER3.out.versions)
        ch_btyper3_results = BTYPER3.out.results
    } else {
        ch_btyper3_results = channel.empty()
    }

    ch_versions_for_report = ch_versions
    ch_isolate_report_files = KRAKEN2_KRAKEN2.out.report
        .mix(
            FASTA_FINALIZE.out.assembly,
            AUTOCYCLER_CONSENSUS.out.assembly,
            AUTOCYCLER_CONSENSUS.out.graph,
            AUTOCYCLER_CONSENSUS.out.selection,
            AUTOCYCLER_CONSENSUS.out.lengths,
            BAKTA_BAKTA.out.tsv,
            BAKTA_BAKTA.out.json,
            BAKTA_BAKTA.out.png,
            CHECKM2_PREDICT.out.checkm2_tsv,
            MOB_SUITE_RECON.out.contig_report,
            MOB_SUITE_RECON.out.mobtyper,
            MOB_SUITE_RECON.out.mge_report,
            MOB_SUITE_RECON.out.plasmids,
            ch_btyper3_results,
            ch_versions_for_report
        )

    ISOLATE_ANALYSIS_SUMMARY_REPORT(
        'isolate_analysis',
        'Isolate assembly, classification, annotation, and typing',
        channel.fromPath(params.input),
        ch_isolate_report_files.flatMap { item ->
            def report_file = item
            if (item instanceof Collection && item.size() >= 2) {
                report_file = item[1]
            }
            if (report_file instanceof Collection) {
                return report_file
            }
            return [report_file]
        }.collect().ifEmpty([])
    )
    ch_versions = ch_versions.mix(ISOLATE_ANALYSIS_SUMMARY_REPORT.out.versions)

    emit:
    assembly             = FASTA_FINALIZE.out.assembly
    autocycler_assembly  = AUTOCYCLER_CONSENSUS.out.assembly
    autocycler_graph     = AUTOCYCLER_CONSENSUS.out.graph
    autocycler_outdir    = AUTOCYCLER_CONSENSUS.out.outdir
    assembly_selection  = AUTOCYCLER_CONSENSUS.out.selection
    kraken2_report       = KRAKEN2_KRAKEN2.out.report
    bakta_tsv            = BAKTA_BAKTA.out.tsv
    bakta_json           = BAKTA_BAKTA.out.json
    bakta_gff            = BAKTA_BAKTA.out.gff
    checkm2_tsv          = CHECKM2_PREDICT.out.checkm2_tsv
    plasmid_contig_report = MOB_SUITE_RECON.out.contig_report
    plasmid_mobtyper      = MOB_SUITE_RECON.out.mobtyper
    plasmid_fastas        = MOB_SUITE_RECON.out.plasmids
    btyper3_results      = ch_btyper3_results
    summary_report       = ISOLATE_ANALYSIS_SUMMARY_REPORT.out.html
    versions             = ch_versions
}

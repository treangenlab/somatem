# Comparing MAG recovery strategies in Somatem

Use each metagenomic sample as a paired experimental unit. Run all three strategies on the same filtered reads, assembly, graph and sorted BAM. Compare `semibin2` with `multi_binner` to assess conventional multi-binner consensus against the existing standalone baseline. Compare `multi_binner` with `pigeon` to assess the full iterative recovery strategy. The latter contrast includes extra binner calls, seed changes, ranking, stopping and any enabled residual rebinning. Isolating the scoring function would require a separate control with the same search budget and a different selection rule.

## Matched runs

From the checkout being tested, use `export PATH="$PWD/bin:$PATH"` so the launcher uses that revision. Use one launch directory, a shared work directory, separate initially empty output directories, and the same HPC allocation or site executor configuration. These commands use the repository's default execution profile.

```bash
somatem assembly_mags \
    --input samples.csv \
    --outdir results/semibin2 \
    --threads 48 \
    --mag_binning_mode semibin2

somatem assembly_mags \
    --input samples.csv \
    --outdir results/multi_binner \
    --threads 48 \
    --mag_binning_mode multi_binner

somatem assembly_mags \
    --input samples.csv \
    --outdir results/pigeon \
    --threads 48 \
    --mag_binning_mode pigeon
```

For paired biological comparisons, append `-resume` to the second and third commands. Keep the same Nextflow work directory and launch cache. Check the trace for cached preprocessing, Flye, indexing, sorting and coverage tasks. Direct Nextflow also accepts a named session with `-resume <run-name>`. Preserve the work directory until the comparison and audit are complete.

For nondefault settings, pass the **same** `--params_file benchmark.yml` to each launcher command. Direct Nextflow accepts the same file with `-params-file`.

```bash
nextflow run main.nf -params-file benchmark.yml --analysis_type assembly \
    --input samples.csv --outdir results/multi_binner --threads 48 --mag_binning_mode multi_binner
```

Alternatively put `mag_binning_mode: multi_binner` in the YAML. If the mode is absent, the legacy `mag_iterative_binning_enabled` selects `pigeon` for true and `semibin2` for false. Omitting both selects `pigeon`. Supplying both uses the explicit mode and logs a warning if they disagree.

Record the repository revision and local patch, Nextflow version, samplesheet and input checksums, database releases, environment package lists, configuration and job allocation. Use the same installed environments throughout the experiment. Some package specifications permit multiple versions. Check the manifest's observed versions and preserve the resolved Conda environment builds or explicit package lists for reruns. Use the same `SOMATEM_DB_DIR`, CheckM2 database, Bakta database, SingleM metapackage, host depletion settings and reference, Flye mode, sample environment and completeness threshold.

A shared parameter file can include the following starting conditions.

```yaml
sample_environment: human_gut
semibin2_random_seed: 42
metabat2_seed: 42
vamb_seed: 42
vamb_minfasta: 200000
dastool_search_engine: diamond
pigeon_seed: 42
pigeon_ksize: 17
pigeon_scaled: 1000
pigeon_top_bins: 20
mag_iterative_consensus_tool: dastool
pigeon_residual_rebinning: false
```

Use the appropriate sample environment for the experiment. An empty string selects self-supervised SemiBin2 training. Both consensus modes share SemiBin2, the JGI depth calculation and MetaBAT2, VAMB's BAM directory and minimum FASTA size, and DAS Tool's assignment normalization, scoring settings and search engine. Both use the high-resource task label. Both request DAS Tool's input-bin evaluation file (`*_allBins.eval`) alongside its final summary. [DAS Tool output definitions](https://github.com/cmks/DAS_Tool#output-files)

The standalone baseline retains its own environment, resource label and long-read SemiBin2 flags. Document those differences when interpreting the first contrast. Apply any site-specific changes to binner arguments, tool environments or resource overrides to **both** consensus processes and inspect their command logs.

Only `pigeon` consumes `mag_binning_iterations`, `mag_iterative_seed_step`, `mag_iterative_consensus_tool`, `pigeon_selection_*`, `pigeon_residual_*` and `pigeon_graph_recruit`. The existing controller caps the number of iterations at five. Keep consensus set to `dastool` for the matched comparison. The single-pass consensus mode always uses DAS Tool and the base seeds. The post-hoc sketch settings apply to every mode with final MAGs.

## Outputs and verification

Paths are relative to each run's output directory. Keep sample and bin identifiers together because different samples can reuse the same bin names.

| Evidence | Location |
| --- | --- |
| Sample manifest, actual tool versions, pass outcomes, per-MAG N50, size and contig counts | `binning/benchmark/<sample>/binning_run.json` |
| Final contig membership in every mode | `binning/benchmark/<sample>/final_contigs.tsv` |
| Single-pass original FASTAs, MetaBAT depth, candidate assignments, commands and combined stdout/stderr | `binning/multi_binner/<sample>/` under `candidates/`, `candidate_contigs.tsv`, `command_log.tsv` and `binners.log` |
| DAS Tool input tables, evaluations, summary and consensus FASTAs | `binning/multi_binner/<sample>/consensus/`, including `<sample>_DASTool_bins/` |
| Iterative candidate membership by pass, selected iterations, trajectories, commands and selected consensus | `binning/iterative/<sample>/iterative_binning/`, including `candidate_contigs.tsv`, `candidates/metabat2/iter_01/metabat2.depth.txt`, `selection/`, `command_log.tsv` and `consensus/<sample>_DASTool_bins/` |
| Standalone SemiBin2 FASTAs and native assignment tables | `binning/semibin2/<sample>/<sample>/`, including `output_bins/` |
| Assembly, sorted BAM and coverage | `assembly/<sample>/`, `mapping/<sample>/samtools_sort/` and `mapping/<sample>/` |
| CheckM2, SingleM appraisal, post-hoc Pigeon | `quality/<sample>/<sample>_checkm2_report.tsv`, `assembly_mags/<sample>_appraisal/singlem_appraise/`, `pigeon/<sample>/<sample>_metrics.json` and the accompanying HTML |
| Bakta, run summary and execution records | `annotation/<sample>/<bin>/`, `summary_reports/assembly_mags_summary_report.html`, `pipeline_info/` |

In standalone SemiBin2 runs, final membership also describes the sole candidate set. For both consensus modes, `candidate_contigs.tsv` identifies the originating binner and pass.

Check the manifest's `assembly_sha256` (uncompressed FASTA bytes) and `bam_sha256` (sorted BAM bytes) across modes before matching contig identifiers. Compare the MetaBAT depth files for the two consensus modes and verify identical post-hoc GFA and sketch settings. Different BAM headers or input ordering can change a file checksum. Investigate discrepancies before interpreting membership differences. Reusing the same upstream tasks avoids ambiguity.

For a successful full three-binner baseline, inspect the manifest for `binning_mode=multi_binner`, three successful base-seed attempts at pass 1, `iterations_executed=0`, `consensus_tool=dastool`, and false values for `pigeon_selection_enabled` and `residual_rebinning_enabled`. Verify `post_hoc_pigeon_performed=true` against the separate PIGEON task and metrics. The command log should contain one scientific invocation each of SemiBin2, the JGI depth utility, MetaBAT2, VAMB and DAS Tool. Compare inputs, seeds, threads, settings, and labels with the first-pass Pigeon commands, allowing for different task/output paths. Candidate Pigeon invocations, residual FASTAs, selection tables and a trajectory belong to the iterative run.

For example, this check requires three successful candidate sets and a completed baseline evaluation for one sample. Substitute an identifier from the samplesheet.

```bash
sample=sample1
jq -e '
  .binning_mode == "multi_binner" and .binning_passes == 1 and
  .iterations_executed == 0 and .pigeon_selection_enabled == false and
  .residual_rebinning_enabled == false and .consensus_executed and
  .post_hoc_pigeon_performed and
  ([.attempts[] | select(.pass == 1 and .status == "ok") | .binner] | sort)
    == ["metabat2", "semibin2", "vamb"]
' "results/multi_binner/binning/benchmark/$sample/binning_run.json"
cat "results/multi_binner/binning/multi_binner/$sample/command_log.tsv"
```

DAS Tool receives all candidate sets with valid assignments from successful binners. Inspect each attempt's status. A failed binner's partial output is excluded. With no valid candidates consensus is skipped. With no final MAGs the membership table contains only its header and the bin-dependent assessments are skipped. A failed command and an empty successful bin set have distinct manifest values. Exclude or stratify partial runs in the paired analysis and document the denominator. Fatal task errors such as a DAS Tool execution failure are visible in the Nextflow trace. The controller leaves its command log and `binning_details.json` with the error in the failed task directory. A sample whose binning or evaluation task aborts may have no finalized benchmark manifest.

## Recovery and membership measurements

| Question | Per-sample measurement |
| --- | --- |
| How many MAGs were recovered? | Count final FASTAs or use `final_mag_count`. Use CheckM2 to count near-complete MAGs (predeclare, for example, completeness ≥90% and contamination ≤5%) and medium-quality-or-better MAGs (≥50% and ≤10%). Report the inequalities used. These operational classes measure marker-based quality. Formal high-quality draft assignments also require additional evidence. |
| How did quality and size change? | Summarize completeness, contamination, and completeness minus five times contamination for each MAG. Compare distributions of N50, genome size and contig count, plus matched-MAG changes. Report the number with measurements. Keep the Bakta completeness gate separate from recovery counts. |
| How much assembly sequence was assigned? | Sum lengths of unique contig IDs in the final membership table. Divide by the summed lengths of all Flye assembly contigs and multiply by 100. Deduplicate contigs across MAGs, especially for iterative runs with consensus disabled. |
| How much of the community was recovered? | Use the SingleM appraisal summary, binned and unbinned OTU tables for the same sample. Record its reported recovery percentage and complementary unbinned fraction with their denominators. Compare abundance-weighted recovery and marker or taxon presence separately. Summarize taxonomic gains/losses at a fixed rank with the same taxonomy release and classification method. |
| How much graph sequence was explained? | Compare final post-hoc `pigeon_loss`, `frac_unitigs_in_B`, `frac_unitigs_only`, `frac_unitigs_both`, other partition fractions, and the cumulative curve using the original JSON definitions. Report missing evaluations as unavailable. These measure recovery only: a single bin holding the whole assembly gets the best possible value of each. |
| Were the bins coherent as well as inclusive? | Compare post-hoc `pam` with its axes `pam_recovery`, `pam_coherence` and `pam_closure`, and the per-bin rows and length-band ledger under `pam_detail` in the metrics JSON. Report `pam_detail.evidence` with every value, and compare `pam_detail.pam_core` when only some runs have a usable graph. |
| Which MAGs changed? | Within a sample, form the matrix of shared contig counts and shared bases for every pair of MAGs across modes. Compute Jaccard similarity on contig sets and length-weighted Jaccard (intersection bases / union bases). Also report directional overlap (intersection / each MAG's size). |
| Did MAGs expand, shrink, merge, split, appear or disappear? | Predeclare overlap cutoffs. For one-to-one matches, count added and removed contigs and bases. Several source MAGs overlapping one target support a merge, and the reverse supports a split. Report unmatched gains/losses, ambiguous many-to-many groups and tiny overlaps separately. Confirm substantial matches with genome-level ANI and aligned fraction in both directions, recording tool version, minimum alignment and thresholds. |
| What did the computation cost? | Record start-to-finish wall time, per-task elapsed time, CPUs and peak RSS, plus work directory, published output and database/cache disk usage separately. Report CPU time from scheduler accounting when available. Allocated CPU-hours are allocated cores × elapsed hours summed across tasks and retries. The largest task RSS and the concurrent run-wide memory peak are different measurements. |

For cost comparisons run each mode fresh in a new work directory and launch cache on comparable resources. Warm the common databases and software environments identically or report their setup costs separately. Record executor, allocation, parallelism, retries, storage measurement method and cache status. Configure trace fields such as `name,status,attempt,cpus,realtime,%cpu,peak_rss,rchar,wchar` in a shared site configuration when needed. The two consensus controllers each execute as one Nextflow task per sample, so task metrics cover the combined steps. Cached upstream tasks can save substantial time for biological comparisons, while their previous runtime or a resumed wall clock does not measure a fresh end-to-end run.

Report paired differences and their distribution across samples alongside individual sample outcomes. Biological benefit and computational tradeoffs require measurements from the real runs.

## PAM on any MAG pipeline

[pam.py](../bin/pam.py) scores any assembly and binning without references or marker genes. It needs numpy and no other Somatem code.

```bash
pam.py --assembly contigs.fa.gz --bins bins_dir_or_contig2bin.tsv --out pam.json --bins-tsv pam_bins.tsv \
    --depth depth.txt --gfa assembly_graph.gfa --read-length 150
```

`--depth` and `--gfa` are optional. Depth can be `jgi_summarize_bam_contig_depths` output, `samtools coverage` output, Flye's `assembly_info.txt` or a table of contig then one depth per sample. For Flye, pass `--contig-paths assembly_info.txt` to relate contigs to graph edges. For other assemblers the graph is used when its segments or path lines carry the contig names.

| Axis | Definition | Catches |
| --- | --- | --- |
| Recovery | Assembled bases placed in a bin / all assembled bases | Sequence left unbinned |
| Coherence | Per bin, the lower of depth coherence and composition coherence, averaged by bin size. Depth coherence is the share of bin bases within `2.5 * sqrt(0.18^2 + read_length / (depth * contig_length))` of the bin's median log depth. Composition coherence is one minus the bin's tetranucleotide variance over the assembly's. | Merged genomes, mega-bins |
| Closure | Per binned contig, graph adjacencies kept inside its bin / all its adjacencies, averaged by bases | Genomes split across bins, neighbours left unbinned |

PAM is the harmonic mean of the axes that could be measured. `pam_core` uses recovery and coherence only.

State these limits with any reported value. The 0.18 depth floor comes from the ablation of one short-read graph binner (the mag-research solver's `sys_depth`) and is not calibrated on long reads. Coherence uses the same depth and composition signals that binners cluster on, so it tests self-consistency, not correctness. Where the graph has no links, or no graph is given, a genome split across bins is invisible and smaller bins score at least as well. Before using PAM as evidence in a manuscript, measure its agreement with truth on communities with known genomes (for example CAMI II and ZymoBIOMICS D6331, across several binners): rank correlation with the number of genomes recovered at fixed completeness and contamination, and with CheckM2 plus GUNC on real samples.

#!/usr/bin/env python3
"""Two-sample DSL2 wiring and mode resolution, offline, using Nextflow, mock scientific tools and module stubs."""
import csv
import json
import os
import gzip
import shutil
import sys
from check_mag_binning import TOOLS, mock_tool, option
from pathlib import Path
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


# Mock programs produce the normal module outputs, keeping sample identity in the reads,
# index, alignment, sorted BAM, depth and consensus. Real Nextflow handles all staging.
MOCKED = ["flye", "minimap2", "samtools", "singlem", "taxburst", "micromamba", "run_agb.py",
          "checkm2", "parse_checkm2.py", "bakta", "bakta_plot", "pigeon.py"]


def final_sequence(path):
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as handle:
            return handle.read()
    return path.read_text()


def workflow_tool(tool):
    if "--version" in sys.argv:
        print(tool, "test")
    elif tool == "flye":
        sample = Path(option("--nano-hq")).read_text()
        Path("assembly.fasta").write_text(f">{sample} description\nACGT\n")
        for name in ("assembly_graph.gfa", "assembly_graph.gv", "assembly_info.txt", "flye.log", "params.json"):
            Path(name).write_text(sample)
    elif tool == "minimap2":
        if "-d" in sys.argv:
            with gzip.open(sys.argv[-1], "rt") as handle:
                Path(option("-d")).write_text(handle.readline()[1:].split()[0])
        else:
            index, = Path.cwd().glob("*.mmi")
            reads, = Path.cwd().glob("*.fq")
            assert index.name in sys.argv and reads.name in sys.argv
            assert index.read_text() == reads.read_text()
            sys.stdout.write(reads.read_text())
    elif tool == "samtools":
        if sys.argv[1] == "cat":
            sys.stdout.write(Path(sys.argv[-1]).read_text())
        elif sys.argv[1] == "sort":
            sample = sys.stdin.read()
            if "--reference" in sys.argv:
                assert Path(option("--reference")).name.startswith(sample + ".")
            bam, index = option("-o").split("##idx##")
            Path(bam).write_text(sample)
            Path(index).touch()
        else:
            sample = Path(sys.argv[-1]).read_text()
            assert Path(option("--reference")).name.startswith(sample + ".")
            Path(option("-o")).write_text(sample)
    elif tool == "run_agb.py":
        Path("agb_output").mkdir()
        Path("agb_output/viewer.html").touch()
        Path("versions.yml").write_text("agb: test")
    elif tool == "taxburst":
        Path(option("-o")).touch()
    elif tool == "micromamba":
        print("taxburst 1")
    elif tool == "singlem":
        if sys.argv[1] == "appraise":
            assert Path(option("--metagenome-otu-tables")).read_text() == Path(option("--genome-otu-tables")).read_text()
            print("Mock appraisal")
        else:
            sample = Path(option("--otu-table")).name.split("_")[0]
            if "--genome-fasta-files" in sys.argv:
                assert final_sequence(option("--genome-fasta-files")).startswith(">" + sample + " ")
            Path(option("--otu-table")).write_text(sample)
            if "--taxonomic-profile" in sys.argv:
                Path(option("--taxonomic-profile")).touch()
    elif tool == "pigeon.py":
        sample = Path(option("--assembly")).name.split(".")[0]
        binfile, = Path("bins").iterdir()
        assert final_sequence(binfile).startswith(">" + sample + " ")
        Path("report.html").touch()
        Path("novel_metrics.json").write_text('{"pigeon_loss":0.12,"pam":0.56}')
    elif tool == "checkm2":
        sample = option("--output-directory")
        assert final_sequence(option("--input")).startswith(">" + sample + " ")
        Path(sample).mkdir()
        name = Path(option("--input")).name.split(".")[0]
        Path(sample, "quality_report.tsv").write_text(f"Name\tCompleteness\tContamination\n{name}\t99\t2\n")
    elif tool == "parse_checkm2.py":
        name = Path(sys.argv[-1]).read_text().splitlines()[1].split("\t")[0]
        Path("bins_with_completeness.csv").write_text(f"bin_name,completeness\n{name},99\n")
    elif tool == "bakta":
        assert Path(sys.argv[-1]).read_text().startswith(">")
        Path(option("--prefix") + ".json").write_text("{}")


def main():
    with tempfile.TemporaryDirectory(prefix="somatem-mag-workflow-") as directory:
        tmp = Path(directory)
        scripts = tmp / "bin"
        scripts.mkdir()
        for name in ("mag_binning_record.py", "pigeon_iterate.py", "somatem_report.py"):
            (scripts / name).symlink_to(ROOT / "bin" / name)
        # Python invoked through symlinks resolves imports relative to the real script.
        for name in MOCKED + TOOLS:
            (scripts / name).symlink_to(Path(__file__).resolve())
        (scripts / "python").symlink_to(sys.executable)
        shutil.copy2(ROOT / "tests/check_mag_binning.py", scripts / "pigeon_mock.py")
        (tmp / "modules").symlink_to(ROOT / "modules")
        (tmp / "db").mkdir()
        for sample in ("a", "b"):
            (tmp / f"{sample}.fq").write_text(sample)
        (tmp / "samples.csv").write_text("sample,fastq_1\na,reads.fq\nb,reads.fq\n")
        (tmp / "main.nf").write_text(f"""
include {{ ASSEMBLY_MAGS; resolveMagBinningMode }} from '{ROOT}/subworkflows/local/assembly_mags'
workflow {{
    assert resolveMagBinningMode(null, null) == 'pigeon'
    assert resolveMagBinningMode(null, true) == 'pigeon'
    assert resolveMagBinningMode(null, 'false') == 'semibin2'
    assert resolveMagBinningMode('semibin2', true) == 'semibin2'
    assert resolveMagBinningMode('pigeon', false) == 'pigeon'
    assert resolveMagBinningMode('multi_binner', null) == 'multi_binner'
    samples = channel.of('b', 'a').map {{ id -> tuple([id: id, single_end: true], file(id + '.fq')) }}
    db = channel.value(file('db'))
    mode = resolveMagBinningMode(params.mag_binning_mode, params.mag_iterative_binning_enabled)
    ASSEMBLY_MAGS(samples, db, db, db, mode)
}}
""")
        (tmp / "nextflow.config").write_text(f"""
params.mag_binning_mode = null
params.mag_iterative_binning_enabled = null
params.sample_environment = 'soil'
params.sequencing_technology = 'nanopore'
params.data_type = 'metagenomic'
params.analysis_type = 'assembly'
params.metabat2_seed = 43
params.vamb_seed = 44
params.vamb_minfasta = 1000
params.dastool_search_engine = 'diamond'
params.mag_iterative_consensus_tool = 'dastool'
params.input = 'samples.csv'
params.output_dir = params.outdir
params.flye_mode = 'nano-hq'
params.publish_dir_mode = 'copy'
params.checkm2_completeness_threshold = 80
params.semibin2_random_seed = 42
includeConfig '{ROOT}/conf/modules.config'
process {{
    cpus = 1
    shell = ['bash', '-euo', 'pipefail']
    withName: PIGEON_ITERATIVE_BINNING {{ ext.args2 = '--max-iterations 2 --pigeon-script {scripts}/pigeon_mock.py' }}
    withName: SAMTOOLS_SORT {{ ext.prefix = {{ "${{meta.id}}_sorted" }} }}
    withName: SINGLEM_PIPE {{ ext.taxonomic_profile = true; ext.otu_table = true }}
}}
trace.enabled = true
trace.file = "${{params.outdir}}/trace.tsv"
trace.fields = 'name,status,workdir'
""")
        env = dict(os.environ, NXF_OFFLINE="true", NXF_ANSI_LOG="false")
        def execute(*args, succeeds=True, stub=True):
            cmd = ["nextflow", "-C", "nextflow.config", "run", "main.nf", *(["-stub-run"] if stub else []), *args]
            result = subprocess.run(cmd, cwd=tmp, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            assert (result.returncode == 0) == succeeds, result.stdout
            return result.stdout

        (tmp / "mode.yml").write_text("mag_binning_mode: multi_binner\nmag_iterative_binning_enabled: true\n")
        for mode, flags, process in [
            ("multi_binner", ["-params-file", "mode.yml"], "MULTI_BINNER"),
            ("semibin2", ["--mag_iterative_binning_enabled", "false"], "SEMIBIN_SINGLEEASYBIN"),
            ("pigeon", [], "PIGEON_ITERATIVE_BINNING"),
        ]:
            output = tmp / mode
            messages = execute("--outdir", str(output), *flags)
            if mode == "multi_binner":
                assert "takes precedence" in messages, messages
            with (output / "trace.tsv").open() as handle:
                tasks = list(csv.DictReader(handle, delimiter="\t"))
            branches = {"MULTI_BINNER", "PIGEON_ITERATIVE_BINNING", "SEMIBIN_SINGLEEASYBIN"}
            for sample in ("a", "b"):
                names = {task["name"].split(":", 1)[1].split(" (")[0] for task in tasks
                         if task["name"].endswith(f" ({sample})")}
                assert names & branches == {process}, names
                assert {"PIGEON", "CHECKM2_PREDICT", "CHECKM2_PARSE", "MAG_BINNING_RECORD"} <= names, names
                assert any(t["name"].endswith(f"SINGLEM_PIPE_BINS ({sample}_genome)") for t in tasks)
                assert any(t["name"].endswith(f"SINGLEM_APPRAISE ({sample}_appraisal)") for t in tasks)
                manifest = json.loads((output / "binning/benchmark" / sample / "binning_run.json").read_text())
                assert (manifest["sample"], manifest["binning_mode"]) == (sample, mode)
                assert manifest["post_hoc_pigeon_performed"]
                assert manifest["assembly"].startswith(sample + ".") and manifest["bam"].startswith(sample + "_")
                for t in tasks:
                    if t["name"].endswith(f"PIGEON ({sample})"):
                        inputs = list((Path(t["workdir"]) / "bins").iterdir())
                        assert inputs
                        # PAM reads contig depth and graph paths from this sample's Flye table.
                        assert (Path(t["workdir"]) / f"{sample}.assembly_info.txt").exists()
                        if mode == "multi_binner":
                            assert all(p.read_text().startswith(f">{sample}_contig") for p in inputs)
        output = tmp / "with-mocks"
        execute("--outdir", str(output), "-params-file", "mode.yml", stub=False)
        for sample in ("a", "b"):
            binned = output / "binning/multi_binner" / sample
            assert (binned / "candidates/semibin2/semibin2/output_bins/semibin2.fna.gz").is_file()
            assert (binned / f"consensus/{sample}_allBins.eval").is_file()
            assert len(list(binned.glob("**/*.contigs2bin.tsv"))) == 3
            assert (binned / f"consensus/{sample}_DASTool_bins/winner.fa").is_file()
            assert (binned / "candidates/vamb/vamb/bins/vamb.fa").is_file()
            assert (binned / "candidates/metabat2/metabat2_bins/metabat2.fasta").is_file()
            assert (output / f"annotation/{sample}/winner/winner.json").is_file()
            record = json.loads((output / f"binning/benchmark/{sample}/binning_run.json").read_text())
            assert record["candidate_bins"] == {"semibin2": 1, "metabat2": 1, "vamb": 1}
            assert record["post_hoc_pigeon_performed"] and record["final_mag_count"] == 1
            assert record["parameters"]["metabat2_seed"] == 43
        html = (output / "summary_reports/assembly_mags_summary_report.html").read_text()
        assert "Single-pass SemiBin2" in html and "Mock appraisal" in html and "0.12" in html
        for mode, bin_id in [("pigeon", "winner"), ("semibin2", "SemiBin_0")]:
            output = tmp / ("real-" + mode)
            execute("--outdir", str(output), "--mag_binning_mode", mode, "-resume", stub=False)
            with (output / "trace.tsv").open() as handle:
                upstream = [t for t in csv.DictReader(handle, delimiter="\t") if ":FLYE (" in t["name"]]
            assert len(upstream) == 2 and all(t["status"] == "CACHED" for t in upstream), upstream
            for sample in ("a", "b"):
                run = json.loads((output / f"binning/benchmark/{sample}/binning_run.json").read_text())
                if mode == "pigeon":
                    base = output / f"binning/iterative/{sample}/iterative_binning"
                    initial = base / "candidates/metabat2/iter_01/metabat2.depth.txt"
                    single = tmp / f"with-mocks/binning/multi_binner/{sample}/candidates/metabat2/metabat2.depth.txt"
                    assert initial.read_bytes() == single.read_bytes()
                    scoring = [line for line in (base / "command_log.tsv").read_text().splitlines()
                               if "pigeon_mock.py" in line]
                    assert scoring and all(f"--contig-paths" in line and f"/{sample}.assembly_info.txt" in line
                                           for line in scoring), scoring
                assert run["binning_mode"] == mode and run["final_mag_count"] == 1
                assert run["pigeon_selection_enabled"] == (mode == "pigeon")
                assert run["post_hoc_pigeon_performed"] and bin_id in run["mag_stats"]
                assert (output / f"annotation/{sample}/{bin_id}/{bin_id}.json").is_file()
        env["MAG_TEST_CASE"] = "empty"
        output = tmp / "without-bins"
        execute("--outdir", str(output), "--mag_binning_mode", "multi_binner", stub=False)
        for sample in ("a", "b"):
            record = json.loads((output / f"binning/benchmark/{sample}/binning_run.json").read_text())
            assert record["status"] == "no_mags" and not record["post_hoc_pigeon_performed"]
            assert record["final_mag_count"] == 0 and record["consensus_mag_count"] is None
        message = execute("--mag_binning_mode", "typo", "--outdir", "invalid", succeeds=False)
        assert "Unsupported --mag_binning_mode" in message and "multi_binner" in message, message
        if "--entrypoints" in sys.argv:
            # The normal project entry points also load the pinned nf-schema plugin.
            launch = tmp / "cli"
            launch.mkdir()
            reads = launch / "reads.fastq.gz"
            reads.write_bytes(gzip.compress(b"@read\nACGT\n+\nIIII\n"))
            sheet = launch / "samples.csv"
            sheet.write_text(f"sample,fastq_1\na,{reads}\n")
            params_file = launch / "params.yml"
            params_file.write_text(f"input: {sheet}\nmag_binning_mode: multi_binner\nmag_iterative_binning_enabled: false\n")
            env.pop("SOMATEM_PIPELINE_DIR", None)
            for command in ([str(ROOT / "bin/somatem"), "assembly_mags", "--params_file"],
                            ["nextflow", "run", str(ROOT / "main.nf"), "--analysis_type", "assembly", "-params-file"]):
                result = subprocess.run([*command, str(params_file), "--outdir", str(launch / "out"), "-preview"],
                                        cwd=launch, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                assert result.returncode == 0 and "takes precedence" in result.stdout, result.stdout
            print("PASS Somatem launcher and direct main.nf YAML previews")
    print("PASS Nextflow mode resolution, YAML, conflict warning, validation and two-sample downstream wiring")


if __name__ == "__main__":
    tool = Path(sys.argv[0]).name
    if tool in TOOLS:
        mock_tool(tool)
    elif tool in MOCKED:
        workflow_tool(tool)
    else:
        main()

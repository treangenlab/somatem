#!/usr/bin/env python3
"""Exercise the real MAG controller and report with mock executables and tiny FASTAs."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ["SemiBin2", "jgi_summarize_bam_contig_depths", "metabat2", "vamb", "DAS_Tool"]
BINNERS = ["semibin2", "metabat2", "vamb"]


def option(flag):
    return sys.argv[sys.argv.index(flag) + 1]


def mock_tool(tool):
    if "--version" in sys.argv:
        print(tool, "test-version")
        return
    case = os.environ.get("MAG_TEST_CASE", "all")
    if tool == "jgi_summarize_bam_contig_depths":
        Path(option("--outputDepth")).write_bytes(Path(sys.argv[-1]).read_bytes())
        return
    if tool == "pigeon_mock.py":
        metrics = {"pam": 0.4, "frac_unitigs_in_B": 0.6}
        if case == "pam":
            # A PAM that prefers the second pass, shaped like pigeon.py's output with its nested detail.
            score = 0.7 if "iter_02" in option("--outdir") else 0.5
            metrics.update(pam=score, pam_recovery=0.6, pam_coherence=0.9, pam_closure=None,
                           pam_detail={"pam": score, "bins": [{"bin": "x"}]})
        elif case == "no_pam":
            metrics["pam"] = None
        Path(option("--outdir"), "novel_metrics.json").write_text(json.dumps(metrics))
        return
    if tool == "DAS_Tool":
        fasta = Path(option("-c")).read_text()
        labels = option("-l").split(",")
        tables = [Path(p) for p in option("-i").split(",")]
        assert len(labels) == len(tables)
        for label, table in zip(labels, tables):
            contig, bin_id = table.read_text().strip().split("\t")
            assert f">{contig} " in fasta and bin_id == label
        if case == "das_error":
            sys.exit(3)
        prefix = Path(option("-o"))
        bins = Path(str(prefix) + "_DASTool_bins")
        bins.mkdir()
        if case != "no_consensus":
            (bins / "winner.fa").write_text(fasta)
        Path(str(prefix) + "_DASTool_summary.tsv").write_text("bin\n")
        assert "--write_bin_evals" in sys.argv
        Path(str(prefix) + "_allBins.eval").write_text("evaluations\n")
        return

    if tool == "SemiBin2":
        source = option("--input-fasta")
        bam = Path(option("--input-bam"))
        bins = Path(option("--output")) / "output_bins"
        name = "semibin2.fna.gz"
        if "--sequencing-type" in sys.argv:
            name = "SemiBin_0.fa.gz"
            bins.parent.mkdir()
            for filename in ("data.csv", "contig_bins.tsv"):
                (bins.parent / filename).touch()
    elif tool == "metabat2":
        source = option("--inFile")
        bam = Path(option("--abdFile"))
        bins = Path(option("--outFile")).parent
        name = "metabat2.fasta"
    else:
        source = option("--fasta")
        bam, = Path(option("--bamdir")).iterdir()
        bins = Path(option("--outdir")) / "bins"
        name = "vamb.fa"
    with gzip.open(source, "rt") as handle:
        seq = handle.read()
    assert seq.startswith(">" + bam.read_text() + " "), "assembly / BAM sample mismatch"
    if case == "empty" or (case == "partial" and tool == "vamb"):
        return
    bins.mkdir(parents=True, exist_ok=True)
    if case == "partial" and tool == "metabat2":
        (bins / name).write_text(seq)
        sys.exit(2)  # A failed binner's partial files must never reach consensus.
    if case == "blank":
        seq = ""
    if name.endswith(".gz"):
        with gzip.open(bins / name, "wt") as handle:
            handle.write(seq)
    else:
        (bins / name).write_text(seq)


def exercise(tmp):
    fake = tmp / "mock_bin"
    fake.mkdir()
    for name in TOOLS:
        (fake / name).symlink_to(Path(__file__).resolve())
    shutil.copy2(__file__, fake / "pigeon_mock.py")
    os.environ["PATH"] = str(fake) + os.pathsep + os.environ["PATH"]
    fasta = b">alpha description\nACGTAC\n"
    assembly = tmp / "alpha.fa.gz"
    assembly.write_bytes(gzip.compress(fasta))
    bam = tmp / "alpha.bam"
    bam.write_text("alpha")
    graph = tmp / "alpha.gfa"
    graph.touch()
    sys.path.insert(0, str(ROOT / "bin"))
    import pigeon_iterate as controller

    def run(mode, case="all", extra=(), label=None):
        out = tmp / f"{mode}-{label or case}"
        out.mkdir()
        args = ["pigeon_iterate.py", "--mode", mode, "--outdir", str(out), "--assembly", str(assembly),
                "--bam", str(bam), "--sample-id", "alpha", "--threads", "2", "--sample-environment", "soil",
                "--semibin2-seed", "17", "--metabat2-seed", "20", "--vamb-seed", "21",
                "--vamb-minfasta", "1000", "--dastool-args=--search_engine diamond"]
        if mode == "pigeon":
            args += ["--gfa", str(graph), "--max-iterations", "2", "--pigeon-script", str(fake / "pigeon_mock.py"),
                     *extra]
        else:
            # Even explicit iterative flags must never activate scoring or residual recruitment.
            args += ["--residual-rebinning", "--max-iterations", "5", "--consensus-tool", "none"]
        with patch.object(sys, "argv", args), patch.dict(os.environ, MAG_TEST_CASE=case):
            if mode == "pigeon":
                controller.main()
            else:
                with patch.multiple(controller, **{fn: forbidden for fn in
                        ("run_iterative", "run_pigeon", "score_from_telemetry", "write_selection_outputs", "write_residual_target")}):
                    controller.main()
        return out

    def forbidden(*args, **kwargs):
        raise AssertionError("single-pass baseline called Pigeon selection")

    multi = run("multi_binner")
    pigeon = run("pigeon")
    def commands(out):
        with (out / "command_log.tsv").open() as handle:
            return [shlex.split(row["command"]) for row in csv.DictReader(handle, delimiter="\t")
                    if not row["command"].startswith("#")]

    calls = commands(multi)
    assert [cmd[0] for cmd in calls] == TOOLS
    for cmd in calls:
        first = next(c for c in commands(pigeon) if c[0] == cmd[0])
        def normalize(c, out):
            return [arg.replace(str(out), "OUT").replace("/iter_01", "") for arg in c]
        assert normalize(cmd, multi) == normalize(first, pigeon), (first, cmd)
    assert not (multi / "selection").exists()
    assert not list(multi.glob("iterative*"))
    assert (pigeon / "selection/selected_iterations.tsv").is_file()
    assert len(list((pigeon / "candidates").glob("*/iter_02/pigeon/novel_metrics.json"))) == 3
    assert len(list((pigeon / "final_bins").iterdir())) == 1
    with (multi / "candidate_contigs.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["binner"] for row in rows] == BINNERS
    assert all(row["contig_id"] == "alpha" and row["contig_length"] == "6" for row in rows)
    for binner in BINNERS:
        assert (multi / "consensus" / f"{binner}.contigs2bin.tsv").read_text() == f"alpha\t{binner}\n"
    assert (multi / "consensus/normalized_bins/semibin2/semibin2.fa").read_bytes() == fasta
    for case in ("empty", "blank", "partial", "no_consensus"):
        out = run("multi_binner", case)
        das = [c for c in commands(out) if c[0] == "DAS_Tool"]
        if case in ("empty", "blank"):
            assert not das
        elif case == "partial":
            assert len(das) == 1 and das[0][das[0].index("-l") + 1] == "semibin2"
        else:
            assert len(das) == 1 and not list(out.glob("consensus/*_DASTool_bins/*"))
    try:
        run("multi_binner", "das_error")
    except subprocess.CalledProcessError as exc:
        assert exc.returncode == 3
        details = json.loads((tmp / "multi_binner-das_error/binning_details.json").read_text())
        assert details["status"] == "failed" and details["consensus_executed"]
        assert not details["post_hoc_pigeon_performed"]
    else:
        raise AssertionError("DAS Tool failure was swallowed")

    # PAM selection: the score is Pigeon's PAM, and its absence is an error, never a silent zero.
    scored = run("pigeon", "pam", ["--selection-score-mode", "pam"])
    with (scored / "selection/selected_iterations.tsv").open() as handle:
        chosen = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["binner"] for row in chosen] == BINNERS
    assert all(row["iteration"] == "2" and row["pam"] == "0.7" and row["pam_coherence"] == "0.9"
               and float(row["selection_score"]) == 0.7 for row in chosen), chosen
    with (scored / "selection/selection_trajectory.tsv").open() as handle:
        assert [row["pam"] for row in csv.DictReader(handle, delimiter="\t")] == ["0.5"] * 3 + ["0.7"] * 3
    assert "PAM coherence" in (scored / "iterative_report.html").read_text()
    summary = json.loads((scored / "selection/selection_summary.json").read_text())
    assert all("pam_detail" not in row["telemetry"] for row in summary["selected"])
    for mode in ("pam", "composite"):
        try:
            run("pigeon", "no_pam", ["--selection-score-mode", mode], label=f"no-pam-{mode}")
        except ValueError as exc:
            assert "no PAM score" in str(exc)
            details = json.loads((tmp / f"pigeon-no-pam-{mode}/binning_details.json").read_text())
            assert details["status"] == "failed"
        else:
            raise AssertionError("a missing PAM score was accepted")

    # A residual pass adds to the binner's earlier bins instead of replacing them.
    earlier, later = tmp / "pass1", tmp / "pass2"
    for directory, name in ((earlier, "bin.1.fa"), (later, "bin.1.fa")):
        directory.mkdir()
        (directory / name).write_text(f">{directory.name}\nACGT\n")
    union = controller.accumulate_bins(earlier, later, tmp / "union", 2)
    assert sorted(p.name for p in union.iterdir()) == ["bin.1.fa", "iter02_bin.1.fa"]
    assert (union / "bin.1.fa").read_text().startswith(">pass1")
    assert (union / "iter02_bin.1.fa").read_text().startswith(">pass2")

    inputs = tmp / "inputs"
    inputs.mkdir()
    (inputs / "bins").symlink_to(multi / "consensus/alpha_DASTool_bins")
    (inputs / "versions.yml").write_text('process:\n    semibin: "test-version"\n')
    subprocess.run([sys.executable, str(ROOT / "bin/mag_binning_record.py"), "--sample", "alpha",
                    "--mode", "multi_binner", "--versions", "versions.yml", "--details", str(multi / "binning_details.json"),
                    "--assembly", str(assembly), "--bam", str(bam), "--evaluated"], cwd=inputs, check=True)
    manifest = json.loads((inputs / "binning_run.json").read_text())
    assert manifest["candidate_bins"] == dict.fromkeys(BINNERS, 1)
    assert manifest["iterations_executed"] == 0 and len(manifest["attempts"]) == 3
    assert not manifest["pigeon_selection_enabled"] and not manifest["residual_rebinning_enabled"]
    assert manifest["post_hoc_pigeon_performed"] and manifest["consensus_mag_count"] == 1
    assert manifest["assembly_sha256"] == hashlib.sha256(fasta).hexdigest()
    assert manifest["bam_sha256"] == hashlib.sha256(b"alpha").hexdigest()
    assert (inputs / "final_contigs.tsv").read_text().splitlines()[1] == "alpha\tmulti_binner\twinner\talpha\t6"

    (inputs / "alpha_metrics.json").write_text('{"pam":0.333,"pigeon_loss":0.119}')
    (inputs / "alpha_checkm2_report.tsv").write_text("Name\tCompleteness\tContamination\nwinner\t96.2\t1.7\n")
    (inputs / "alpha_appraisal_appraise_summary.txt").write_text("Binned community: 78%")
    (tmp / "samples.csv").write_text("sample,fastq_1\nalpha,alpha.fq\n")
    output = tmp / "report.html"
    subprocess.run([sys.executable, str(ROOT / "bin/somatem_report.py"), "--workflow", "assembly_mags",
                    "--workflow-label", "MAGs", "--samplesheet", str(tmp / "samples.csv"), "--input-dir", str(inputs),
                    "--output", str(output)], check=True)
    html = output.read_text()
    for term in ["Single-pass SemiBin2", "winner", "96.2", "1.7", "0.119", "0.333", "N50 (bp)", "Binned community: 78%"]:
        assert term in html, term
    print("PASS single-pass invocations, starting-condition parity, iteration/selection, PAM selection, "
          "residual accumulation, empty/failed candidates, provenance and HTML")


if __name__ == "__main__":
    tool = Path(sys.argv[0]).name
    if tool in [*TOOLS, "pigeon_mock.py"]:
        mock_tool(tool)
    else:
        with TemporaryDirectory(prefix="somatem-mag-binning-") as directory:
            exercise(Path(directory))

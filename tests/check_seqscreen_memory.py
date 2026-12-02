"""Run with Nextflow, Java and DIAMOND on PATH. No SeqScreen database needed."""

import os
from pathlib import Path
import re
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def main():
    with tempfile.TemporaryDirectory(prefix="somatem-seqscreen-") as directory:
        tmp = Path(directory)
        db = tmp / "db" / "diamond"
        db.mkdir(parents=True)
        (tmp / "reference.faa").write_text(">reference\n" + "MKLYEAVRNPQWSTDHGICF" * 4 + "\n")
        codons = "ATG AAA CTG TAC GAA GCT GTT CGT AAC CCT CAA TGG TCT ACT GAT CAT GGT ATT TGT TTT"
        (tmp / "query.fa").write_text(">query\n" + codons.replace(" ", "") * 4 + "\n")
        subprocess.run(["diamond", "makedb", "--in", "reference.faa", "-d", str(db / "uniref.mini")],
                       cwd=tmp, check=True)
        (tmp / "check.config").write_text(f"""
params.analysis_type = 'seqscreen'
params.threads = null
params.max_cpus = null
params.max_memory_gb = null
params.local_memory_reserve_gb = 4
params.seqscreen_evalue = 30
includeConfig '{ROOT}/conf/base.config'
""")
        (tmp / "check.nf").write_text(f"""
include {{ SEQSCREEN_DIAMOND_BLASTX }} from '{ROOT}/modules/local/seqscreen/diamond_blastx/main'
workflow {{
    samples = channel.of('a', 'b').map {{ id -> tuple([id: id], file('query.fa')) }}
    SEQSCREEN_DIAMOND_BLASTX(samples, file('db'))
}}
""")
        # Slurm limits the job cgroup, not the leaf the process sits in.
        for version, membership, job, limit_file, unlimited in [
            ("v2", "0::/slurmstepd.scope/job_1/step_batch", "sys/fs/cgroup/slurmstepd.scope/job_1",
             "memory.max", "max"),
            ("v1", "5:cpu,cpuacct:/\n9:memory:/slurm/job_1/step_batch", "sys/fs/cgroup/memory/slurm/job_1",
             "memory.limit_in_bytes", str(2**63 - 4096)),
        ]:
            root = tmp / version
            (root / "proc/self").mkdir(parents=True)
            (root / "proc/self/cgroup").write_text(membership + "\n")
            (root / job / "step_batch").mkdir(parents=True)
            (root / job / limit_file).write_text(f"{5120 * 1024 * 1024}\n")
            (root / job / "step_batch" / limit_file).write_text(unlimited + "\n")
        env = {key: value for key, value in os.environ.items() if not key.startswith("SLURM_")}
        env["NXF_OFFLINE"] = "true"
        env["SOMATEM_SYSROOT"] = str(tmp / "no-cgroup")  # ignore the host's own cgroup
        for name, allocation, args, memory in [
            ("node", {"SLURM_CPUS_PER_TASK": "2", "SLURM_MEM_PER_NODE": "5120"}, [], "1 GB"),
            ("per-cpu", {"SLURM_CPUS_ON_NODE": "2", "SLURM_MEM_PER_CPU": "2560"}, [], "1 GB"),
            ("override", {"SLURM_CPUS_PER_TASK": "4", "SLURM_MEM_PER_NODE": "8192"},
             ["--threads", "2", "--max_memory_gb", "1"], "1 GB"),
            ("bounded", {"SLURM_CPUS_PER_TASK": "2", "SLURM_MEM_PER_NODE": "512"},
             ["--threads", "32", "--max_memory_gb", "128"], "512 MB"),
            ("outside-slurm", {}, ["--threads", "2", "--max_memory_gb", "1"], "1 GB"),
            ("cgroup-v2", {"SLURM_CPUS_ON_NODE": "2", "SOMATEM_SYSROOT": str(tmp / "v2")}, [], "1 GB"),
            ("cgroup-v1", {"SLURM_CPUS_ON_NODE": "2", "SOMATEM_SYSROOT": str(tmp / "v1")}, [], "1 GB"),
            ("cgroup-tighter", {"SLURM_CPUS_PER_TASK": "2", "SLURM_MEM_PER_NODE": "8192",
                                "SOMATEM_SYSROOT": str(tmp / "v2")}, [], "1 GB"),
        ]:
            subprocess.run(["nextflow", "-C", "check.config", "run", "check.nf", "-w", name, *args],
                           cwd=tmp, check=True, env=env | allocation)
            log = (tmp / ".nextflow.log").read_text()
            assert "Unrecognized config option 'executor." not in log, name
            assert f"executor 'local' > cpus=2; memory={memory};" in log, name
            assert "peakRunning=1;" in log, name  # Each sample requests the entire memory budget.
        for sample in ("a", "b"):
            (tabular,) = (tmp / "node").glob(f"*/*/{sample}.ur100.btab")
            assert tabular.read_text().startswith("query\treference\t")
            assert "<Hit>" in tabular.with_suffix(".xml").read_text()
            script = (tabular.parent / ".command.sh").read_text()
            assert re.findall(r"--block-size (\S+)", script) == ["0.125", "0.125"]
            assert "--index-chunks 1" not in script
        print("PASS SeqScreen local budget and both DIAMOND outputs for two samples")


if __name__ == "__main__":
    main()

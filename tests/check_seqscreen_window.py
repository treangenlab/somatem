"""Check that SeqScreen windowing gives every fragment its own read ID. Needs only Python."""

from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def main():
    with tempfile.TemporaryDirectory(prefix="seqscreen-window-") as directory:
        tmp = Path(directory)
        # NCBI assemblies describe each contig after its accession.
        (tmp / "in.fa").write_text(f">c1.1 Bacillus anthracis, whole genome shotgun sequence\n{'ACGT' * 125}\n>c2\nACGT\n")
        subprocess.run([sys.executable, ROOT / "assets/seqscreen/scripts/split_window_input.py",
                        "--fasta", "in.fa", "--output", "out.fa", "--length", "200", "--overlap", "100"],
                       cwd=tmp, check=True, capture_output=True)
        lines = (tmp / "out.fa").read_text().splitlines()
        ids = [line[1:].split()[0] for line in lines[::2]]
        assert ids == ["c1.1_fragment_1_0-200", "c1.1_fragment_2_100-300", "c1.1_fragment_3_200-400",
                       "c1.1_fragment_4_300-500", "c2_fragment_1_0-4"], ids
        assert [len(seq) for seq in lines[1::2]] == [200, 200, 200, 200, 4]
        print("PASS SeqScreen window fragments have unique read IDs")


if __name__ == "__main__":
    main()

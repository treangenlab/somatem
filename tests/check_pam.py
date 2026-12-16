#!/usr/bin/env python3
"""Check PAM on a synthetic community with known genomes. Needs numpy.

Six genomes with distinct tetranucleotide composition and depth are cut into
contigs and joined by a graph. PAM must rank the true binning above shuffled,
merged, single-bin, partial and one-contig-per-bin alternatives, with and
without depth and graph evidence. Also covers the input parsers, graph
recruitment and the command line.
"""
import argparse
import gzip
import io
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import pam  # noqa: E402
import pigeon_iterate as controller  # noqa: E402

DEPTHS = [6, 14, 33, 75, 170, 400]
CONTIG_LENGTHS = [42000, 30000, 21000, 15000, 9000, 6000, 3500, 1800]


def markov_sequence(rng, transitions, length):
    """A sequence from a first-order chain, so each genome has its own 4-mer profile."""
    draws = rng.random(length)
    cumulative = np.cumsum(transitions, axis=1)
    out = np.empty(length, dtype=np.int64)
    state = 0
    for i in range(length):
        state = int(np.searchsorted(cumulative[state], draws[i]))
        out[i] = min(state, 3)
        state = out[i]
    return "".join("ACGT"[b] for b in out)


def community(seed=7):
    rng = np.random.default_rng(seed)
    contigs, truth, depth, pairs, shorts = {}, {}, {}, set(), {}
    for g, base_depth in enumerate(DEPTHS):
        transitions = rng.dirichlet(np.full(4, 1.5), size=4)
        names = []
        for i, length in enumerate(CONTIG_LENGTHS):
            name = f"g{g}_c{i}"
            contigs[name] = markov_sequence(rng, transitions, length)
            depth[name] = (float(base_depth * np.exp(rng.normal(0, 0.12))),)
            names.append(name)
        truth[f"g{g}"] = names
        for a, b in zip(names, names[1:]):
            pairs.add((a, b) if a < b else (b, a))
        # A 600 bp piece between two contigs of the genome: below every binner's length floor.
        short = f"g{g}_short"
        contigs[short] = markov_sequence(rng, transitions, 600)
        depth[short] = (float(base_depth),)
        shorts[short] = f"g{g}"
        for other in (names[0], names[-1]):
            pairs.add((other, short) if other < short else (short, other))
    # A repeat shared by two genomes and some sequence no binner should claim.
    contigs["repeat"] = markov_sequence(rng, np.full((4, 4), 0.25), 900)
    depth["repeat"] = (float(DEPTHS[0] + DEPTHS[1]),)
    for other in ("g0_c0", "g1_c0"):
        pairs.add((other, "repeat") if other < "repeat" else ("repeat", other))
    for i in range(6):
        contigs[f"stray{i}"] = markov_sequence(rng, rng.dirichlet(np.full(4, 1.5), size=4), 4000)
        depth[f"stray{i}"] = (float(rng.uniform(3, 300)),)
    return contigs, truth, depth, pairs, shorts


def alternatives(truth, seed=3):
    rng = np.random.default_rng(seed)
    pool = [c for members in truth.values() for c in members]
    shuffled = list(rng.permutation(pool))
    size = len(CONTIG_LENGTHS)
    genomes = list(truth.values())
    return {
        "pure": truth,
        "shuffled": {f"s{i}": shuffled[i * size:(i + 1) * size] for i in range(len(truth))},
        "one_bin": {"all": pool},
        "partial": {name: members[3:] for name, members in truth.items()},
        "pairs_merged": {f"m{i}": genomes[i] + genomes[i + 1] for i in range(0, len(genomes), 2)},
        "one_contig_per_bin": {c: [c] for c in pool},
    }


def score(contigs, bins, depth=None, pairs=None):
    return pam.compute(contigs.items(), bins, depth, pairs)


def check_ranking(contigs, truth, depth, pairs):
    table = {}
    for evidence, d, p in [("depth+graph", depth, pairs), ("depth", depth, None), ("composition", None, None)]:
        results = {name: score(contigs, bins, d, p) for name, bins in alternatives(truth).items()}
        table[evidence] = results
        best = results["pure"]["pam"]
        for name, result in results.items():
            print(f"{evidence:<12} {name:<19} PAM={result['pam']:.3f} R={result['recovery']:.3f} "
                  f"C={result['coherence']:.3f} G={result['closure']}")
            if name != "pure" and not (evidence != "depth+graph" and name == "one_contig_per_bin"):
                assert result["pam"] < best, (evidence, name, result["pam"], best)
    full = table["depth+graph"]
    assert full["pure"]["pam"] > 0.85 and full["pure"]["coherence"] > 0.85
    assert full["one_bin"]["pam"] < 0.5 * full["pure"]["pam"] and full["one_bin"]["limiting_axis"] == "coherence"
    assert full["shuffled"]["pam"] < 0.6 * full["pure"]["pam"]
    assert full["one_contig_per_bin"]["pam"] == 0.0 and full["one_contig_per_bin"]["limiting_axis"] == "closure"
    assert full["partial"]["limiting_axis"] == "recovery"
    # Merging two genomes must cost coherence on either kind of evidence alone.
    for evidence in ("depth", "composition"):
        assert table[evidence]["pairs_merged"]["coherence"] < table[evidence]["pure"]["coherence"] - 0.2
    # Without a graph nothing can see over-splitting; the axis is reported as unmeasured.
    assert table["depth"]["pure"]["closure"] is None and not table["depth"]["pure"]["evidence"]["graph"]
    assert full["pure"]["pam_core"] == table["depth"]["pure"]["pam"] == table["depth"]["pure"]["pam_core"]
    # Long contigs are counted in pieces; the pieces must add up to the whole.
    sequence = contigs["g0_c0"] + "N" + contigs["g1_c0"]
    whole = pam.tnf_counts(sequence)
    pam.TNF_CHUNK, chunk = 997, pam.TNF_CHUNK
    assert (pam.tnf_counts(sequence) == whole).all() and whole.sum() == len(sequence) - 3 - 4
    pam.TNF_CHUNK = chunk
    labels = {row["bin"]: row["labels"] for row in full["pairs_merged"]["bins"]}
    assert all("depth_mixed" in v for v in labels.values()), labels
    ledger = {entry["band"]: entry for entry in full["pure"]["ledger"]}
    assert ledger["<1kb"]["binned_bp"] == 0 and ledger["<1kb"]["bp"] == 6 * 600 + 900
    assert ledger["10-100kb"]["binned_bp"] == ledger["10-100kb"]["bp"]


def check_recruitment(contigs, truth, depth, pairs, shorts):
    lengths = {name: len(seq) for name, seq in contigs.items()}
    recruited = pam.recruit(truth, lengths, depth, pairs)
    assert recruited == shorts, recruited            # own short pieces, never the shared repeat
    assert pam.recruit(truth, lengths, None, pairs) == {}
    wrong_depth = dict(depth, g0_short=(depth["g0_short"][0] * 20,))
    assert "g0_short" not in pam.recruit(truth, lengths, wrong_depth, pairs)
    grown = {name: members + [c for c, b in recruited.items() if b == name] for name, members in truth.items()}
    before, after = score(contigs, truth, depth, pairs), score(contigs, grown, depth, pairs)
    assert after["pam"] > before["pam"] and after["closure"] > before["closure"]
    assert after["links"]["to_unbinned"] == 2        # only the repeat's two links stay open


def check_files(tmp, contigs, truth, depth, pairs, shorts):
    assembly = tmp / "assembly.fa.gz"
    with gzip.open(assembly, "wt") as handle:
        for name, seq in contigs.items():
            handle.write(f">{name} description\n{seq}\n")
    bins = tmp / "bins"
    bins.mkdir()
    for name, members in truth.items():
        with gzip.open(bins / f"{name}.fa.gz", "wt") as handle:
            for contig in members:
                handle.write(f">{contig}\n{contigs[contig]}\n")
    table = tmp / "contig2bin.tsv"
    table.write_text("".join(f"{c}\t{b}\n" for b, cs in truth.items() for c in cs))
    assert pam.load_bins(bins) == pam.load_bins(table) == truth

    # Flye style: contigs are paths of graph edges, and assembly_info.txt carries depth and the path.
    edge = {name: i + 1 for i, name in enumerate(contigs)}
    info = tmp / "assembly_info.txt"
    info.write_text("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n" + "".join(
        f"{name}\t{len(seq)}\t{depth[name][0]}\tN\tN\t1\t*\t*,{edge[name]},*\n" for name, seq in contigs.items()))
    flye_gfa = tmp / "flye.gfa.gz"
    with gzip.open(flye_gfa, "wt") as handle:
        handle.write("H\tVN:Z:1.0\n")
        for name in contigs:
            handle.write(f"S\tedge_{edge[name]}\t*\tdp:i:1\n")
        for a, b in sorted(pairs):
            handle.write(f"L\tedge_{edge[a]}\t+\tedge_{edge[b]}\t-\t0M\n")
    names = set(contigs)
    found, graph = pam.load_links(flye_gfa, names, pam.load_flye_paths(info))
    assert found == pairs and graph["mapping"] == ["contig_paths"], graph
    assert pam.load_flye_paths(tmp / "contig2bin.tsv") == {}
    assert pam.load_depth(info) == {c: (float(str(d[0])),) for c, d in depth.items()}

    # Other assemblers: segments named like contigs, or path lines.
    plain_gfa = tmp / "plain.gfa"
    plain_gfa.write_text("".join(f"S\t{name}\t*\n" for name in contigs)
                         + "".join(f"L\t{a}\t+\t{b}\t+\t0M\n" for a, b in sorted(pairs)))
    assert pam.load_links(plain_gfa, names)[0] == pairs
    path_gfa = tmp / "paths.gfa"
    path_gfa.write_text("S\tu1\t*\nS\tu2\t*\nS\tu3\t*\nL\tu1\t+\tu2\t+\t0M\n"
                        "P\tg0_c0\tu1+\t*\nP\tg0_c1\tu2-,u3+\t*\nP\tg0_c2\tu3+\t*\nP\tabsent\tu1+\t*\n")
    found, graph = pam.load_links(path_gfa, names)
    assert found == {("g0_c0", "g0_c1"), ("g0_c1", "g0_c2")} and graph["mapping"] == ["gfa_paths"]

    jgi = tmp / "jgi.depth.txt"
    jgi.write_text("contigName\tcontigLen\ttotalAvgDepth\ta.bam\ta.bam-var\tb.bam\tb.bam-var\n"
                   "x\t100\t7\t3.5\t1\t10.5\t2\n")
    assert pam.load_depth(jgi) == {"x": (3.5, 10.5)}
    coverage = tmp / "coverage.txt"
    coverage.write_text("#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n"
                        "x\t1\t100\t9\t100\t100\t12.25\t30\t60\n")
    assert pam.load_depth(coverage) == {"x": (12.25,)}
    plain = tmp / "plain.depth.tsv"
    plain.write_text("contig\tdepth\nx\t4\ny\tnot_a_number\n")
    assert pam.load_depth(plain) == {"x": (4.0,)}

    out, per_bin, grown = tmp / "pam.json", tmp / "bins.tsv", tmp / "recruited"
    subprocess.run([sys.executable, str(ROOT / "bin/pam.py"), "--assembly", str(assembly), "--bins", str(bins),
                    "--gfa", str(flye_gfa), "--contig-paths", str(info), "--out", str(out),
                    "--bins-tsv", str(per_bin), "--recruit-out", str(grown)], check=True)
    result = json.loads(out.read_text())
    expected = score(contigs, truth, depth, pairs)
    assert result["pam"] == expected["pam"] and result["schema_version"] == "pigeon.pam"
    assert result["recruitment"]["accepted"] and result["recruitment"]["contigs"] == len(shorts)
    assert result["recruitment"]["pam_after"] > result["pam"]
    assert per_bin.read_text().splitlines()[0].startswith("bin\tbp\tcontigs")
    regrown = pam.load_bins(grown)
    assert {b: set(cs) for b, cs in regrown.items()} == {
        b: set(cs) | {c for c, owner in shorts.items() if owner == b} for b, cs in truth.items()}
    assert dict(pam.iter_fasta(grown / "g0.fa"))["g0_short"] == contigs["g0_short"]

    # The iterative controller grows a selected bin set through the same command.
    args = argparse.Namespace(outdir=tmp / "controller", sample_id="s1", assembly=assembly, gfa=flye_gfa,
                              contig_paths=info, read_length=1000.0)
    log = io.StringIO()
    grown_dir, summary = controller.recruit_graph_neighbours(args, "semibin2", bins, log)
    assert summary["accepted"] and summary["contigs"] == len(shorts)
    assert grown_dir == tmp / "controller/selection/graph_recruited/s1/semibin2"
    assert set(pam.load_bins(grown_dir)["g3"]) == set(truth["g3"]) | {"g3_short"}
    assert "--recruit-out" in log.getvalue()
    unchanged, summary = controller.recruit_graph_neighbours(args, "metabat2", grown_dir, log)
    assert unchanged == grown_dir and summary["contigs"] == 0 and not summary["accepted"]

    failed = subprocess.run([sys.executable, str(ROOT / "bin/pam.py"), "--assembly", str(bins / "g0.fa.gz"),
                             "--bins", str(table), "--out", str(tmp / "bad.json")],
                            stderr=subprocess.PIPE, text=True)
    assert failed.returncode != 0 and "not in the assembly" in failed.stderr, failed.stderr
    assert not (tmp / "bad.json").exists()


def main():
    contigs, truth, depth, pairs, shorts = community()
    check_ranking(contigs, truth, depth, pairs)
    check_recruitment(contigs, truth, depth, pairs, shorts)
    with TemporaryDirectory(prefix="somatem-pam-") as directory:
        check_files(Path(directory), contigs, truth, depth, pairs, shorts)
    print("PASS ranking under each kind of evidence, labels, ledger, recruitment, parsers and command line")


if __name__ == "__main__":
    main()

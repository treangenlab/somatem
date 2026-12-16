#!/usr/bin/env python3
"""
PAM - Pigeon Appraisal Metric for any assembly + binning.

A reference-free, marker-free appraisal of a set of bins. It needs only the
assembly contigs and the bins, so it applies to any assembler and any binner.
Per-contig depth and an assembly graph are optional and add evidence.

Three axes, each in [0, 1]:

  recovery   Share of assembled bases placed in a bin.
  coherence  Purity proxy. For each bin, the weaker of
               depth coherence        share of bin bases whose depth sits inside
                                      the band expected for one genome
               composition coherence  1 - (tetranucleotide variance inside the
                                      bin / variance across the whole assembly)
             averaged over bins by size.
  closure    For each binned contig, the share of its assembly-graph
             adjacencies that stay inside its bin (1 for a contig with no
             adjacencies), averaged over binned bases. Links that cross bins or
             dangle into unbinned sequence count against it. Needs a graph.

PAM is the harmonic mean of the axes that could be measured, so a binning has
to do all of them at once: one bin holding the whole assembly has perfect
recovery and closure but no coherence, and every contig in its own bin has
perfect coherence but no closure. "pam_core" is the harmonic mean of recovery
and coherence alone; use it to compare runs where only some have a graph.

Limits: without a graph, or where the graph has no links, nothing here can see
a genome split across bins, so smaller bins score at least as well. The score
uses no marker genes; read it next to CheckM2 completeness and contamination.

The depth band follows the observation that read depth varies inside one
genome beyond sampling noise (GC bias, replication, mapping): a contig is
depth-coherent when |ln depth - ln bin median| <= z * sqrt(floor^2 + r / (d * L))
with a systematic floor of 0.18, r the read length, d the bin median depth and
L the contig length.

Usage:
  pam.py --assembly contigs.fa --bins bins_dir_or_contig2bin.tsv --out pam.json
         [--depth depth.tsv] [--gfa graph.gfa] [--contig-paths assembly_info.txt]

--depth accepts jgi_summarize_bam_contig_depths output, samtools coverage,
Flye assembly_info.txt, or a plain table of contig then one depth per sample.
--contig-paths is Flye's assembly_info.txt; it maps contigs to graph edges and
supplies depth when --depth is absent. Without it, GFA path (P) lines or
segments named like contigs are used.
"""

import argparse
import gzip
import json
import math
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

import numpy as np

SCHEMA = "pigeon.pam"
FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")
DEPTH_FLOOR = 0.18       # systematic within-genome spread of ln(depth)
DEPTH_Z = 2.5            # band half-width in standard deviations
DEPTH_MIN = 0.5          # depths are clamped here before taking logs
DEPTH_AGREE = 0.8        # share of samples that must sit inside the band
TNF_MIN_LEN = 1000       # shorter contigs carry too few 4-mers to compare
TNF_CHUNK = 1_000_000    # bases encoded at a time, bounding memory on very long contigs
SHARED_SEGMENT_MAX = 50  # a segment in more contigs than this is a hub, not an adjacency
BANDS = [("<1kb", 0, 1000), ("1-2.5kb", 1000, 2500), ("2.5-10kb", 2500, 10000),
         ("10-100kb", 10000, 100000), (">=100kb", 100000, math.inf)]
LABEL_DEPTH, LABEL_COMPOSITION, LABEL_CLOSURE = 0.75, 0.5, 0.5

Pair = Tuple[str, str]


# ---------------- input ----------------
def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def iter_fasta(path) -> Iterator[Tuple[str, str]]:
    name, chunks = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0] if line[1:].strip() else "", []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def fasta_names(path) -> List[str]:
    """Record names only, without building the sequences."""
    names = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">") and line[1:].strip():
                names.append(line[1:].split()[0])
    return names


def fasta_files(path: Path) -> List[Path]:
    return sorted(p for p in path.iterdir() if p.is_file() and str(p).endswith(FASTA_SUFFIXES))


def bin_id(path: Path) -> str:
    name = path.name[:-3] if path.name.endswith(".gz") else path.name
    return name.rsplit(".", 1)[0]


def load_bins(path: Path) -> Dict[str, List[str]]:
    """Bin -> contig names, from a directory of bin FASTAs or a contig<TAB>bin table."""
    bins: Dict[str, List[str]] = {}
    if path.is_dir():
        for fasta in fasta_files(path):
            names = fasta_names(fasta)
            if names:
                bins[bin_id(fasta)] = list(dict.fromkeys(names))
        return bins
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2 or line.startswith("#") or fields[0].lower() in ("contig", "contig_id", "@@sequenceid"):
                continue
            bins.setdefault(fields[1], []).append(fields[0])
    return {b: list(dict.fromkeys(cs)) for b, cs in bins.items()}


def _floats(values: List[str]) -> Optional[Tuple[float, ...]]:
    try:
        out = tuple(float(v) for v in values)
    except ValueError:
        return None
    return out if out and all(math.isfinite(v) for v in out) else None


def load_depth(path: Path) -> Dict[str, Tuple[float, ...]]:
    """Contig -> depth per sample. Rows that do not parse are skipped."""
    depth: Dict[str, Tuple[float, ...]] = {}
    columns: Optional[List[int]] = None
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if columns is None:
                head = [f.lower() for f in fields]
                if head[0] == "contigname":            # jgi_summarize_bam_contig_depths
                    columns = list(range(3, len(fields), 2)) or [2]
                    continue
                if head[0] == "#rname" and "meandepth" in head:   # samtools coverage
                    columns = [head.index("meandepth")]
                    continue
                if head[0] == "#seq_name" and "cov." in head:     # Flye assembly_info.txt
                    columns = [head.index("cov.")]
                    continue
                columns = list(range(1, len(fields)))
                if not columns or _floats(fields[1:]) is None:    # header of a plain table
                    continue
            if len(fields) <= max(columns, default=0):
                continue
            values = _floats([fields[i] for i in columns])
            if values is not None:
                depth[fields[0]] = values
    return depth


def load_flye_paths(path: Path) -> Dict[str, List[str]]:
    """Contig -> graph edge names from the graph_path column of Flye's assembly_info.txt."""
    paths: Dict[str, List[str]] = {}
    column = None
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if column is None:
                if fields[0] != "#seq_name" or "graph_path" not in fields:
                    return {}
                column = fields.index("graph_path")
                continue
            if len(fields) <= column:
                continue
            edges = []
            for token in fields[column].split(","):
                token = token.strip().lstrip("+-")
                if token.isdigit():
                    edges.append(f"edge_{token}")
            if edges:
                paths[fields[0]] = edges
    return paths


def load_links(gfa: Path, contigs: Set[str], flye_paths: Optional[Dict[str, List[str]]] = None
               ) -> Tuple[Set[Pair], Dict[str, object]]:
    """Contig adjacencies implied by an assembly graph.

    Segments are related to contigs by, in order: flye_paths, GFA path lines
    named like a contig, and segments named like a contig. Two contigs are
    adjacent when a link joins their segments or when they share a segment.
    """
    segments: Set[str] = set()
    links: List[Pair] = []
    path_lines: Dict[str, List[str]] = {}
    with open_text(gfa) as handle:
        for line in handle:
            kind = line[:1]
            if kind == "S":
                segments.add(line.split("\t", 2)[1].strip())
            elif kind == "L":
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 4:
                    links.append((fields[1], fields[3]))
            elif kind == "P":
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 3 and fields[1] in contigs:
                    path_lines[fields[1]] = [s.rstrip("+-") for s in fields[2].replace(";", ",").split(",") if s]

    owners: Dict[str, Set[str]] = defaultdict(set)
    sources = []
    for label, mapping in (("contig_paths", flye_paths or {}), ("gfa_paths", path_lines)):
        used = False
        for contig, path in mapping.items():
            if contig in contigs:
                for segment in path:
                    if segment in segments:
                        owners[segment].add(contig)
                        used = True
        if used:
            sources.append(label)
    named = segments & contigs
    for segment in named:
        owners[segment].add(segment)
    if named:
        sources.append("segment_names")

    pairs: Set[Pair] = set()

    def add(a: str, b: str):
        if a != b:
            pairs.add((a, b) if a < b else (b, a))

    for left, right in links:
        for a in owners.get(left, ()):
            for b in owners.get(right, ()):
                add(a, b)
    for members in owners.values():
        if 1 < len(members) <= SHARED_SEGMENT_MAX:
            ordered = sorted(members)
            for i, a in enumerate(ordered):
                for b in ordered[i + 1:]:
                    add(a, b)
    info = {"segments": len(segments), "links": len(links), "segments_on_contigs": len(owners),
            "contig_adjacencies": len(pairs), "mapping": sources}
    return pairs, info


# ---------------- composition ----------------
_CODE = np.full(256, 4, dtype=np.int64)
for _i, _base in enumerate("ACGT"):
    _CODE[ord(_base)] = _i
    _CODE[ord(_base.lower())] = _i


def _canonical_index() -> Tuple[np.ndarray, int]:
    index, seen = np.zeros(256, dtype=np.int64), {}
    for kmer in range(256):
        bases = [(kmer >> shift) & 3 for shift in (6, 4, 2, 0)]
        rc = 0
        for base in reversed(bases):
            rc = rc * 4 + (3 - base)
        index[kmer] = seen.setdefault(min(kmer, rc), len(seen))
    return index, len(seen)


_CANON, TNF_DIM = _canonical_index()


def tnf_counts(seq: str) -> np.ndarray:
    """Counts of the 136 strand-collapsed tetranucleotides; windows with non-ACGT are skipped."""
    counts = np.zeros(TNF_DIM)
    for start in range(0, max(len(seq) - 3, 0), TNF_CHUNK):
        piece = seq[start:start + TNF_CHUNK + 3]
        codes = _CODE[np.frombuffer(piece.encode("ascii", "replace"), dtype=np.uint8)]
        a, b, c, d = codes[:-3], codes[1:-2], codes[2:-1], codes[3:]
        valid = (a < 4) & (b < 4) & (c < 4) & (d < 4)
        kmers = (a * 64 + b * 16 + c * 4 + d)[valid]
        counts += np.bincount(_CANON[kmers], minlength=TNF_DIM)
    return counts


class _Spread:
    """Streaming tetranucleotide variance of a group of contigs around their pooled mean.

    Each contig's squared distance is reduced by the part expected from counting
    a finite number of 4-mers, so short contigs do not inflate the variance.
    """

    def __init__(self):
        self.total = np.zeros(TNF_DIM)
        self.squares = 0.0
        self.noise = 0.0
        self.members = 0

    def add(self, counts: np.ndarray):
        n = counts.sum()
        if n <= 0:
            return
        norm = float(np.dot(counts, counts)) / (n * n)
        self.total += counts
        self.squares += n * norm
        self.noise += 1.0 - norm
        self.members += 1

    def variance(self) -> Optional[float]:
        n = self.total.sum()
        if n <= 0:
            return None
        if self.members < 2:
            return 0.0
        within = self.squares - float(np.dot(self.total, self.total)) / n
        return max(0.0, within - self.noise) / n


# ---------------- depth ----------------
def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    return float(values[order][np.searchsorted(cumulative, cumulative[-1] / 2.0)])


def log_depth(values: Tuple[float, ...]) -> np.ndarray:
    return np.log(np.maximum(np.asarray(values, dtype=float), DEPTH_MIN))


def bin_depth_reference(lengths: np.ndarray, logs: np.ndarray) -> np.ndarray:
    return np.array([weighted_median(logs[:, s], lengths) for s in range(logs.shape[1])])


def depth_coherent(lengths: np.ndarray, logs: np.ndarray, reference: np.ndarray, read_length: float) -> np.ndarray:
    """True for contigs whose depth fits the bin's reference depth in enough samples."""
    sampling = read_length / (np.exp(reference)[None, :] * lengths[:, None])
    band = DEPTH_Z * np.sqrt(DEPTH_FLOOR ** 2 + sampling)
    inside = np.abs(logs - reference[None, :]) <= band
    return inside.mean(axis=1) >= DEPTH_AGREE


# ---------------- metric ----------------
def harmonic_mean(values: List[float]) -> float:
    if any(v <= 0 for v in values):
        return 0.0
    return len(values) / sum(1.0 / v for v in values)


def _round(value: Optional[float]) -> Optional[float]:
    return None if value is None else round(float(value), 6)


def compute(contigs: Iterable[Tuple[str, str]],
            bins: Dict[str, List[str]],
            depth: Optional[Dict[str, Tuple[float, ...]]] = None,
            pairs: Optional[Set[Pair]] = None,
            read_length: float = 1000.0,
            lengths_out: Optional[Dict[str, int]] = None) -> Dict[str, object]:
    """Score `bins` (bin -> contig names) against the assembly `contigs` (name, sequence)."""
    membership: Dict[str, List[str]] = defaultdict(list)
    for name, members in bins.items():
        for contig in members:
            membership[contig].append(name)

    lengths: Dict[str, int] = lengths_out if lengths_out is not None else {}
    assembly_spread = _Spread()
    bin_spread: Dict[str, _Spread] = {name: _Spread() for name in bins}
    for name, seq in contigs:
        lengths[name] = len(seq)
        if len(seq) >= TNF_MIN_LEN:
            counts = tnf_counts(seq)
            assembly_spread.add(counts)
            for owner in membership.get(name, ()):
                bin_spread[owner].add(counts)

    missing = [c for c in membership if c not in lengths]
    if missing:
        raise ValueError(f"{len(missing)} binned contigs are not in the assembly, e.g. {missing[:3]}")
    if not lengths:
        raise ValueError("The assembly has no contigs")

    samples = 0
    if depth:
        widths = {len(depth[c]) for c in lengths if c in depth}
        if len(widths) > 1:
            raise ValueError(f"Depth rows have differing numbers of samples: {sorted(widths)}")
        samples = widths.pop() if widths else 0
    assembly_variance = assembly_spread.variance()
    composition_ok = bool(assembly_variance and assembly_variance > 0)

    # Per binned contig: [adjacencies kept inside its bin, adjacencies leaving it].
    contig_links: Dict[str, List[int]] = defaultdict(lambda: [0, 0])
    link_counts = {"internal": 0, "cross_bin": 0, "to_unbinned": 0}
    graph_ok = False
    for a, b in pairs or ():
        if a not in lengths or b not in lengths:
            continue
        graph_ok = True
        owners_a, owners_b = set(membership.get(a, ())), set(membership.get(b, ()))
        if not owners_a and not owners_b:
            continue
        kept = bool(owners_a & owners_b)
        link_counts["internal" if kept else "cross_bin" if owners_a and owners_b else "to_unbinned"] += 1
        for contig, owners in ((a, owners_a), (b, owners_b)):
            if owners:
                contig_links[contig][0 if kept else 1] += 1

    def closure_of(members: Iterable[str]) -> Optional[float]:
        if not graph_ok:
            return None
        kept_bp = size = 0.0
        for contig in members:
            inside, outside = contig_links.get(contig, (0, 0))
            kept_bp += lengths[contig] * (inside / (inside + outside) if inside + outside else 1.0)
            size += lengths[contig]
        return kept_bp / size if size else None

    rows = []
    for name, members in bins.items():
        size = sum(lengths[c] for c in members)
        row = {"bin": name, "bp": size, "contigs": len(members), "median_depth": None,
               "depth_coherence": None, "composition_coherence": None, "coherence": None,
               "closure": closure_of(members),
               "internal_links": sum(contig_links.get(c, (0, 0))[0] for c in members),
               "external_links": sum(contig_links.get(c, (0, 0))[1] for c in members)}
        with_depth = [c for c in members if samples and c in depth and lengths[c] > 0]
        if with_depth:
            contig_lengths = np.array([lengths[c] for c in with_depth], dtype=float)
            logs = np.vstack([log_depth(depth[c]) for c in with_depth])
            reference = bin_depth_reference(contig_lengths, logs)
            fits = depth_coherent(contig_lengths, logs, reference, read_length)
            row["median_depth"] = [round(float(v), 3) for v in np.exp(reference)]
            row["depth_coherence"] = float(contig_lengths[fits].sum() / contig_lengths.sum())
        variance = bin_spread[name].variance()
        if composition_ok and variance is not None:
            row["composition_coherence"] = 1.0 - min(1.0, variance / assembly_variance)
        parts = [v for v in (row["depth_coherence"], row["composition_coherence"]) if v is not None]
        if parts:
            row["coherence"] = min(parts)
        labels = []
        if row["depth_coherence"] is not None and row["depth_coherence"] < LABEL_DEPTH:
            labels.append("depth_mixed")
        if row["composition_coherence"] is not None and row["composition_coherence"] < LABEL_COMPOSITION:
            labels.append("composition_mixed")
        if row["closure"] is not None and row["closure"] < LABEL_CLOSURE:
            labels.append("open_graph")
        row["labels"] = ",".join(labels)
        rows.append(row)

    def size_weighted(key: str) -> Optional[float]:
        scored = [(r[key], r["bp"]) for r in rows if r[key] is not None and r["bp"] > 0]
        weight = sum(w for _, w in scored)
        return sum(v * w for v, w in scored) / weight if weight else None

    total_bp = sum(lengths.values())
    binned_bp = sum(lengths[c] for c in membership)
    recovery = binned_bp / total_bp if total_bp else 0.0
    coherence = size_weighted("coherence")
    closure = closure_of(membership)

    axes = {"recovery": recovery, "coherence": coherence, "closure": closure}
    measured = {k: v for k, v in axes.items() if v is not None}
    pam = harmonic_mean(list(measured.values())) if coherence is not None else None
    pam_core = harmonic_mean([recovery, coherence]) if coherence is not None else None

    def mass(contig: str) -> float:
        return lengths[contig] * (sum(depth[contig]) / samples if samples and contig in depth else 0.0)

    ledger = []
    for label, low, high in BANDS:
        inside = [c for c, n in lengths.items() if low <= n < high]
        held = [c for c in inside if c in membership]
        entry = {"band": label, "contigs": len(inside), "bp": sum(lengths[c] for c in inside),
                 "binned_contigs": len(held), "binned_bp": sum(lengths[c] for c in held)}
        if samples:
            entry["read_mass"] = round(sum(mass(c) for c in inside), 3)
            entry["binned_read_mass"] = round(sum(mass(c) for c in held), 3)
        ledger.append(entry)

    for row in rows:
        for key in ("depth_coherence", "composition_coherence", "coherence", "closure"):
            row[key] = _round(row[key])
    result = {
        "schema_version": SCHEMA,
        "pam": _round(pam),
        "pam_core": _round(pam_core),
        "recovery": _round(recovery),
        "coherence": _round(coherence),
        "closure": _round(closure),
        "limiting_axis": min(measured, key=measured.get) if pam is not None else None,
        "depth_coherence": _round(size_weighted("depth_coherence")),
        "composition_coherence": _round(size_weighted("composition_coherence")),
        "evidence": {"depth_samples": samples, "composition": composition_ok, "graph": closure is not None},
        "counts": {"bins": len(bins), "contigs": len(lengths), "binned_contigs": len(membership),
                   "assembly_bp": total_bp, "binned_bp": binned_bp,
                   "contigs_in_several_bins": sum(len(v) > 1 for v in membership.values())},
        "links": link_counts,
        "parameters": {"depth_floor": DEPTH_FLOOR, "depth_z": DEPTH_Z, "depth_min": DEPTH_MIN,
                       "depth_agree": DEPTH_AGREE, "read_length": read_length, "tnf_min_len": TNF_MIN_LEN},
        "ledger": ledger,
        "bins": sorted(rows, key=lambda r: -r["bp"]),
    }
    if samples:
        total_mass = sum(e["read_mass"] for e in ledger)
        result["recovery_read_mass"] = _round(sum(e["binned_read_mass"] for e in ledger) / total_mass) if total_mass else None
    return result


# ---------------- graph recruitment ----------------
def recruit(bins: Dict[str, List[str]],
            lengths: Dict[str, int],
            depth: Optional[Dict[str, Tuple[float, ...]]],
            pairs: Optional[Set[Pair]],
            read_length: float = 1000.0,
            max_rounds: int = 3) -> Dict[str, str]:
    """Unbinned contigs to add to a bin: contig -> bin.

    A contig is recruited when every binned graph neighbour sits in the same
    bin and its depth fits that bin's depth band. Depth is required, since
    adjacency alone cannot tell a genome's own sequence from a shared repeat.
    """
    if not depth or not pairs:
        return {}
    owner: Dict[str, Optional[str]] = {}
    for name, members in bins.items():
        for contig in members:
            owner[contig] = None if contig in owner else name
    reference: Dict[str, np.ndarray] = {}
    for name, members in bins.items():
        held = [c for c in members if owner.get(c) == name and c in depth and lengths.get(c, 0) > 0]
        if held:
            reference[name] = bin_depth_reference(np.array([lengths[c] for c in held], dtype=float),
                                                  np.vstack([log_depth(depth[c]) for c in held]))
    neighbours: Dict[str, Set[str]] = defaultdict(set)
    for a, b in pairs:
        neighbours[a].add(b)
        neighbours[b].add(a)

    recruited: Dict[str, str] = {}
    for _ in range(max_rounds):
        added: Dict[str, str] = {}
        for contig, adjacent in neighbours.items():
            if contig in owner or contig not in depth or lengths.get(contig, 0) <= 0:
                continue
            if any(n in owner and owner[n] is None for n in adjacent):
                continue
            targets = {owner[n] for n in adjacent if n in owner}
            if len(targets) != 1:
                continue
            target = next(iter(targets))
            if target not in reference:
                continue
            fits = depth_coherent(np.array([float(lengths[contig])]), log_depth(depth[contig])[None, :],
                                  reference[target], read_length)
            if fits[0]:
                added[contig] = target
        if not added:
            break
        owner.update(added)
        recruited.update(added)
    return recruited


def write_recruited(bins_dir: Path, assembly: Path, recruited: Dict[str, str], out_dir: Path):
    """Copy the bin FASTAs to out_dir, uncompressed, and append each bin's recruited contigs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    targets = {}
    for fasta in fasta_files(bins_dir):
        targets[bin_id(fasta)] = out_dir / f"{bin_id(fasta)}.fa"
        with open_text(fasta) as reader, open(targets[bin_id(fasta)], "w") as writer:
            shutil.copyfileobj(reader, writer)
    wanted = set(recruited)
    for name, seq in iter_fasta(assembly):
        if name in wanted:
            with open(targets[recruited[name]], "a") as writer:
                writer.write(f">{name}\n")
                for start in range(0, len(seq), 80):
                    writer.write(seq[start:start + 80] + "\n")


# ---------------- entry points ----------------
def appraise(assembly: Path, bins_path: Path, depth_path: Optional[Path] = None, gfa: Optional[Path] = None,
             contig_paths: Optional[Path] = None, read_length: float = 1000.0,
             recruit_out: Optional[Path] = None) -> Dict[str, object]:
    """Load inputs from files and score them; optionally write graph-recruited bins."""
    bins = load_bins(bins_path)
    if not bins:
        raise ValueError(f"No bins found in {bins_path}")
    depth_source = depth_path or contig_paths
    depth = load_depth(depth_source) if depth_source else None
    lengths: Dict[str, int] = {}
    pairs, graph = None, None
    if gfa:
        pairs, graph = load_links(gfa, set(fasta_names(assembly)),
                                  load_flye_paths(contig_paths) if contig_paths else None)
    result = compute(iter_fasta(assembly), bins, depth, pairs, read_length, lengths)
    if graph is not None:
        result["graph"] = graph
    if recruit_out is not None:
        if not bins_path.is_dir():
            raise ValueError("--recruit-out needs --bins to be a directory of bin FASTAs")
        recruited = recruit(bins, lengths, depth, pairs, read_length)
        summary = {"contigs": len(recruited), "bp": sum(lengths[c] for c in recruited),
                   "pam_before": result["pam"], "pam_after": None, "accepted": False}
        if recruited:
            grown = {name: list(members) for name, members in bins.items()}
            for contig, name in recruited.items():
                grown[name].append(contig)
            after = compute(iter_fasta(assembly), grown, depth, pairs, read_length)
            summary["pam_after"] = after["pam"]
            summary["accepted"] = (after["pam"] or 0.0) >= (result["pam"] or 0.0)
            if summary["accepted"]:
                write_recruited(bins_path, assembly, recruited, recruit_out)
                summary.update(recovery_after=after["recovery"], coherence_after=after["coherence"],
                               closure_after=after["closure"], bins_dir=str(recruit_out))
        result["recruitment"] = summary
    return result


def write_bins_table(path: Path, result: Dict[str, object]):
    columns = ["bin", "bp", "contigs", "median_depth", "depth_coherence", "composition_coherence",
               "coherence", "closure", "internal_links", "external_links", "labels"]
    with open(path, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in result["bins"]:
            cells = []
            for column in columns:
                value = row[column]
                if isinstance(value, list):
                    value = ",".join(str(v) for v in value)
                cells.append("" if value is None else str(value))
            handle.write("\t".join(cells) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--assembly", required=True, type=Path, help="all assembled contigs, FASTA(.gz)")
    parser.add_argument("--bins", required=True, type=Path,
                        help="directory of bin FASTAs, or a contig<TAB>bin table")
    parser.add_argument("--depth", type=Path, help="per-contig depth table")
    parser.add_argument("--gfa", type=Path, help="assembly graph, GFA(.gz)")
    parser.add_argument("--contig-paths", type=Path, help="Flye assembly_info.txt")
    parser.add_argument("--read-length", type=float, default=1000.0,
                        help="typical read length, sets the sampling part of the depth band")
    parser.add_argument("--out", required=True, type=Path, help="JSON output")
    parser.add_argument("--bins-tsv", type=Path, help="also write the per-bin table here")
    parser.add_argument("--recruit-out", type=Path,
                        help="write bins with graph-recruited contigs here, if PAM does not fall")
    args = parser.parse_args()
    if args.read_length <= 0:
        parser.error("--read-length must be positive")
    for label in ("assembly", "bins", "depth", "gfa", "contig_paths"):
        path = getattr(args, label)
        if path is not None and not path.exists():
            parser.error(f"--{label.replace('_', '-')} does not exist: {path}")
    try:
        result = appraise(args.assembly, args.bins, args.depth, args.gfa, args.contig_paths,
                          args.read_length, args.recruit_out)
    except ValueError as exc:
        sys.exit(f"pam.py: {exc}")
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    if args.bins_tsv:
        write_bins_table(args.bins_tsv, result)

    def show(value):
        return "n/a" if value is None else f"{value:.3f}"
    print(f"PAM {show(result['pam'])}  recovery {show(result['recovery'])}  coherence {show(result['coherence'])}  "
          f"closure {show(result['closure'])}  bins {result['counts']['bins']}  limiting {result['limiting_axis']}")


if __name__ == "__main__":
    main()

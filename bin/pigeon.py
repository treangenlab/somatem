#!/usr/bin/env python3

# Author: Austin Marshall
# Date: 26/Oct/25

"""
Pigeon - post-hoc branchwater/sourmash comparison (unitigs from GFA)

Compares:
  * Unitigs (from: gfatools asm -u <assembly.gfa>)
  * Assembly contigs (FASTA or .sig.zip)
  * Bins (FASTA directory or .sig.zip of bins)

Outputs an HTML with:
  * Headline figures: PAM, graph in bins, assembled but unbinned, Pigeon loss
  * Greedy cumulative curve: fraction of unitig hashes explained vs #bins
  * Unitigs partition: in bins / assembled not binned / bins only / neither
  * PAM axes, the Pigeon loss profile and a per-bin table with PAM's bin scores
  * Jaccard heatmap + MDS map (unitigs/assembly/bins)

The report is one self-contained file (bin/pigeon_html.py): no CDN, opens offline.

Inputs:
  --gfa assembly.gfa   (required unless --unitigs-fa/--unitigs-sig given)
  --assembly contigs.fasta(.gz) or .sig.zip
  --bins_dir dir of bin FASTAs or a .sig.zip of bins

Dependencies:
    * sourmash
    * sourmash-minimal
    * biopython
    * gfatools (for unitig extraction)
    * python-rocksdb
    * numpy
    * tqdm
    * pandas
    * pigz

PAM comes from bin/pam.py: the harmonic mean of recovery, bin coherence (a
purity proxy from depth and composition) and graph closure. novel_metrics.json
holds the score as "pam", its axes as "pam_recovery", "pam_coherence" and
"pam_closure", and the full result with per-bin rows under "pam_detail".
--contig-paths and --depth add evidence.
"""

import os, sys, json, argparse, subprocess, gzip, struct, shutil, math
from pathlib import Path
from typing import Dict, List, Tuple, Set, Iterable, Optional

import numpy as np
from sourmash import load_file_as_signatures, MinHash
from sourmash.signature import SourmashSignature

import pam as pam_metric
import pigeon_html as ph

# Optional RocksDB
try:
    import rocksdb  # type: ignore
    HAVE_ROCKS = True
except Exception:
    HAVE_ROCKS = False


PIGEON_LOSS_MODEL = "adaptive_focus_v1"
PIGEON_LOSS_COMPONENTS = [
    "missing_bin_recovery",
    "unexplained_unitigs",
    "assembly_bin_discordance",
    "fragmented_recovery",
    "support_imbalance",
    "novelty_partition_distance",
]


# ---------------- I/O helpers ----------------
def ensure_dir(p: Path):
    """Create directory and any missing parent directories."""
    p.mkdir(parents=True, exist_ok=True)

def open_maybe_gzip(path, mode="rt"):
    """Open file, automatically handling gzip compression based on extension."""
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)

def safe_name(s: str) -> str:
    """Sanitize string for use as filename (alphanumeric, dash, underscore, dot only)."""
    allowed = set("-_.")
    return "".join(ch if ch.isalnum() or ch in allowed else "_" for ch in s)[:200]

def format_name(s: str) -> str:
    """Signature name or source path -> a safe basename."""
    return safe_name(Path(s).name)

def display_name(s: str) -> str:
    """Label for the report: the bin FASTA's name without its extension, matching pam.bin_id."""
    name = Path(s).name
    return pam_metric.bin_id(Path(name)) if name.endswith(pam_metric.FASTA_SUFFIXES) else name


def require_path(path: str, label: str) -> Path:
    p = Path(path)
    if not p.exists():
        raise SystemExit(f"{label} does not exist: {p}")
    return p


def fasta_inputs(path: Path) -> List[str]:
    return [
        str(f) for f in sorted(path.iterdir())
        if f.is_file() and any(str(f).endswith(ext) for ext in (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz"))
    ]


# ---------------- GFA -> unitigs ----------------
def extract_unitigs_from_gfa(gfa_path: str, out_fa: Path):
    """
    Ensure FASTA output for unitigs.
    `gfatools asm -u` produces a GFA then convert to FASTA.
    """
    # Run asm -u and capture stdout
    p1 = subprocess.run(
        ["gfatools", "asm", "-u", gfa_path],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True
    )
    data = p1.stdout

    # FASTA should have '>' at start or soon after newlines
    def looks_like_fasta(b: bytes) -> bool:
        return b.startswith(b">") or b"\n>" in b[:1_000_000]

    if not looks_like_fasta(data):
        # Convert GFA -> FASTA
        p2 = subprocess.run(
            ["gfatools", "gfa2fa", "-"],
            input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True
        )
        data = p2.stdout

    # Basic sanity check
    if not data or not looks_like_fasta(data):
        raise RuntimeError(
            "Unitig conversion did not yield FASTA. "
            "Check that your GFA has segment sequences and try upgrading gfatools."
        )

    with open(out_fa, "wb") as w:
        w.write(data)


# ---------------- Sketching ----------------
def singlesketch(path: str, name: str, ks: List[int], scaled: int, seed: int, out_sig: Path):
    cmd = ["sourmash", "scripts", "singlesketch", path, "-o", str(out_sig), "--name", name]
    for ki in ks:
        cmd += ["-p", f"k={ki},scaled={scaled},seed={seed}"]
    subprocess.run(cmd, check=True)

def sketch_many(files: List[str], ks: List[int], scaled: int, seed: int, out_sig: Path):
    lst = out_sig.with_suffix(".list.txt")
    with open(lst, "w") as f:
        for p in files:
            f.write(str(p) + "\n")
    cmd = [
        "sourmash", "sketch", "dna",
        "--from-file", str(lst),
        "-o", str(out_sig),
    ]
    for ki in ks:
        cmd += ["-p", f"k={ki},scaled={scaled},seed={seed}"]
    subprocess.run(cmd, check=True)
    try:
        os.remove(lst)
    except Exception:
        pass


# ---------------- Signatures & math ----------------
def load_sig_zip(sig_zip: str, ksize: int) -> List[SourmashSignature]:
    return list(load_file_as_signatures(sig_zip, ksize=ksize))

def get_hash_set(sig: SourmashSignature) -> Set[int]:
    mh = sig.minhash
    return set(mh.hashes.keys()) if hasattr(mh, "hashes") else set(mh.get_mins())

def jaccard(A: Set[int], B: Set[int]) -> float:
    if not A and not B:
        return 1.0
    if not A or not B:
        return 0.0
    I = len(A & B); U = len(A | B)
    return I / U if U else 0.0


def clamp01(value: float) -> float:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return 0.0
    if math.isnan(x) or math.isinf(x):
        return 0.0
    return max(0.0, min(1.0, x))


def adaptive_focus_loss(components: Dict[str, float]) -> Tuple[float, Dict[str, float], float]:
    """Return an adaptive bounded loss, focus weights, and temperature.

    This is intentionally not a static weighted sum. Each component is a
    normalized deficit where 0 is ideal and 1 is poor. The candidate's own
    deficit spread controls the softmax temperature, and the softmax-derived
    focus weights make the largest current failure mode lead the objective.
    """
    clean = {key: clamp01(value) for key, value in components.items()}
    if not clean:
        return 0.0, {}, 0.0

    values = list(clean.values())
    mean = sum(values) / float(len(values))
    variance = sum((value - mean) ** 2 for value in values) / float(len(values))
    temperature = 2.0 + (12.0 * math.sqrt(variance))

    max_value = max(values)
    scaled = {
        key: math.exp(temperature * (value - max_value))
        for key, value in clean.items()
    }
    total = sum(scaled.values()) or 1.0
    focus = {key: value / total for key, value in scaled.items()}
    loss = sum(focus[key] * clean[key] for key in clean)
    return clamp01(loss), focus, temperature


def dominant_loss_component(components: Dict[str, float], focus: Dict[str, float]) -> str:
    if not components:
        return ""
    return max(
        components,
        key=lambda key: (clamp01(components.get(key, 0.0)) * clamp01(focus.get(key, 0.0)), clamp01(components.get(key, 0.0))),
    )


def loss_profile_rows(metrics: Dict) -> List[Dict[str, float]]:
    components = metrics.get("pigeon_loss_components", {}) or {}
    focus = metrics.get("pigeon_loss_focus", {}) or {}
    rows = []
    for name in PIGEON_LOSS_COMPONENTS:
        value = clamp01(components.get(name, 0.0))
        weight = clamp01(focus.get(name, 0.0))
        rows.append({
            "component": name,
            "defect": value,
            "focus": weight,
            "contribution": value * weight,
        })
    rows.sort(key=lambda row: row["contribution"], reverse=True)
    return rows


# ---------------- RocksDB helpers ----------------
def to_key(h: int) -> bytes:
    # store as unsigned 64-bit big-endian
    return struct.pack(">Q", h & 0xFFFFFFFFFFFFFFFF)

class HashDB:
    """Single-CF RocksDB with namespaced keys:
       b'U' (unitigs), b'A' (assembly), b'B' (bins_union).
    """
    def __init__(self, dbpath: Path):
        self.ok = HAVE_ROCKS
        self.db = None
        if not self.ok:
            print("[DB] python-rocksdb not available; skipping DB creation.")
            return
        ensure_dir(dbpath)
        opts = rocksdb.Options()
        opts.create_if_missing = True
        opts.max_open_files = 64
        self.db = rocksdb.DB(str(dbpath), opts)

    def put_set(self, prefix: bytes, S: Set[int]):
        if not self.ok or self.db is None:
            return
        wb = rocksdb.WriteBatch()
        for h in S:
            wb.put(prefix + to_key(h), b"1")
        self.db.write(wb)


# ---------------- Metric compute ----------------
def compute_novel_metrics(sets: Dict[str, Set[int]], bin_names: List[str], primary_key: str):
    Uset = sets.get(primary_key, set())          # unitigs
    A     = sets.get("assembly", set())          # assembly contigs
    if not Uset:
        raise ValueError(f"Primary signature has no hashes: {primary_key}")
    if not A:
        raise ValueError("Assembly signature has no hashes")
    if not bin_names:
        raise ValueError("No bin signatures were provided")
    Bunion = set().union(*(sets[n] for n in bin_names)) if bin_names else set()

    Uall = A | Bunion
    UA   = Uset & A
    UB   = Uset & Bunion
    U_only    = Uset - Uall
    U_A_not_B = UA - Bunion
    U_B_not_A = UB - A
    U_both    = Uset & A & Bunion

    # Greedy cumulative coverage of primary (unitigs) by bins
    covered = set()
    curve = []
    ordered_bins = sorted(bin_names, key=lambda b: len((sets[b] & Uset) - covered), reverse=True)
    for i, b in enumerate(ordered_bins, 1):
        new = (sets[b] & Uset) - covered
        covered |= new
        curve.append((i, b, len(covered)))

    per_bin_explained = [(b, len(sets[b] & Uset)) for b in bin_names]
    per_bin_explained.sort(key=lambda x: x[1], reverse=True)

    Un = len(Uset) if Uset else 1

    # AUC of cumulative explained fraction vs bins (normalized by mean(y))
    if curve:
        ys = [v / float(Un) for _, _, v in curve]
        auc_norm = float(sum(ys)) / float(len(ys))
    else:
        auc_norm = 0.0

    frac_U_only  = (len(U_only) / Un)
    frac_U_in_A  = (len(UA)     / Un)
    frac_U_in_B  = (len(UB)     / Un)
    frac_U_Aonly = (len(U_A_not_B) / Un)
    frac_U_Bonly = (len(U_B_not_A) / Un)
    frac_U_both  = (len(U_both) / Un)


    # Pigeon novelty loss: a bounded adaptive objective for iterative binning.
    # Lower is better. Components are normalized deficits; the final loss is an
    # adaptive focus mean, so the dominant current failure mode leads the search
    # without fixed component weights.
    novelty_partition_distance = math.sqrt(clamp01(1.0 - math.sqrt(clamp01(frac_U_both))))
    loss_components = {
        "missing_bin_recovery": clamp01(1.0 - frac_U_in_B),
        "unexplained_unitigs": clamp01(frac_U_only),
        "assembly_bin_discordance": clamp01(frac_U_Aonly + frac_U_Bonly),
        "fragmented_recovery": clamp01(1.0 - auc_norm),
        "support_imbalance": clamp01(abs(frac_U_Aonly - frac_U_Bonly)),
        "novelty_partition_distance": novelty_partition_distance,
    }
    pigeon_loss, loss_focus, loss_temperature = adaptive_focus_loss(loss_components)
    dominant_component = dominant_loss_component(loss_components, loss_focus)

    return {
        f"|{primary_key}|": len(Uset), "|A|": len(A), "|B|": len(Bunion), "|U|": len(Uall),
        f"|{primary_key}∩A|": len(UA), f"|{primary_key}∩B|": len(UB),
        f"frac_{primary_key}_in_A": frac_U_in_A,
        f"frac_{primary_key}_in_B": frac_U_in_B,
        f"frac_{primary_key}_only": frac_U_only,
        f"frac_{primary_key}_A_not_B": frac_U_Aonly,
        f"frac_{primary_key}_B_not_A": frac_U_Bonly,
        f"frac_{primary_key}_both": frac_U_both,
        "counts": {
            "A_only": len(U_A_not_B),
            "B_only": len(U_B_not_A),
            "both": len(U_both),
            "unexplained": len(U_only),
        },
        "cum_bins_curve": curve,
        "per_bin_explained": per_bin_explained[:50],
        "ordered_bins": ordered_bins,
        "auc_norm": auc_norm,
        "pigeon_loss": pigeon_loss,
        "pigeon_loss_score": 1.0 - pigeon_loss,
        "pigeon_loss_components": loss_components,
        "pigeon_loss_focus": loss_focus,
        "pigeon_loss_temperature": loss_temperature,
        "pigeon_loss_model": PIGEON_LOSS_MODEL,
        "pigeon_loss_component_order": PIGEON_LOSS_COMPONENTS,
        "pigeon_loss_dominant_component": dominant_component,
        "pigeon_loss_profile": loss_profile_rows({
            "pigeon_loss_components": loss_components,
            "pigeon_loss_focus": loss_focus,
        }),
    }


def pam_metrics(args, sketch_inputs: bool) -> Dict:
    """PAM needs contig sequences and bin membership, so sketch-only inputs are skipped."""
    if sketch_inputs:
        return {"schema_version": pam_metric.SCHEMA, "pam": None, "skipped": "needs FASTA assembly and bins"}
    try:
        return pam_metric.appraise(
            Path(args.assembly), Path(args.bins_dir),
            depth_path=Path(args.depth) if args.depth else None,
            gfa=Path(args.gfa) if args.gfa else None,
            contig_paths=Path(args.contig_paths) if args.contig_paths else None,
            read_length=args.read_length,
        )
    except ValueError as exc:
        print(f"[pam] WARNING: PAM was not computed: {exc}", file=sys.stderr)
        return {"schema_version": pam_metric.SCHEMA, "pam": None, "error": str(exc)}


# ---------------- Report ----------------
FLAGS = {"depth_mixed": "mixed depth", "composition_mixed": "mixed composition", "open_graph": "open graph"}
PAM_AXES = [
    ("recovery", "Recovery", "Assembled bases placed in a bin"),
    ("coherence", "Coherence", "Bins that look like one genome"),
    ("closure", "Closure", "Graph links that stay inside a bin"),
]


def classical_mds(D: np.ndarray) -> np.ndarray:
    N = len(D)
    H = np.eye(N) - np.ones((N, N)) / N
    w, V = np.linalg.eigh(-0.5 * H @ (D ** 2) @ H)
    idx = np.argsort(-w)[:2]
    return V[:, idx] * np.sqrt(np.maximum(w[idx], 0) + 1e-12)


def pam_card(detail: Dict) -> str:
    if detail.get("pam") is None:
        reason = detail.get("error") or detail.get("skipped") or "no bin had depth or composition evidence"
        return ph.card("PAM axes", ph.Raw(f'<p class="prose">Not computed: {ph.esc(reason)}</p>'))
    limiting = detail.get("limiting_axis")
    rows = []
    for key, name, what in PAM_AXES:
        if key == "coherence":
            what += f" · depth {ph.score(detail.get('depth_coherence'))} · composition {ph.score(detail.get('composition_coherence'))}"
        value = detail.get(key)
        rows.append([ph.named(name, what if value is not None else "No graph links to measure"),
                     ph.meter(value, key == limiting), ph.score(value),
                     ph.tag("holds PAM back", lead=True) if key == limiting else ""])
    evidence, links = detail.get("evidence", {}), detail.get("links", {})
    samples = evidence.get("depth_samples") or 0
    used = ([f"depth from {ph.plural(samples, 'sample')}"] if samples else []) \
        + (["composition"] if evidence.get("composition") else []) \
        + ([f"{ph.count(links.get('internal', 0))} graph links inside bins, {ph.count(links.get('cross_bin', 0))} between bins, "
            f"{ph.count(links.get('to_unbinned', 0))} to unbinned contigs"] if evidence.get("graph") else [])
    body = ph.table(["Axis", "", "Score", ""], rows, num={2}, lead={i for i, a in enumerate(PAM_AXES) if a[0] == limiting})
    return ph.card("PAM axes", ph.Raw(body + f'<p class="sub" style="margin-top:12px">Evidence used: {ph.esc(", ".join(used) or "none")}</p>'),
                   "PAM is the harmonic mean of three 0 to 1 axes, so a binning has to do all three at once. "
                   "The lowest axis decides the score")


def loss_card(M: Dict) -> str:
    profile = M.get("pigeon_loss_profile", [])
    rows = [[ph.named(*ph.LOSS_LABELS.get(r["component"], (ph.words(r["component"]), ""))),
             ph.meter(r["defect"], i == 0 and r["contribution"] > 0),
             ph.score(r["defect"]), ph.pct(r["focus"], 0), ph.score(r["contribution"])]
            for i, r in enumerate(profile)]
    lead = {0} if profile and profile[0]["contribution"] > 0 else set()
    return ph.card("Pigeon loss profile",
                   ph.table(["Shortfall", "", "Size", "Weight", "Adds to loss"], rows, num={2, 3, 4}, lead=lead),
                   f"Six ways a binning can fall short of the graph, each 0 to 1. The weights come from this profile, "
                   f"so the largest shortfall leads. Their weighted sum is the loss, {ph.score(M.get('pigeon_loss'))}")


def make_report(outdir: Path,
                names: List[str],
                sets: Dict[str, Set[int]],
                ksize: int, scaled: int, seed: int,
                novel_metrics: Dict,
                primary_key: str,
                top_bins: int = 20,
                sample_id: str = ""):
    ensure_dir(outdir)
    M = novel_metrics
    bins = names[2:]
    label = {n: display_name(n) for n in names}
    graph = sets[primary_key]
    total = float(len(graph)) or 1.0
    frac = {"both": M[f"frac_{primary_key}_both"], "asm": M[f"frac_{primary_key}_A_not_B"],
            "bins": M[f"frac_{primary_key}_B_not_A"], "none": M[f"frac_{primary_key}_only"]}
    hashes = dict(zip(("both", "asm", "bins", "none"),
                      (M["counts"][k] for k in ("both", "A_only", "B_only", "unexplained"))))
    in_bins, in_contigs = M[f"frac_{primary_key}_in_B"], M[f"frac_{primary_key}_in_A"]
    detail = M.get("pam_detail") or {}
    pam, limiting = M.get("pam"), detail.get("limiting_axis")
    profile = M.get("pigeon_loss_profile", [])

    # Lede and headline figures
    lede = (f"<b>{ph.plural(len(bins), 'bin')} hold{'' if len(bins) != 1 else 's'} "
            f"{ph.pct(in_bins)} of the assembly graph.</b> {ph.pct(frac['asm'])} was assembled but not binned")
    lede += f", and {ph.pct(frac['none'])} is in neither the contigs nor the bins. " if frac["none"] >= 0.0005 else ". "
    if pam is not None:
        lede += f"PAM is {ph.score(pam)}" + (f", held back most by {limiting} at {ph.score(detail.get(limiting))}." if limiting else ".")
    else:
        lede += "PAM was not computed for this run."
    tiles = ph.tiles([
        ("PAM score", ph.score(pam), f"limited by {limiting}, {ph.score(detail.get(limiting))}" if limiting
         else "not computed for this run" if pam is None else "0 to 1, higher is better"),
        ("Graph in bins", ph.pct(in_bins), f"{ph.count(M[f'|{primary_key}∩B|'])} of {ph.count(total)} unitig hashes"),
        ("Assembled, not binned", ph.pct(frac["asm"]), f"{ph.count(hashes['asm'])} unitig hashes"),
        ("Pigeon loss", ph.score(M.get("pigeon_loss")),
         "lower is better" + (f", led by {ph.loss_label(profile[0]['component']).lower()}" if profile else "")),
    ])

    # Recovery curve: the greedy order, also the row order of the bins table
    curve = [(b, covered / total) for _, b, covered in M.get("cum_bins_curve", [])]
    ys = [y for _, y in curve]
    gains = [y - prev for y, prev in zip(ys, [0.0] + ys)]
    half = next((i for i, y in enumerate(ys, 1) if y >= ys[-1] / 2), 0) if ys else 0
    step = next(s for s in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if len(ys) / s <= 10)
    chart = ph.line_chart(
        list(range(1, len(ys) + 1)), ys, y_ticks=[0, 0.25, 0.5, 0.75, 1], y_fmt=lambda t: f"{t:.0%}",
        x_ticks=[i for i in range(1, len(ys) + 1) if i % step == 0 or (i == 1 and step > 1)],
        x_title="Bins added, largest new contribution first", area=True, end_label=ph.pct(ys[-1]),
        ref=(in_contigs, f"In the contigs {ph.pct(in_contigs)}"), label="Share of the assembly graph explained as bins are added",
        tips=[f"{ph.plural(i, 'bin')}: {ph.pct(y)}\n{label[b]} adds {ph.pct(g)}"
              for i, ((b, y), g) in enumerate(zip(curve, gains), 1)])
    curve_card = ph.card(
        "Graph explained as bins are added", chart,
        f"Each step adds the bin that explains the most graph not yet covered. A fast climb that flattens means a few bins "
        f"carry the recovery; a long shallow climb means it is spread thin. Here the first {half} of {len(ys)} bins "
        f"supply half of what the bins explain. The dashed line is the ceiling: what the contigs themselves hold")

    split_rows = [[ph.named(name, what, swatch=key), ph.count(hashes[key]), ph.pct(frac[key])]
                  for key, name, what in ph.PARTS]
    split_card = ph.card(
        "Where the graph went",
        ph.Raw(ph.partition(frac, tall=True) + '<div style="height:16px"></div>'
               + ph.table(["", "Hashes", "Share"], split_rows, num={1, 2})),
        "Every unitig hash of the assembly graph, sorted by whether the contigs and the bins contain it")

    # Bins, in curve order, joined to PAM's per-bin rows by bin name
    held = {b: len(sets[b] & graph) / total for b in bins}
    most = max(held.values(), default=0.0) or 1.0
    per_bin = {row["bin"]: row for row in detail.get("bins", [])}
    has_pam = any(label[b] in per_bin for b, _ in curve)
    headers = ["Order", "Bin", "Graph held", "", "New to the curve", "Running total"]
    if has_pam:
        headers += ["Size", "Contigs", "Depth coherence", "Composition coherence", "Closure", "Flags"]
    rows = []
    for i, ((b, y), gain) in enumerate(zip(curve[:top_bins], gains), 1):
        cells = [i, label[b], ph.pct(held[b]), ph.meter(held[b] / most), ph.pct(gain), ph.pct(y)]
        if has_pam:
            r = per_bin.get(label[b], {})
            flags = ph.Raw(" ".join(ph.tag(FLAGS.get(f, ph.words(f))) for f in (r.get("labels") or "").split(",") if f))
            cells += [ph.bp(r.get("bp")), ph.count(r.get("contigs")), ph.score(r.get("depth_coherence")),
                      ph.score(r.get("composition_coherence")), ph.score(r.get("closure")), flags]
        rows.append(cells)
    more = (f'<p class="sub" style="margin-top:12px">The first {top_bins} of {len(curve)} bins. '
            f'<code>novel_metrics.json</code> holds the full order under <code>cum_bins_curve</code></p>'
            if len(curve) > top_bins else "")
    bins_card = ph.card(
        "Bins", ph.Raw(ph.table(headers, rows, num={0, 2, 4, 5, 6, 7, 8, 9, 10}) + more),
        "In the order the curve adds them. Graph held is the bin's own share of the graph; new to the curve is what it adds "
        "beyond the bins above it, so a gap between the two means it overlaps them"
        + (". Coherence and closure are PAM's per-bin scores, 0 to 1; a flag marks a bin below PAM's threshold" if has_pam else ""))

    # Similarity between sketches
    order = [primary_key, "assembly"] + sorted(bins, key=lambda b: -held[b])
    J = {(a, b): jaccard(sets[a], sets[b]) for i, a in enumerate(order) for b in order[i + 1:]}

    def sim(a, b):
        return 1.0 if a == b else J.get((a, b), J.get((b, a), 0.0))
    shown = order[:2 + top_bins]
    heat_card = ph.card(
        "Shared sequence between sketches",
        ph.heatmap([label[n] for n in shown], [[sim(a, b) for b in shown] for a in shown]),
        "Darker means more shared sequence. The unitigs and the contigs should match almost fully, and each bin shares only "
        "its own slice with them. Two bins should share nothing, so any tint between two bins marks sequence placed twice"
        + (f". Shows the {top_bins} bins that hold the most graph" if len(bins) > top_bins else ""))

    coords = classical_mds(np.array([[1.0 - sim(a, b) for b in order] for a in order]))
    pairs = sorted(((v, a, b) for (a, b), v in J.items() if a in held and b in held and v >= 0.001), reverse=True)[:5]
    pairs_html = (ph.table(["Closest bin pairs", "", "Jaccard"], [[label[a], label[b], ph.score(v)] for v, a, b in pairs], num={2})
                  if pairs else '<p class="sub">No two bins share sequence at this sketch resolution</p>')
    map_card = ph.card(
        "Sketch map",
        ph.Raw(ph.scatter([(float(x), float(y), label[n], n in (primary_key, "assembly")) for n, (x, y) in zip(order, coords)],
                          label_all=len(bins) <= 24) + '<div style="height:16px"></div>' + pairs_html),
        "The same similarities flattened to two dimensions, so distance is approximate. Bins that sit together share sequence")

    # Run details and definitions
    ledger = detail.get("ledger", [])
    ledger_card = ph.card(
        "Recovery by contig length",
        ph.table(["Contig length", "Contigs", "Assembled", "In bins", "", "Share"],
                 [[e["band"], ph.count(e["contigs"]), ph.bp(e["bp"]), ph.bp(e["binned_bp"]),
                   ph.meter(e["binned_bp"] / e["bp"] if e["bp"] else None),
                   ph.pct(e["binned_bp"] / e["bp"]) if e["bp"] else ph.MISSING] for e in ledger], num={1, 2, 3, 5}),
        "Where the unbinned sequence sits. Binners skip short contigs, so low recovery in the short bands is expected; "
        "low recovery among long contigs is worth a look") if ledger else ""
    facts = [("k-mer size", ksize), ("Sketch scaling", f"1 in {ph.count(scaled)} k-mers"), ("Seed", seed),
             ("Bins", ph.count(len(bins))), ("Unitig hashes", ph.count(M[f"|{primary_key}|"])),
             ("Contig hashes", ph.count(M["|A|"])), ("Bin hashes, union", ph.count(M["|B|"])),
             ("Graph in the contigs", ph.pct(in_contigs)), ("Area under the recovery curve", ph.score(M.get("auc_norm"))),
             ("Loss score, 1 − loss", ph.score(M.get("pigeon_loss_score"))), ("Hash database", "RocksDB" if HAVE_ROCKS else "not built")]
    run_card = ph.card("Run details", ph.Raw("<dl>" + "".join(f"<dt>{ph.esc(k)}</dt><dd>{ph.esc(v)}</dd>" for k, v in facts) + "</dl>"),
                       "Shares in this report are counted on sourmash sketch hashes, a fixed sample of every sequence's k-mers")
    about_card = ph.card("How the scores are built", ph.Raw(
        '<div class="prose wide">'
        "<p><b>PAM, the Pigeon appraisal metric.</b> Recovery is the share of assembled bases placed in a bin. Coherence is a purity "
        "proxy: for each bin, the weaker of depth coherence (the share of its bases whose depth fits one genome, allowing an 18% "
        "within-genome spread plus sampling noise) and composition coherence (how much tighter its tetranucleotide profile is than "
        "the whole assembly's). Closure is the share of each binned contig's graph links that stay inside its bin. One bin holding "
        "everything scores near zero on coherence, and one contig per bin scores zero on closure wherever the graph has links. "
        "PAM uses no marker genes or references, so read it next to CheckM2.</p>"
        "<p><b>Pigeon loss.</b> A bounded 0 to 1 loss over graph-recovery shortfalls, used to steer iterative binning. Lower is better. "
        "It measures recovery only, so a single bin holding the whole assembly would score well; PAM is the check on that.</p>"
        "<p><b>A good result.</b> Most of the graph in bins, little in neither, a curve that climbs fast, a high PAM with no axis "
        "lagging, and a low loss.</p>"
        "<p>Full figures are in <code>novel_metrics.json</code> and <code>loss_profile.tsv</code>.</p></div>"))

    body = "".join([
        tiles,
        ph.row("2fr 1fr", curve_card, split_card),
        ph.row("5fr 7fr", pam_card(detail), loss_card(M)),
        ph.row("1fr", bins_card),
        ph.row("7fr 5fr", heat_card, map_card),
        ph.row("7fr 5fr", ledger_card, run_card) if ledger else "",
        ph.row("5fr 7fr", run_card, about_card) if not ledger else ph.row("1fr", about_card),
    ])
    (outdir / "report.html").write_text(ph.page(
        sample_id or "Bin appraisal", "bin appraisal",
        [f"k {ksize}", f"scaled {scaled}", f"seed {seed}", ph.plural(len(bins), "bin")], ph.Raw(lede), body))


def write_loss_profile(outdir: Path, metrics: Dict):
    rows = loss_profile_rows(metrics)
    with open(outdir / "loss_profile.tsv", "w") as handle:
        handle.write("component\tdefect\tfocus\tcontribution\n")
        for row in rows:
            handle.write(
                f"{row['component']}\t{row['defect']:.8f}\t{row['focus']:.8f}\t{row['contribution']:.8f}\n"
            )
    with open(outdir / "loss_profile.json", "w") as handle:
        json.dump({
            "schema_version": "pigeon.loss_profile.v1",
            "model": metrics.get("pigeon_loss_model", PIGEON_LOSS_MODEL),
            "loss": metrics.get("pigeon_loss"),
            "loss_score": metrics.get("pigeon_loss_score"),
            "dominant_component": metrics.get("pigeon_loss_dominant_component"),
            "temperature": metrics.get("pigeon_loss_temperature"),
            "components": rows,
        }, handle, indent=2)


# ---------------- Main ----------------
def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    # Primary source is now unitigs extracted from a GFA (or provided directly)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--gfa", help="assembly .gfa to extract unitigs via 'gfatools asm -u'")
    src.add_argument("--unitigs-fa", help="unitigs FASTA(.gz) if already extracted")
    src.add_argument("--unitigs-sig", help="prebuilt sourmash .sig.zip of unitigs")

    ap.add_argument("--assembly", required=True,
                    help="assembly contigs FASTA(.gz) or sourmash .sig.zip")
    ap.add_argument("--bins_dir", required=True,
                    help="directory of bin FASTAs(.gz) or a signature zip of bins")
    ap.add_argument("--outdir", required=True)

    ap.add_argument("--ksize", type=int, default=17)
    ap.add_argument("--scaled", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--cores", type=int, default=max(1, (os.cpu_count() or 2)//2))
    ap.add_argument("--skip-db", action="store_true",
                    help="don’t build RocksDB even if available")
    ap.add_argument("--top-bins", type=int, default=20,
                    help="number of bins to show in the report's table and heatmap")
    ap.add_argument("--sample-id", default="",
                    help="sample name shown as the report title")
    ap.add_argument("--depth",
                    help="per-contig depth for PAM: jgi depths, samtools coverage, or contig<TAB>depth")
    ap.add_argument("--contig-paths",
                    help="Flye assembly_info.txt for PAM: contig graph paths, and depth if --depth is absent")
    ap.add_argument("--read-length", type=float, default=1000.0,
                    help="typical read length, sets the sampling part of the PAM depth band")

    args = ap.parse_args()
    if args.ksize <= 0:
        raise SystemExit("--ksize must be a positive integer")
    if args.scaled <= 0:
        raise SystemExit("--scaled must be a positive integer")
    if args.top_bins <= 0:
        raise SystemExit("--top-bins must be a positive integer")
    if args.read_length <= 0:
        raise SystemExit("--read-length must be positive")
    for label, value in (("--depth", args.depth), ("--contig-paths", args.contig_paths)):
        if value:
            require_path(value, label)
    require_path(args.assembly, "--assembly")
    if args.gfa:
        require_path(args.gfa, "--gfa")
    if args.unitigs_fa:
        require_path(args.unitigs_fa, "--unitigs-fa")
    if args.unitigs_sig:
        require_path(args.unitigs_sig, "--unitigs-sig")
    require_path(args.bins_dir, "--bins_dir")

    outdir = Path(args.outdir); ensure_dir(outdir)
    sigdir = outdir / "sigs"; ensure_dir(sigdir)
    tmpdir = outdir / "tmp"; ensure_dir(tmpdir)
    dbdir  = outdir / "hashdb"

    def is_sig(p: str) -> bool:
        return str(p).endswith(('.sig', 'sig.zip', '.zip'))

    # Build / gather signatures
    asm_sig    = sigdir / "assembly.sig.zip"
    unitig_sig = sigdir / "unitigs.sig.zip"
    bins_sig   = sigdir / "bins.sig.zip"

    # 1) Assembly (contigs)
    if is_sig(args.assembly):
        asm_sig = Path(args.assembly)
    else:
        print("[sketch] assembly (contigs)")
        singlesketch(args.assembly, "assembly", [args.ksize], args.scaled, args.seed, asm_sig)

    # 2) Unitigs
    if args.unitigs_sig:
        unitig_sig = Path(args.unitigs_sig)
    else:
        unitigs_fa: Optional[Path] = None
        if args.unitigs_fa:
            unitigs_fa = Path(args.unitigs_fa)
        elif args.gfa:
            unitigs_fa = tmpdir / "unitigs.from_gfa.fasta"
            print(f"[gfatools] extracting unitigs from GFA -> {unitigs_fa}")
            extract_unitigs_from_gfa(args.gfa, unitigs_fa)
        else:
            print("One of --gfa, --unitigs-fa, or --unitigs-sig is required."); sys.exit(1)

        print("[sketch] unitigs")
        singlesketch(str(unitigs_fa), "unitigs", [args.ksize], args.scaled, args.seed, unitig_sig)

    # 3) Bins
    if is_sig(args.bins_dir):
        bins_sig = Path(args.bins_dir)
    else:
        print("[sketch] bins")
        bin_files = fasta_inputs(Path(args.bins_dir))
        if not bin_files:
            raise SystemExit(f"No bin FASTAs found in --bins_dir: {args.bins_dir}")
        sketch_many(bin_files, [args.ksize], args.scaled, args.seed, bins_sig)

    # Load signatures -> sets
    primary_key = "unitigs"
    names = [primary_key, "assembly"]
    sets: Dict[str, Set[int]] = {}
    sizes: Dict[str, int] = {}

    unitig_sigs = load_sig_zip(str(unitig_sig), ksize=args.ksize)
    if not unitig_sigs:
        raise SystemExit(f"No unitig signatures found for k={args.ksize}: {unitig_sig}")
    sig_unitigs = unitig_sigs[0]
    sets[primary_key] = get_hash_set(sig_unitigs); sizes[primary_key] = len(sets[primary_key])

    asm_sigs = load_sig_zip(str(asm_sig), ksize=args.ksize)
    if not asm_sigs:
        raise SystemExit(f"No assembly signatures found for k={args.ksize}: {asm_sig}")
    sig_asm = asm_sigs[0]
    sets["assembly"] = get_hash_set(sig_asm); sizes["assembly"] = len(sets["assembly"])

    # Load signatures for bins
    bin_sigs = load_sig_zip(str(bins_sig), ksize=args.ksize)
    if not bin_sigs:
        raise SystemExit(f"No bin signatures found for k={args.ksize}: {bins_sig}")
    bin_names: List[str] = []
    for sig in bin_sigs:
        nm = sig.name or sig.filename or "bin"
        nm = format_name(nm)
        base = nm; i = 1
        while nm in sets:
            nm = f"{base}_{i}"; i += 1
        S = get_hash_set(sig)
        sets[nm] = S; sizes[nm] = len(S); bin_names.append(nm)
    names += bin_names

    # Build RocksDB unions (optional)
    if HAVE_ROCKS and not args.skip_db:
        print("[DB] building RocksDB unions")
        db = HashDB(dbdir)
        db.put_set(b'U', sets[primary_key])
        db.put_set(b'A', sets["assembly"])
        Bunion = set().union(*(sets[n] for n in bin_names)) if bin_names else set()
        db.put_set(b'B', Bunion)
        meta = {
            "ksize": args.ksize, "scaled": args.scaled, "seed": args.seed,
            "n_bins": len(bin_names), "counts": {k: sizes[k] for k in [primary_key,"assembly"]},
            "primary": primary_key,
        }
        with open(dbdir / "meta.json", "w") as w:
            json.dump(meta, w, indent=2)
    else:
        if not HAVE_ROCKS:
            print("[DB] WARNING: python-rocksdb not installed; skipping DB creation.")

    # Compute metrics & report
    M = compute_novel_metrics(sets, bin_names, primary_key=primary_key)
    detail = pam_metrics(args, is_sig(args.assembly) or is_sig(args.bins_dir))
    M.update(pam=detail.get("pam"), pam_detail=detail,
             **{f"pam_{axis}": detail.get(axis) for axis in ("recovery", "coherence", "closure")})
    with open(outdir / "novel_metrics.json", "w") as w:
        json.dump(M, w, indent=2)
    write_loss_profile(outdir, M)

    print("[report] building report.html")
    make_report(outdir, [primary_key,"assembly"] + bin_names, sets,
                args.ksize, args.scaled, args.seed, M, primary_key=primary_key, top_bins=args.top_bins,
                sample_id=args.sample_id)

    print("\nDone.")
    print(f" - {outdir/'report.html'}")
    print(f" - {outdir/'novel_metrics.json'}")
    print(f" - {outdir/'loss_profile.tsv'}")
    if HAVE_ROCKS and not args.skip_db:
        print(f" - {outdir} / hashdb (RocksDB with unions: {primary_key}, assembly, bins_union)")

if __name__ == "__main__":
    main()

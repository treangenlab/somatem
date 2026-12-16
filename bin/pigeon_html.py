#!/usr/bin/env python3
"""
Shared HTML for the Pigeon reports: one stylesheet, a page shell and small
inline-SVG charts. Standard library only and no network requests, so a report
opens offline and prints.

Helpers return Raw markup. Every other value is escaped on the way in, so bin
and sample names from file names are safe to pass straight through.

Design direction follows the unslop skill by Damir Sokolovsky (@heydamir),
CC BY 4.0, https://github.com/heydamir/unslop
"""

import html
import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


class Raw(str):
    """Markup that is already safe to embed."""


def esc(value) -> str:
    return value if isinstance(value, Raw) else html.escape(str(value))


# ---------------- number formats: one per kind across both reports ----------------
MISSING = "—"


def pct(value, digits: int = 1) -> str:
    return MISSING if value is None else f"{100.0 * float(value):.{digits}f}%"


def score(value) -> str:
    return MISSING if value is None or value == "" else f"{float(value):.3f}"


def count(value) -> str:
    return MISSING if value is None else f"{int(value):,}"


def bp(value) -> str:
    if value is None:
        return MISSING
    n = float(value)
    for unit, size in (("Gb", 1e9), ("Mb", 1e6), ("kb", 1e3)):
        if n >= size:
            return f"{n / size:.3g} {unit}"
    return f"{int(n)} bp"


def plural(n, noun: str) -> str:
    return f"{count(n)} {noun}{'' if int(n) == 1 else 's'}"


def words(value) -> str:
    """score_plateau -> score plateau"""
    return str(value or "").replace("_", " ")


# ---------------- vocabulary shared by both reports ----------------
# How the assembly graph's unitig hashes split between contigs and bins.
PARTS = [
    ("both", "In bins", "Graph sequence that reached a bin"),
    ("asm", "Assembled, not binned", "In the contigs, but no bin took it"),
    ("bins", "In bins only", "In a bin but not in the contigs; expect none"),
    ("none", "In neither", "In the graph only, lost before the contigs"),
]

LOSS_LABELS = {
    "missing_bin_recovery": ("Graph missing from bins", "Share of the graph that no bin holds"),
    "unexplained_unitigs": ("Graph in neither", "Share of the graph absent from contigs and bins"),
    "assembly_bin_discordance": ("Contigs and bins disagree", "Share held by only one of the two"),
    "fragmented_recovery": ("Recovery spread thin", "Recovery arrives slowly, over many bins"),
    "support_imbalance": ("One-sided support", "Gap between the contig-only and bin-only shares"),
    "novelty_partition_distance": ("Distance from full agreement", "How far the split is from all graph in bins"),
}


def loss_label(key: str) -> str:
    return LOSS_LABELS.get(key, (words(key), ""))[0]


# Chart colours were checked with the dataviz palette validator in both modes. The partition's grey
# parts differ from the accent by lightness, because teal and a same-lightness grey merge under deuteranopia.
CSS = """
:root{color-scheme:light;
--page:#fafafa;--card:#fff;--raised:#f4f4f5;--text:#171717;--text-2:#525252;--text-3:#737373;
--line:rgba(23,23,23,.08);--grid:#e7e7e7;--axis:#c2c2c2;
--accent:#008069;--on-accent:#fff;--wash:rgba(0,128,105,.10);
--n-strong:#71717a;--n-mid:#a1a1aa;--on-n-mid:#0b0b0b;--n-soft:#dcdce0;--warn:#f47230;--on-warn:#0b0b0b;
--sans:ui-sans-serif,system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;
--mono:ui-monospace,"SF Mono",SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace;
--ease:cubic-bezier(.22,1,.36,1)}
@media (prefers-color-scheme:dark){:root{color-scheme:dark;
--page:#141415;--card:#19191b;--raised:#232325;--text:#ededed;--text-2:#a1a1a6;--text-3:#85858b;
--line:rgba(237,237,237,.08);--grid:#303030;--axis:#474747;
--accent:#2bb5a4;--on-accent:#0b0b0b;--wash:rgba(43,181,164,.14);
--n-strong:#8b8b93;--n-mid:#6b6b74;--on-n-mid:#fff;--n-soft:#3f3f46;--warn:#e76624}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--text);font:400 14px/20px var(--sans);-webkit-font-smoothing:antialiased}
.page{max-width:1280px;margin:0 auto;padding:32px 32px 64px}
.top{display:flex;justify-content:space-between;align-items:baseline;gap:16px;flex-wrap:wrap;
padding-bottom:16px;border-bottom:1px solid var(--line)}
.brand{font-size:16px;font-weight:600}
.brand span{font-weight:400;color:var(--text-3);margin-left:8px}
.meta{font:400 12px/16px var(--mono);color:var(--text-3)}
h1{font-size:32px;line-height:36px;font-weight:500;margin:32px 0 12px;overflow-wrap:anywhere}
.lede{font-size:16px;line-height:24px;color:var(--text-2);max-width:72ch;margin:0 0 32px}
.lede b{font-weight:500;color:var(--text)}
h2{font-size:16px;line-height:24px;font-weight:500;margin:0}
.note{font-size:13px;color:var(--text-2);margin:4px 0 16px;max-width:76ch}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:16px;margin-bottom:16px}
.tile,.card{background:var(--card);border:1px solid var(--line);border-radius:12px}
.tile{padding:16px 20px}
.tile-label{font-size:13px;color:var(--text-2)}
.tile-value{font-size:32px;line-height:40px;font-weight:500;margin-top:4px}
.tile-note{font-size:12px;line-height:16px;color:var(--text-3);margin-top:4px}
.card{padding:24px;min-width:0}
.row{display:grid;gap:16px;margin-bottom:16px;align-items:start}
.row>.card{height:100%}
@media (max-width:1080px){.row{grid-template-columns:1fr!important}}
@media (max-width:720px){.page{padding:24px 16px 48px}}
svg{display:block;width:100%;height:auto;overflow:visible}
svg text{font:400 12px var(--mono);fill:var(--text-3)}
svg .title{font-family:var(--sans);fill:var(--text-2)}
svg .label{font:500 12px var(--sans);fill:var(--text)}
svg .name{font-family:var(--sans)}
.grid{stroke:var(--grid)}.axis{stroke:var(--axis)}
.ref{stroke:var(--text-2);stroke-width:1.5;stroke-dasharray:6 4}
.ln{fill:none;stroke:var(--accent);stroke-width:2;stroke-linejoin:round;stroke-linecap:round}
.ln.quiet{stroke:var(--n-strong)}
.area{fill:var(--wash)}
.dot{fill:var(--accent);stroke:var(--card);stroke-width:2}
.dot.quiet{fill:var(--n-strong)}
.hit rect,.hit .pad{fill:transparent}
.hit .guide{stroke:var(--axis);opacity:0;transition:opacity 140ms var(--ease)}
.hit:hover .guide,.hit:focus .guide{opacity:1}
.cell{fill:var(--raised)}.cell.self{fill:var(--n-soft)}.cell.on{fill:var(--accent)}
[data-tip]:hover>.cell,[data-tip]:focus>.cell{stroke:var(--text);stroke-width:1.5}
svg [data-tip]:focus{outline:none}svg g:focus>.dot{stroke:var(--text)}
.split [data-tip]:focus-visible,.split[data-tip]:focus-visible{outline:2px solid var(--text);outline-offset:2px}
.split{display:flex;gap:2px;width:100%}
.split.thin{height:8px;min-width:96px}.split.thin .seg{border-radius:4px}
.split.tall{height:28px}
.seg{flex:1 1 0;min-width:2px;border-radius:4px;font:500 12px/28px var(--sans);padding-left:8px;white-space:nowrap}
.seg-both,.sw-both{background:var(--accent);color:var(--on-accent)}
.seg-asm,.sw-asm{background:var(--n-mid);color:var(--on-n-mid)}
.seg-bins,.sw-bins{background:var(--warn);color:var(--on-warn)}
.seg-none,.sw-none{background:var(--n-soft);color:var(--text)}
.sw{display:inline-block;width:10px;height:10px;border-radius:3px;margin-right:8px}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:12px;color:var(--text-2);margin-top:12px}
.meter{display:block;height:8px;border-radius:4px;background:var(--raised);overflow:hidden;min-width:64px}
.meter i{display:block;height:100%;border-radius:4px;background:var(--n-strong)}
.meter i.lead{background:var(--accent)}
table{border-collapse:collapse;width:100%;font-size:13px}
.scroll{overflow-x:auto;margin:0 -12px}
th{font-weight:400;font-size:12px;color:var(--text-3);text-align:left;padding:8px 12px;
border-bottom:1px solid var(--line);white-space:nowrap;vertical-align:bottom}
td{padding:8px 12px;border-bottom:1px solid var(--line);vertical-align:middle;white-space:nowrap}
tr:last-child td{border-bottom:0}
tbody tr{transition:background-color 140ms var(--ease)}
tbody tr:hover{background:var(--raised)}
.num{text-align:right;font-family:var(--mono);font-variant-numeric:tabular-nums;white-space:nowrap}
th.num{font-family:var(--sans)}
td small,.sub{display:block;font-size:12px;line-height:16px;color:var(--text-3);white-space:normal}
tbody tr.lead{background:var(--wash)}tr.lead td:first-child{box-shadow:inset 2px 0 0 var(--accent)}
.tag{font-size:12px;color:var(--text-2);background:var(--raised);border-radius:4px;padding:2px 6px;white-space:nowrap}
.tag.lead{color:var(--accent)}
code{font:400 12px var(--mono);background:var(--raised);border-radius:4px;padding:2px 4px}
.panels{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:24px}.panel{max-width:420px}
.panel h3{font-size:14px;line-height:20px;font-weight:500;margin:0}
.panel p{font-size:12px;line-height:16px;color:var(--text-3);margin:0 0 8px}
dl{display:grid;grid-template-columns:auto 1fr;gap:8px 24px;margin:0;font-size:13px}
dt{color:var(--text-2)}dd{margin:0;font-family:var(--mono);font-variant-numeric:tabular-nums}
.prose{max-width:76ch;color:var(--text-2);font-size:13px}
.prose.wide{max-width:none;columns:2 360px;column-gap:48px}.prose p{margin:0 0 12px;break-inside:avoid}.prose b{font-weight:500;color:var(--text)}
ul.files{margin:0;padding-left:16px;font-size:13px;color:var(--text-2)}ul.files li{margin-bottom:4px}
footer{margin-top:32px;font-size:12px;color:var(--text-3)}
#tip{position:fixed;z-index:9;pointer-events:none;background:var(--text);color:var(--card);
font:400 12px/16px var(--sans);padding:8px 12px;border-radius:8px;white-space:pre-line;max-width:320px}
@media print{#tip{display:none}.card,.tile{break-inside:avoid}body{background:#fff}}
"""

# One tooltip for every mark carrying data-tip; text only, never markup.
JS = """
(()=>{const t=document.getElementById('tip');
const show=(el,x,y)=>{t.textContent=el.dataset.tip;t.hidden=false;const r=t.getBoundingClientRect();
t.style.left=Math.max(8,Math.min(x+12,innerWidth-r.width-8))+'px';
t.style.top=(y+16+r.height>innerHeight?y-r.height-12:y+16)+'px'};
addEventListener('pointermove',e=>{const el=e.target.closest&&e.target.closest('[data-tip]');
el?show(el,e.clientX,e.clientY):t.hidden=true});
addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');
if(el){const r=el.getBoundingClientRect();show(el,r.left+r.width/2,r.bottom-8)}});
addEventListener('focusout',()=>{t.hidden=true})})();
"""


# ---------------- page and blocks ----------------
def page(title: str, kind: str, meta: Sequence[str], lede: str, body: str) -> str:
    """A complete document. `lede` is Raw markup or plain text."""
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)} · Pigeon {esc(kind)}</title>
<style>{CSS}</style>
</head>
<body>
<div class="page">
<header class="top"><div class="brand">Pigeon<span>{esc(kind)}</span></div>
<div class="meta">{esc(" · ".join(str(m) for m in meta))}</div></header>
<h1>{esc(title)}</h1>
<p class="lede">{esc(lede)}</p>
{body}
<footer>Generated by Pigeon, part of Somatem</footer>
</div>
<div id="tip" hidden></div>
<script>{JS}</script>
</body>
</html>
"""


def tiles(items: Iterable[Tuple[str, str, str]]) -> Raw:
    return Raw('<div class="tiles">' + "".join(
        f'<div class="tile"><div class="tile-label">{esc(label)}</div>'
        f'<div class="tile-value">{esc(value)}</div><div class="tile-note">{esc(note)}</div></div>'
        for label, value, note in items) + "</div>")


def card(title: str, body: str, note: str = "") -> Raw:
    return Raw(f'<section class="card"><h2>{esc(title)}</h2><p class="note">{esc(note)}</p>{body}</section>')


def row(cols: str, *cards: str) -> Raw:
    return Raw(f'<div class="row" style="grid-template-columns:{cols}">{"".join(cards)}</div>')


def meter(value, lead: bool = False) -> Raw:
    if value is None:
        return Raw("")
    width = max(0.0, min(1.0, float(value))) * 100
    return Raw(f'<span class="meter"><i{" class=lead" if lead else ""} style="width:{width:.1f}%"></i></span>')


def tag(text: str, lead: bool = False) -> Raw:
    return Raw(f'<span class="tag{" lead" if lead else ""}">{esc(text)}</span>') if text else Raw("")


def named(name: str, detail: str = "", swatch: str = "") -> Raw:
    """A name over a line of detail, optionally keyed with a partition swatch."""
    key = f'<i class="sw sw-{swatch}"></i>' if swatch else ""
    return Raw(key + esc(name) + (f"<small>{esc(detail)}</small>" if detail else ""))


def table(headers: Sequence[str], rows: Sequence[Sequence], num: Iterable[int] = (),
          lead: Iterable[int] = ()) -> Raw:
    """`num` holds the right-aligned figure columns, `lead` the row indexes to mark."""
    num, lead = set(num), set(lead)

    def cls(i):
        return ' class="num"' if i in num else ""
    head = "".join(f"<th{cls(i)}>{esc(h)}</th>" for i, h in enumerate(headers))
    body = "".join(
        f'<tr{" class=lead" if r in lead else ""}>'
        + "".join(f"<td{cls(i)}>{esc(v)}</td>" for i, v in enumerate(cells)) + "</tr>"
        for r, cells in enumerate(rows))
    return Raw(f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>')


def partition(fractions: Dict[str, float], tall: bool = False) -> Raw:
    """The graph split as one segmented bar. Thin beside figures, tall with its shares printed."""
    summary = "\n".join(f"{label}: {pct(fractions.get(key, 0.0))}" for key, label, _ in PARTS)
    segments = []
    for key, label, _ in PARTS:
        value = float(fractions.get(key) or 0.0)
        if value <= 0:
            continue
        text = pct(value) if tall and value >= 0.15 else ""
        tip = f' data-tip="{esc(label)}: {pct(value)}" tabindex="0"' if tall else ""
        segments.append(f'<span class="seg seg-{key}" style="flex-grow:{value:.5f}"{tip}>{text}</span>')
    whole = "" if tall else f' data-tip="{esc(summary)}" tabindex="0"'
    return Raw(f'<div class="split {"tall" if tall else "thin"}" role="img" '
               f'aria-label="{esc(summary)}"{whole}>{"".join(segments)}</div>')


def partition_legend() -> Raw:
    return Raw('<div class="legend">' + "".join(
        f'<span><i class="sw sw-{key}"></i>{esc(label)}</span>' for key, label, _ in PARTS) + "</div>")


# ---------------- charts ----------------
def ticks(lo: float, hi: float) -> List[float]:
    """Round axis ticks spanning lo..hi for 0-1 scores, at most five of them."""
    span = max(hi - lo, 0.02)
    step = next(s for s in (0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1.0) if span / s <= 4)
    first, last = math.floor(lo / step + 1e-9), math.ceil(hi / step - 1e-9)
    if last == first:
        last += 1
    return [round(k * step, 4) for k in range(first, last + 1)]


def line_chart(xs: Sequence[float], ys: Sequence[float], *, y_ticks: Sequence[float], y_fmt,
               x_ticks: Sequence[float], x_title: str = "", tips: Optional[Sequence[str]] = None,
               width: int = 720, height: int = 320, area: bool = False, quiet: bool = False,
               lead: Optional[int] = None, lead_label: str = "", end_label: str = "",
               x_range: Optional[Tuple[float, float]] = None,
               ref: Optional[Tuple[float, str]] = None, label: str = "") -> Raw:
    """One series on one axis. `lead` marks a point in the accent; `ref` is a dashed reference line."""
    top, right, bottom, left = 24, 56 if end_label else 16, 44 if x_title else 28, 48
    pw, ph = width - left - right, height - top - bottom
    y_lo, y_hi = y_ticks[0], y_ticks[-1]
    x_lo, x_hi = x_range or (min(xs), max(xs))

    def sx(x):
        return left + (pw * (x - x_lo) / (x_hi - x_lo) if x_hi > x_lo else pw / 2)

    def sy(y):
        return top + ph * (1 - (y - y_lo) / (y_hi - y_lo))

    out = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{esc(label)}">']
    for t in y_ticks:
        y = sy(t)
        out.append(f'<line class="{"axis" if t == y_lo else "grid"}" x1="{left}" x2="{left + pw}" y1="{y:.1f}" y2="{y:.1f}"/>'
                   f'<text x="{left - 8}" y="{y + 4:.1f}" text-anchor="end">{esc(y_fmt(t))}</text>')
    for t in x_ticks:
        out.append(f'<text x="{sx(t):.1f}" y="{top + ph + 20}" text-anchor="middle">{esc(f"{t:g}")}</text>')
    if x_title:
        out.append(f'<text class="title" x="{left + pw / 2:.1f}" y="{height - 4}" text-anchor="middle">{esc(x_title)}</text>')
    if ref:
        y = sy(ref[0])
        out.append(f'<line class="ref" x1="{left}" x2="{left + pw}" y1="{y:.1f}" y2="{y:.1f}"/>'
                   f'<text class="title" x="{left + pw}" y="{y - 8:.1f}" text-anchor="end">{esc(ref[1])}</text>')
    pts = [(sx(x), sy(y)) for x, y in zip(xs, ys)]
    path = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    if area and len(pts) > 1:
        out.append(f'<polygon class="area" points="{pts[0][0]:.1f},{sy(y_lo):.1f} {path} {pts[-1][0]:.1f},{sy(y_lo):.1f}"/>')
    kind = " quiet" if quiet else ""
    if len(pts) > 1:
        out.append(f'<polyline class="ln{kind}" points="{path}"/>')
    if len(pts) <= 30:
        out.extend(f'<circle class="dot{kind}" cx="{x:.1f}" cy="{y:.1f}" r="4"/>'
                   for i, (x, y) in enumerate(pts) if i != lead)
    if lead is not None:
        x, y = pts[lead]
        anchor = "end" if x > left + pw - 40 else "start" if x < left + 40 else "middle"
        out.append(f'<circle class="dot" cx="{x:.1f}" cy="{y:.1f}" r="5"/>'
                   f'<text class="label" x="{x:.1f}" y="{y - 12:.1f}" text-anchor="{anchor}">{esc(lead_label)}</text>')
    if end_label:
        x, y = pts[-1]
        out.append(f'<text class="label" x="{x + 10:.1f}" y="{y + 4:.1f}">{esc(end_label)}</text>')
    if tips:
        # Each point owns the column of space around it, so the pointer only has to be nearest.
        mids = [(a[0] + b[0]) / 2 for a, b in zip(pts, pts[1:])]
        edges = [left] + mids + [left + pw]
        for i, (x, y) in enumerate(pts):
            out.append(f'<g class="hit" tabindex="0" data-tip="{esc(tips[i])}">'
                       f'<rect x="{edges[i]:.1f}" y="{top}" width="{max(edges[i + 1] - edges[i], 24):.1f}" height="{ph}"/>'
                       f'<line class="guide" x1="{x:.1f}" x2="{x:.1f}" y1="{top}" y2="{top + ph}"/></g>')
    out.append("</svg>")
    return Raw("".join(out))


def clip(text: str, limit: int = 18) -> str:
    return text if len(text) <= limit else text[:limit - 1] + "…"


def heatmap(labels: Sequence[str], matrix: Sequence[Sequence[float]]) -> Raw:
    """Jaccard similarity, one hue. Opacity follows the square root so small overlaps stay visible."""
    n = len(labels)
    cell = max(12, min(32, 448 // max(n, 1)))
    gutter = 16 + int(7.3 * max(len(clip(l)) for l in labels))
    width, height = gutter + n * cell + 8, n * cell + int(gutter * 0.72) + 16
    out = [f'<svg viewBox="0 0 {width} {height}" style="max-width:{width}px" role="img" '
           f'aria-label="Jaccard similarity between sketches">']
    for i, name in enumerate(labels):
        mid = i * cell + cell / 2
        out.append(f'<text class="name" x="{gutter - 8}" y="{mid + 4:.1f}" text-anchor="end">{esc(clip(name))}</text>'
                   f'<text class="name" x="{gutter + mid:.1f}" y="{n * cell + 14}" text-anchor="end" '
                   f'transform="rotate(-45 {gutter + mid:.1f} {n * cell + 14})">{esc(clip(name))}</text>')
        for j, other in enumerate(labels):
            value = float(matrix[i][j])
            box = f'x="{gutter + j * cell + 1}" y="{i * cell + 1}" width="{cell - 2}" height="{cell - 2}" rx="2"'
            if i == j:
                out.append(f'<rect class="cell self" {box}/>')
                continue
            fill = f'<rect class="cell on" {box} fill-opacity="{math.sqrt(value):.3f}"/>' if value > 0 else ""
            out.append(f'<g tabindex="0" data-tip="{esc(name)} and {esc(other)}\nJaccard {value:.3f}">'
                       f'<rect class="cell" {box}/>{fill}</g>')
    out.append("</svg>")
    steps = "".join(f'<span><i class="sw sw-both" style="opacity:{math.sqrt(v):.2f}"></i>{v:g}</span>'
                    for v in (0.01, 0.05, 0.25, 0.5, 1))
    return Raw("".join(out) + f'<div class="legend"><span>Jaccard similarity</span>{steps}</div>')


def scatter(points: Sequence[Tuple[float, float, str, bool]], label_all: bool = True) -> Raw:
    """Equal-scale map. Each point is (x, y, name, lead); lead points take the accent and always a label."""
    width, height, pad = 440, 340, 36
    xs, ys = [p[0] for p in points], [p[1] for p in points]
    span = max(max(xs) - min(xs), max(ys) - min(ys)) or 1.0
    scale = min(width - 2 * pad, height - 2 * pad) / span
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2

    placed = [(width / 2 + (x - cx) * scale, height / 2 - (y - cy) * scale, name, lead) for x, y, name, lead in points]
    out = [f'<svg viewBox="0 0 {width} {height}" style="max-width:{width}px" role="img" '
           f'aria-label="Map of sketches by Jaccard distance">',
           f'<rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" rx="8" fill="none" class="grid"/>']
    labels: List[List] = []
    for x, y, name, lead in placed:
        out.append(f'<g tabindex="0" data-tip="{esc(name)}"><circle class="pad" cx="{x:.1f}" cy="{y:.1f}" r="12" fill="transparent"/>'
                   f'<circle class="dot{"" if lead else " quiet"}" cx="{x:.1f}" cy="{y:.1f}" r="{5 if lead else 4}"/></g>')
        if not (lead or label_all):
            continue
        near = next((l for l in labels if lead and l[3] and math.hypot(l[0] - x, l[1] - y) < 12), None)
        if near:
            near[2] += f", {name}"   # points that coincide share one label
        else:
            labels.append([x, y, name, lead])
    # ponytail: a label is dropped when it would overlap one already placed (lead points go first);
    # the point still answers on hover. Text width is estimated, not measured.
    boxes: List[Tuple[float, float, float]] = []
    for x, y, name, lead in sorted(labels, key=lambda l: not l[3]):
        text = clip(name, 28)
        anchor, dx = ("end", -9) if x > width - 120 else ("start", 9)
        x0 = x + dx - (7 * len(text) if anchor == "end" else 0)
        if any(abs(y - by) < 14 and x0 < bx + bw and bx < x0 + 7 * len(text) for bx, by, bw in boxes):
            continue
        boxes.append((x0, y, 7 * len(text)))
        out.append(f'<text class="{"label" if lead else "name"}" x="{x + dx:.1f}" y="{y + 4:.1f}" '
                   f'text-anchor="{anchor}">{esc(text)}</text>')
    out.append("</svg>")
    return Raw("".join(out))

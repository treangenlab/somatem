#!/usr/bin/env python3
"""Check the shared Pigeon report markup: escaping, axis ticks and charts on edge-case input. Standard library only."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import pigeon_html as ph  # noqa: E402

EVIL = '<script>alert(1)</script> & "bin"'

# Names from files never reach the page unescaped, in text, attributes or tooltips.
blocks = [
    ph.table(["Bin"], [[EVIL]]), ph.tiles([(EVIL, EVIL, EVIL)]), ph.card(EVIL, "", EVIL), ph.tag(EVIL), ph.named(EVIL, EVIL),
    ph.heatmap([EVIL, "b"], [[1, 0.25], [0.25, 1]]), ph.scatter([(0, 0, EVIL, True), (1, 1, EVIL, False)]),
    ph.line_chart([1, 2], [0.1, 0.2], y_ticks=[0, 1], y_fmt=str, x_ticks=[1, 2], x_title=EVIL, tips=[EVIL, EVIL],
                  lead=0, lead_label=EVIL, end_label=EVIL, ref=(0.5, EVIL), label=EVIL),
    ph.page(EVIL, EVIL, [EVIL], EVIL, ""),
]
for block in blocks:
    assert "<script>alert" not in block and 'alert(1)</script> & "bin"' not in block, block[:200]
assert "<b>kept</b>" in ph.table(["x"], [[ph.Raw("<b>kept</b>")]])          # deliberate markup passes through
assert "&lt;b&gt;" in ph.table(["x"], [["<b>"]])

# Formats: one per kind, with a dash for missing values.
assert (ph.pct(0.7976), ph.score(0.8812), ph.count(34827), ph.bp(2_410_000), ph.bp(880_000), ph.bp(412)) == \
    ("79.8%", "0.881", "34,827", "2.41 Mb", "880 kb", "412 bp")
assert ph.pct(None) == ph.score(None) == ph.score("") == ph.bp(None) == ph.MISSING
assert (ph.plural(1, "bin"), ph.plural(12, "bin")) == ("1 bin", "12 bins")

# Ticks always bracket the data, even when every score is the same.
for lo, hi in [(0.742, 0.742), (0.661, 0.781), (0.0, 1.0), (0.999, 1.0), (0.31, 0.93)]:
    t = ph.ticks(lo, hi)
    assert t[0] <= lo and t[-1] >= hi and 2 <= len(t) <= 6 and t == sorted(set(t)), (lo, hi, t)

# A part with no share draws no segment; the tall bar prints a share only where it fits.
bar = ph.partition({"both": 0.8, "asm": 0.19, "bins": 0.0, "none": 0.01}, tall=True)
assert "seg-bins" not in bar and bar.count('class="seg ') == 3 and ">80.0%<" in bar and ">1.0%<" not in bar

# Charts survive a single point, and a point shared by two lead labels gets one label.
assert "<circle" in ph.line_chart([1], [0.5], y_ticks=[0, 1], y_fmt=str, x_ticks=[1], lead=0, lead_label="0.500")
both = ph.scatter([(0, 0, "unitigs", True), (0, 0, "assembly", True), (1, 1, "bin", False)])
assert "unitigs, assembly" in both

# Nothing is fetched from the network.
assert "http" not in ph.page("sample", "bin appraisal", [], "", "").replace("https://github.com/heydamir/unslop", "")
print("PASS escaping, formats, ticks, partition bar, chart edge cases, offline page")

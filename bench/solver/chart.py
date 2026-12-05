#!/usr/bin/env python3
"""Build docs/assets/solver-benchmark.svg and print the Markdown tables.

usage: chart.py <out dir with gen.txt, bench.txt, check.txt> <svg path>

Called by run.sh (phase chart). The tables are the ones of
docs/solver-benchmark.md. Colors: categorical slots 1-2, light and dark
(prefers-color-scheme), validated for color-vision deficiency.
"""
import math
import re
import statistics
import sys
from collections import defaultdict

out, svg_path = sys.argv[1], sys.argv[2]

# ---------------------------------------------------------------- data
gen = defaultdict(list)
gen_rc = {}
for line in open(f"{out}/gen.txt").read().splitlines()[1:]:
    v, case, mode, _run, sec, rc = line.split()
    gen[(case, mode, v)].append(float(sec))
    gen_rc[(case, mode, v)] = rc
gen_med = {k: statistics.median(s) for k, s in gen.items()}

# (case, mode, v) -> list of dicts, one per parameter set; ns is the median
# over the runs (separate processes), lo/hi its range
runs = defaultdict(dict)
for line in open(f"{out}/bench.txt"):
    m = re.match(r"(\w+) (\w+) (t\d+n?) bench run=\d+ BENCH params=(\S+) E=(\d+) "
                 r"ns=([\d.]+) fallback_per_inv=([\d.]+) rt_fail=(\d+) rt_fallbacks=(\d+)",
                 line)
    if m:
        v, case, mode, params, E, ns, fb, fail, rtfb = m.groups()
        d = runs[(case, mode, v)].setdefault(params, dict(
            params=params, E=int(E), all_ns=[], fb=float(fb), fail=0, rtfb=int(rtfb)))
        d["all_ns"].append(float(ns))
        d["fail"] += int(fail)
bench = {}
for k, by_params in runs.items():
    bench[k] = []
    for d in by_params.values():
        d.update(ns=statistics.median(d["all_ns"]), lo=min(d["all_ns"]), hi=max(d["all_ns"]))
        bench[k].append(d)

checks = {}
for line in open(f"{out}/check.txt"):
    m = re.match(r"(\w+) (\w+) (t\d+n?) (rank|tiled) exit=(\d+) .*?(\d+) failures, (\d+) closed-form", line)
    if m:
        v, case, mode, kind, ex, fail, fb = m.groups()
        checks[(case, mode, kind, v)] = (int(ex), int(fail), int(fb))

CASES = ["tri3", "nmax3", "nm3", "syr2k", "rect2", "tri3m", "line1", "longnames"]
modes_of = defaultdict(list)
for (case, mode, v) in gen_med:
    if v == "old" and mode.endswith("n"):
        modes_of[case].append(mode)
for c in modes_of:
    modes_of[c].sort()

# ---------------------------------------------------------------- svg
W = 920
LABEL_W = 150      # row labels
PLOT_X0 = LABEL_W + 10
PLOT_X1 = W - 70   # room for value labels
BAR_H = 9
PAIR_GAP = 2
ROW_H = 2 * BAR_H + PAIR_GAP + 9
# update the labels when run.sh compares other refs (--old, --new)
SERIES = [("old", "Maxima (14e37ac)"), ("new", "7.0.0 — native solver")]


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def fmt_s(x):
    if x < 1:
        return f"{x * 1000:.0f} ms"
    return f"{x:.1f} s" if x < 10 else f"{x:.0f} s"


def fmt_ns(x):
    return f"{x:.0f} ns" if x < 1000 else f"{x / 1000:.1f} µs"


def fmt_range(d):
    """median, and the range over the runs when it is wider than 10%"""
    if d["hi"] <= 1.1 * d["lo"]:
        return fmt_ns(d["ns"])
    return f"{fmt_ns(d['ns'])} ({fmt_ns(d['lo'])}–{fmt_ns(d['hi'])})"


parts = []


def panel(y0, title, subtitle, rows, lo, hi, ticks, fmt_tick, fmt_val):
    """rows: [(label, {v: value})]; log x scale from lo to hi."""
    def x(val):
        val = max(val, lo)
        return PLOT_X0 + (math.log10(val) - math.log10(lo)) / (
            math.log10(hi) - math.log10(lo)) * (PLOT_X1 - PLOT_X0)

    parts.append(f'<text class="t1" x="0" y="{y0}">{esc(title)}</text>')
    parts.append(f'<text class="t2" x="0" y="{y0 + 18}">{esc(subtitle)}</text>')
    top = y0 + 46
    bottom = top + len(rows) * ROW_H
    # grid + ticks
    for t in ticks:
        tx = x(t)
        parts.append(f'<line class="grid" x1="{tx:.1f}" x2="{tx:.1f}" y1="{top - 4}" y2="{bottom}"/>')
        parts.append(f'<text class="tick" x="{tx:.1f}" y="{top - 10}" text-anchor="middle">{esc(fmt_tick(t))}</text>')
    parts.append(f'<line class="axis" x1="{PLOT_X0}" x2="{PLOT_X0}" y1="{top - 4}" y2="{bottom}"/>')
    for i, (label, vals) in enumerate(rows):
        ry = top + i * ROW_H + 4
        parts.append(f'<text class="row" x="{LABEL_W}" y="{ry + BAR_H + 1}" '
                     f'text-anchor="end" dominant-baseline="middle">{esc(label)}</text>')
        for s, (v, name) in enumerate(SERIES):
            if v not in vals:
                continue
            val = vals[v]
            by = ry + s * (BAR_H + PAIR_GAP)
            bx1 = x(val)
            w = max(bx1 - PLOT_X0, 1.5)
            r = min(4, w / 2, BAR_H / 2)
            # square at the baseline, 4px rounded data end
            d = (f"M{PLOT_X0},{by} h{w - r:.2f} a{r},{r} 0 0 1 {r},{r} "
                 f"v{BAR_H - 2 * r} a{r},{r} 0 0 1 {-r},{r} h{-(w - r):.2f} z")
            parts.append(f'<path class="s{s + 1}" d="{d}"><title>{esc(label)} · {esc(name)}: '
                         f'{esc(fmt_val(val))}</title></path>')
            parts.append(f'<text class="val" x="{bx1 + 5:.1f}" y="{by + BAR_H / 2}" '
                         f'dominant-baseline="middle">{esc(fmt_val(val))}</text>')
    return bottom


# panel A: generation time of every -n mode
rows_a = []
for c in CASES:
    for m in modes_of[c]:
        rows_a.append((f"{c} -{m[:-1]} -n", {v: gen_med[(c, m, v)] for v, _ in SERIES}))
# panel B: run time of one full inversion (t0n), largest parameter set
rows_b = []
for c in CASES:
    vals = {}
    for v, _ in SERIES:
        sets = bench.get((c, "t0n", v))
        if sets:
            vals[v] = max(sets, key=lambda d: d["E"])["ns"]
    rows_b.append((f"{c} -t0 -n", vals))

y = 64
y = panel(y, "Header generation time (-n)",
          "median of 3 runs, log scale — shorter is better",
          rows_a, 0.003, 300, [0.01, 0.1, 1, 10, 100],
          lambda t: fmt_s(t), fmt_s)
y = panel(y + 50, "Generated code: one full inversion trahrhe(pc)",
          "ns per rank, all dimensions, 100k random ranks at the largest test parameters, "
          "median of 5 runs, log scale — shorter is better",
          rows_b, 1, 10000, [1, 10, 100, 1000, 10000],
          lambda t: f"{t:g} ns" if t < 1000 else f"{t / 1000:g} µs", fmt_ns)
H = y + 24

legend = []
lx = 0
for s, (v, name) in enumerate(SERIES):
    legend.append(f'<rect class="s{s + 1}" x="{lx}" y="20" width="12" height="12" rx="3"/>'
                  f'<text class="leg" x="{lx + 18}" y="30">{esc(name)}</text>')
    lx += 30 + 8 * len(name)

style = """
svg { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; }
.bg { fill: #ffffff; }
.t1 { font-size: 16px; font-weight: 600; fill: #191919; }
.t2, .tick, .leg { font-size: 12px; fill: #666666; }
.row { font-size: 12px; fill: #191919; font-variant-numeric: tabular-nums; }
.val { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
.tick { font-variant-numeric: tabular-nums; }
.grid { stroke: #e7e7e7; stroke-width: 1; }
.axis { stroke: #c2c2c2; stroke-width: 1; }
.s1 { fill: #257de0; }
.s2 { fill: #f47230; }
@media (prefers-color-scheme: dark) {
  .bg { fill: #191919; }
  .t1, .row { fill: #efefef; }
  .t2, .tick, .leg, .val { fill: #9c9c9c; }
  .grid { stroke: #303030; }
  .axis { stroke: #474747; }
  .s1 { fill: #338ced; }
  .s2 { fill: #e76624; }
}
"""
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W + 40}" height="{H + 40}" '
       f'viewBox="-20 -20 {W + 40} {H + 40}" role="img" '
       f'aria-label="trahrhe Maxima vs 7.0.0 (native solver): generation time and inversion run time">'
       f'<style>{style}</style><rect class="bg" x="-20" y="-20" width="{W + 40}" height="{H + 40}"/>'
       + "".join(legend) + "".join(parts) + "</svg>\n")
open(svg_path, "w").write(svg)

# ---------------------------------------------------------------- tables


def ratio(a, b):
    return f"{a / b:.0f}×" if a / b >= 10 else f"{a / b:.1f}×"


print("## gen")
print("| Case | Mode | Maxima | 7.0.0 | Speed-up |")
print("|---|---|--:|--:|--:|")
for c in CASES:
    for m in ["t0"] + modes_of[c]:
        o, n = gen_med[(c, m, "old")], gen_med[(c, m, "new")]
        flag = "" if gen_rc[(c, m, "old")] == gen_rc[(c, m, "new")] == "0" else " (error)"
        print(f"| {c} | `-{m[:-1] if m.endswith('n') else m}{' -n' if m.endswith('n') else ''}` | "
              f"{fmt_s(o)} | {fmt_s(n)} | {ratio(o, n)}{flag} |")
tot_o = sum(gen_med[(c, m, 'old')] for c in CASES for m in modes_of[c])
tot_n = sum(gen_med[(c, m, 'new')] for c in CASES for m in modes_of[c])
print(f"TOTAL -n old={tot_o:.1f}s new={tot_n:.2f}s ratio={tot_o / tot_n:.0f}")

print("## bench")
print("| Case | Parameters | Points | Maxima `-n` | 7.0.0 `-n` | 7.0.0 dichotomy | "
      "fallbacks / inversion Maxima → 7.0.0 |")
print("|---|---|--:|--:|--:|--:|--:|")
for c in CASES:
    olds = bench.get((c, "t0n", "old"), [])
    for i, o in enumerate(olds):
        n = bench[(c, "t0n", "new")][i]
        d = bench[(c, "t0", "new")][i]
        print(f"| {c} | {o['params']} | {o['E']:.2e} | {fmt_range(o)} | {fmt_range(n)} | "
              f"{fmt_range(d)} | {o['fb']:.2f} → {n['fb']:.2f} |")
fails = [(k, d) for k, ds in bench.items() for d in ds if d["fail"]]
print("BENCH roundtrip failures:", fails)

print("## checks")
print("| Case | Mode | Maxima fallbacks | 7.0.0 fallbacks |")
print("|---|---|--:|--:|")
for c in CASES:
    for m in modes_of[c]:
        for kind in ("rank", "tiled"):
            if (c, m, kind, "old") in checks:
                o, n = checks[(c, m, kind, "old")], checks[(c, m, kind, "new")]
                print(f"| {c} | {kind} `-{m[:-1]} -n` | {o[2]:,} | {n[2]:,} |")
bad = {k: v for k, v in checks.items() if v[0] != 0 or v[1] != 0}
print("CHECK failures:", bad, "total checks:", len(checks))

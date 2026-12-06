#!/usr/bin/env python3
"""Build the charts of docs/solver-benchmark.md and print its tables.

usage: chart.py <out dir with gen.txt, bench.txt, check.txt> <assets dir>

Called by run.sh (phase chart). Writes <assets dir>/solver-benchmark.svg
(Maxima vs 7.0.0) and <assets dir>/dichotomy-vs-exact.svg (speed-up of -n
over dichotomy, per version), and prints the Markdown tables of the page.
Colors: categorical slots 1-2, light and dark (prefers-color-scheme),
validated for color-vision deficiency; color always means the version.
"""
import math
import re
import statistics
import sys
from collections import defaultdict

out, assets = sys.argv[1], sys.argv[2]

# ---------------------------------------------------------------- data
gen = defaultdict(list)
gen_rc = {}
for line in open(f"{out}/gen.txt").read().splitlines()[1:]:
    v, case, mode, _run, sec, rc = line.split()
    gen[(case, mode, v)].append(float(sec))
    gen_rc[(case, mode, v)] = rc
gen_med = {k: statistics.median(s) for k, s in gen.items()}


def summarize(d):
    """median and range of the runs (separate processes)"""
    d.update(ns=statistics.median(d["all_ns"]), lo=min(d["all_ns"]), hi=max(d["all_ns"]))
    return d


# untiled: (case, mode, v) -> list of dicts, one per parameter set
runs = defaultdict(dict)
# tiled: (case, mode, v) -> {params: {level: dict}}
tiled = defaultdict(dict)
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
        continue
    m = re.match(r"(\w+) (\w+) (t\d+n?) bench run=\d+ BENCHT params=(\S+) level=(\d+) "
                 r"dim=(\w+) calls=(\d+) ns=([\d.]+) fallback_per_call=([\d.]+) "
                 r"checksum=(\w+)", line)
    if m:
        v, case, mode, params, level, dim, calls, ns, fb, ck = m.groups()
        d = tiled[(case, mode, v)].setdefault(params, {}).setdefault(int(level), dict(
            dim=dim, calls=int(calls), all_ns=[], fb=float(fb), checksums=set()))
        d["all_ns"].append(float(ns))
        d["checksums"].add(ck)
bench = {k: [summarize(d) for d in ps.values()] for k, ps in runs.items()}
for ps in tiled.values():
    for levels in ps.values():
        for d in levels.values():
            summarize(d)

checks = {}
for line in open(f"{out}/check.txt"):
    m = re.match(r"(\w+) (\w+) (t\d+n?) (rank|tiled) exit=(\d+) .*?(\d+) failures, "
                 r"(\d+) closed-form", line)
    if m:
        v, case, mode, kind, ex, fail, fb = m.groups()
        checks[(case, mode, kind, v)] = (int(ex), int(fail), int(fb))

CASES = ["tri3", "nmax3", "nm3", "syr2k", "rect2", "tri3m", "line1", "longnames"]
modes_of = defaultdict(list)  # the -n modes of each case
for (case, mode, v) in gen_med:
    if v == "old" and mode.endswith("n"):
        modes_of[case].append(mode)
for c in modes_of:
    modes_of[c].sort()
# update the labels when run.sh compares other refs (--old, --new)
SERIES = [("old", "Maxima (14e37ac)"), ("new", "7.0.0 — native solver")]
VERSIONS = [v for v, _ in SERIES]


def mode_flags(m):
    """t2n -> -t2 -n"""
    return f"-{m[:-1]} -n" if m.endswith("n") else f"-{m}"


def largest_params(case):
    """parameters of the largest set (by number of points) of the case"""
    return max(bench[(case, "t0", "new")], key=lambda d: d["E"])["params"]


# ---------------------------------------------------------------- format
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


def fmt_x(r):
    """speed-up factor"""
    if r >= 10:
        return f"{r:.0f}×"
    return f"{r:.1f}×" if r >= 1 else f"{r:.2f}×"


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# ---------------------------------------------------------------- svg
W = 920
LABEL_W = 150      # row labels
PLOT_X0 = LABEL_W + 10
PLOT_X1 = W - 70   # room for value labels
BAR_H = 9
PAIR_GAP = 2
ROW_H = 2 * BAR_H + PAIR_GAP + 9

STYLE = """
svg { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; }
.bg { fill: #ffffff; }
.t1 { font-size: 16px; font-weight: 600; fill: #191919; }
.t2, .tick, .leg { font-size: 12px; fill: #666666; }
.row { font-size: 12px; fill: #191919; font-variant-numeric: tabular-nums; }
.val { font-size: 11px; fill: #666666; font-variant-numeric: tabular-nums; }
.tick { font-variant-numeric: tabular-nums; }
.grid { stroke: #e7e7e7; stroke-width: 1; }
.axis { stroke: #c2c2c2; stroke-width: 1; }
.ref { stroke: #666666; stroke-width: 1.5; }
.s1 { fill: #257de0; }
.s2 { fill: #f47230; }
.k1 { stroke: #257de0; stroke-width: 2; }
.k2 { stroke: #f47230; stroke-width: 2; }
.dot { stroke: #ffffff; stroke-width: 2; }
@media (prefers-color-scheme: dark) {
  .bg { fill: #191919; }
  .t1, .row { fill: #efefef; }
  .t2, .tick, .leg, .val { fill: #9c9c9c; }
  .grid { stroke: #303030; }
  .axis { stroke: #474747; }
  .ref { stroke: #9c9c9c; }
  .s1 { fill: #338ced; }
  .s2 { fill: #e76624; }
  .k1 { stroke: #338ced; }
  .k2 { stroke: #e76624; }
  .dot { stroke: #191919; }
}
"""


class Chart:
    def __init__(self):
        self.parts = []
        self.y = 64

    def _axis(self, title, subtitle, nrows, lo, hi, ticks, fmt_tick):
        """title, ticks and grid of a log-scale panel; returns (x, top)"""
        def x(val):
            val = min(max(val, lo), hi)
            return PLOT_X0 + (math.log10(val) - math.log10(lo)) / (
                math.log10(hi) - math.log10(lo)) * (PLOT_X1 - PLOT_X0)

        p, y0 = self.parts, self.y
        p.append(f'<text class="t1" x="0" y="{y0}">{esc(title)}</text>')
        p.append(f'<text class="t2" x="0" y="{y0 + 18}">{esc(subtitle)}</text>')
        top = y0 + 46
        bottom = top + nrows * ROW_H
        for t in ticks:
            tx = x(t)
            p.append(f'<line class="grid" x1="{tx:.1f}" x2="{tx:.1f}" y1="{top - 4}" '
                     f'y2="{bottom}"/>')
            p.append(f'<text class="tick" x="{tx:.1f}" y="{top - 10}" '
                     f'text-anchor="middle">{esc(fmt_tick(t))}</text>')
        self.y = bottom + 50
        return x, top

    def _row_label(self, ry, label):
        self.parts.append(f'<text class="row" x="{LABEL_W}" y="{ry + BAR_H + 1}" '
                          f'text-anchor="end" dominant-baseline="middle">{esc(label)}</text>')

    def bars(self, title, subtitle, rows, lo, hi, ticks, fmt_tick, fmt_val):
        """rows: [(label, {v: value})]; bars from the left edge, log x"""
        x, top = self._axis(title, subtitle, len(rows), lo, hi, ticks, fmt_tick)
        p = self.parts
        p.append(f'<line class="axis" x1="{PLOT_X0}" x2="{PLOT_X0}" y1="{top - 4}" '
                 f'y2="{top + len(rows) * ROW_H}"/>')
        for i, (label, vals) in enumerate(rows):
            ry = top + i * ROW_H + 4
            self._row_label(ry, label)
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
                p.append(f'<path class="s{s + 1}" d="{d}"><title>{esc(label)} · {esc(name)}: '
                         f'{esc(fmt_val(val))}</title></path>')
                p.append(f'<text class="val" x="{bx1 + 5:.1f}" y="{by + BAR_H / 2}" '
                         f'dominant-baseline="middle">{esc(fmt_val(val))}</text>')

    def ratios(self, title, subtitle, rows, lo, hi, ticks):
        """rows: [(label, {v: ratio})]; lollipops from the 1x line, log x"""
        x, top = self._axis(title, subtitle, len(rows), lo, hi, ticks, fmt_x)
        p = self.parts
        x1 = x(1)
        p.append(f'<line class="ref" x1="{x1:.1f}" x2="{x1:.1f}" y1="{top - 4}" '
                 f'y2="{top + len(rows) * ROW_H}"/>')
        for i, (label, vals) in enumerate(rows):
            ry = top + i * ROW_H + 4
            self._row_label(ry, label)
            for s, (v, name) in enumerate(SERIES):
                if v not in vals:
                    continue
                r = vals[v]
                cy = ry + s * (BAR_H + PAIR_GAP) + BAR_H / 2
                cx = x(r)
                p.append(f'<line class="k{s + 1}" x1="{x1:.1f}" x2="{cx:.1f}" y1="{cy}" '
                         f'y2="{cy}"/>')
                p.append(f'<circle class="s{s + 1} dot" cx="{cx:.1f}" cy="{cy}" r="5">'
                         f'<title>{esc(label)} · {esc(name)}: {esc(fmt_x(r))}</title></circle>')
                # label away from the stem: right of the dot above 1x, left below
                if r >= 1:
                    p.append(f'<text class="val" x="{cx + 9:.1f}" y="{cy}" '
                             f'dominant-baseline="middle">{esc(fmt_x(r))}</text>')
                else:
                    p.append(f'<text class="val" x="{cx - 9:.1f}" y="{cy}" text-anchor="end" '
                             f'dominant-baseline="middle">{esc(fmt_x(r))}</text>')

    def write(self, path, aria):
        H = self.y - 26
        legend, lx = [], 0
        for s, (v, name) in enumerate(SERIES):
            legend.append(f'<rect class="s{s + 1}" x="{lx}" y="20" width="12" height="12" '
                          f'rx="3"/><text class="leg" x="{lx + 18}" y="30">{esc(name)}</text>')
            lx += 30 + 8 * len(name)
        svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W + 40}" height="{H + 40}" '
               f'viewBox="-20 -20 {W + 40} {H + 40}" role="img" aria-label="{esc(aria)}">'
               f'<style>{STYLE}</style><rect class="bg" x="-20" y="-20" width="{W + 40}" '
               f'height="{H + 40}"/>' + "".join(legend) + "".join(self.parts) + "</svg>\n")
        open(path, "w").write(svg)


# chart 1: Maxima vs 7.0.0 (-n)
c1 = Chart()
c1.bars("Header generation time (-n)",
        "median of 3 runs, log scale — shorter is better",
        [(f"{c} {mode_flags(m)}", {v: gen_med[(c, m, v)] for v in VERSIONS})
         for c in CASES for m in modes_of[c]],
        0.003, 300, [0.01, 0.1, 1, 10, 100], fmt_s, fmt_s)
c1.bars("Generated code: one full inversion trahrhe(pc)",
        "ns per rank, all dimensions, 100k random ranks at the largest test parameters, "
        "median of 5 runs, log scale — shorter is better",
        [(f"{c} -t0 -n", {v: max(bench[(c, "t0n", v)], key=lambda d: d["E"])["ns"]
                          for v in VERSIONS}) for c in CASES],
        1, 10000, [1, 10, 100, 1000, 10000],
        lambda t: f"{t:g} ns" if t < 1000 else f"{t / 1000:g} µs", fmt_ns)
c1.write(f"{assets}/solver-benchmark.svg",
         "trahrhe Maxima vs 7.0.0 (native solver): generation time and inversion run time")


# chart 2: speed-up of -n over dichotomy, per version
def untiled_ratio(c, v):
    p = largest_params(c)
    dich = next(d for d in bench[(c, "t0", v)] if d["params"] == p)
    exact = next(d for d in bench[(c, "t0n", v)] if d["params"] == p)
    return dich["ns"] / exact["ns"]


def tiled_ratio(c, m, v, level):
    p = largest_params(c)
    return (tiled[(c, m[:-1], v)][p][level]["ns"] / tiled[(c, m, v)][p][level]["ns"])


deepest = {c: modes_of[c][-1] for c in CASES}  # deepest -n mode, e.g. t3n
# axis from 0.02x: room for the labels of the lowest dots
RATIO_TICKS = [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
c2 = Chart()
c2.ratios("Untiled: one full inversion trahrhe(pc)",
          "dichotomy time / -n time, largest test parameters, median of 5 runs, log scale — "
          "right of 1×: -n is faster",
          [(f"{c} -t0", {v: untiled_ratio(c, v) for v in VERSIONS}) for c in CASES],
          0.02, 20, RATIO_TICKS)
rows = []
for c in CASES:
    m = deepest[c]
    for level, d in sorted(tiled[(c, m, "new")][largest_params(c)].items()):
        dim = d["dim"] if len(d["dim"]) <= 6 else f"L{level}"  # long names: level
        rows.append((f"{c} -{m[:-1]} · {dim}",
                     {v: tiled_ratio(c, m, v, level) for v in VERSIONS}))
c2.ratios("Tiled: level functions <d>_trahrhe_<d> on random tile paths",
          "dichotomy time / -n time per call, deepest tiling of each domain, one row per level, "
          "log scale — right of 1×: -n is faster",
          rows, 0.02, 20, RATIO_TICKS)
c2.write(f"{assets}/dichotomy-vs-exact.svg",
         "trahrhe: speed-up of exact mode (-n) over dichotomy, Maxima and 7.0.0")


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
        print(f"| {c} | `{mode_flags(m)}` | {fmt_s(o)} | {fmt_s(n)} | {ratio(o, n)}{flag} |")
tot_o = sum(gen_med[(c, m, 'old')] for c in CASES for m in modes_of[c])
tot_n = sum(gen_med[(c, m, 'new')] for c in CASES for m in modes_of[c])
print(f"TOTAL -n old={tot_o:.1f}s new={tot_n:.2f}s ratio={tot_o / tot_n:.0f}")

print("## bench")
print("| Case | Parameters | Points | Maxima `-n` | 7.0.0 `-n` | 7.0.0 dichotomy | "
      "Fallbacks / inversion, Maxima → 7.0.0 |")
print("|---|---|--:|--:|--:|--:|--:|")
for c in CASES:
    for i, o in enumerate(bench[(c, "t0n", "old")]):
        n = bench[(c, "t0n", "new")][i]
        d = bench[(c, "t0", "new")][i]
        print(f"| {c} | {o['params']} | {o['E']:.2e} | {fmt_range(o)} | {fmt_range(n)} | "
              f"{fmt_range(d)} | {o['fb']:.2f} → {n['fb']:.2f} |")
fails = [(k, d["params"]) for k, ds in bench.items() for d in ds if d["fail"]]
print("BENCH roundtrip failures:", fails)

print("## checks")
print("| Case | Check | Maxima fallbacks | 7.0.0 fallbacks |")
print("|---|---|--:|--:|")
for c in CASES:
    for m in modes_of[c]:
        for kind in ("rank", "tiled"):
            if (c, m, kind, "old") in checks:
                o, n = checks[(c, m, kind, "old")], checks[(c, m, kind, "new")]
                if o[2] or n[2]:
                    print(f"| {c} | {kind} `{mode_flags(m)}` | {o[2]:,} | {n[2]:,} |")
bad = {k: v for k, v in checks.items() if v[0] != 0 or v[1] != 0}
print("CHECK failures:", bad, "total checks:", len(checks))

print("## dvx-untiled")
print("| Case | Parameters | Maxima dichotomy | Maxima `-n` | Speed-up | "
      "7.0.0 dichotomy | 7.0.0 `-n` | Speed-up |")
print("|---|---|--:|--:|--:|--:|--:|--:|")
for c in CASES:
    for i, od in enumerate(bench[(c, "t0", "old")]):
        oe, nd, ne = (bench[(c, "t0n", "old")][i], bench[(c, "t0", "new")][i],
                      bench[(c, "t0n", "new")][i])
        print(f"| {c} | {od['params']} | {fmt_range(od)} | {fmt_range(oe)} | "
              f"{fmt_x(od['ns'] / oe['ns'])} | {fmt_range(nd)} | {fmt_range(ne)} | "
              f"{fmt_x(nd['ns'] / ne['ns'])} |")

print("## dvx-tiled")
print("| Case | Mode | Level | Maxima dichotomy | Maxima `-n` | Speed-up | Fallbacks / call | "
      "7.0.0 dichotomy | 7.0.0 `-n` | Speed-up | Fallbacks / call |")
print("|---|---|---|--:|--:|--:|--:|--:|--:|--:|--:|")
for c in CASES:
    p = largest_params(c)
    for m in modes_of[c]:
        if m == "t0n":
            continue
        for level in sorted(tiled[(c, m, "new")][p]):
            cells = []
            for v in VERSIONS:
                dd, de = tiled[(c, m[:-1], v)][p][level], tiled[(c, m, v)][p][level]
                cells += [fmt_range(dd), fmt_range(de), fmt_x(dd["ns"] / de["ns"]),
                          f"{de['fb']:.2f}"]
            dim = tiled[(c, m, "new")][p][level]["dim"]
            print(f"| {c} | `-{m[:-1]}` | {level} ({dim}) | " + " | ".join(cells) + " |")

print("## dvx-gen")
print("| Case | Tiling | Maxima dichotomy | Maxima `-n` | 7.0.0 dichotomy | 7.0.0 `-n` |")
print("|---|---|--:|--:|--:|--:|")
for c in CASES:
    for m in modes_of[c]:
        print(f"| {c} | `-{m[:-1]}` | " + " | ".join(
            fmt_s(gen_med[(c, mm, v)]) for v in VERSIONS for mm in (m[:-1], m)) + " |")

# every header of a domain and tiling (with or without -n, either version)
# must give the same tile bounds
mismatch = []
for (c, m, v), ps in tiled.items():
    for p, levels in ps.items():
        for level, d in levels.items():
            ref = tiled[(c, m.rstrip("n"), "new")][p][level]["checksums"]
            if d["checksums"] != ref or len(ref) != 1:
                mismatch.append((c, m, v, p, level))
print("TILED checksum mismatches:", mismatch, "tiled series:", len(tiled))

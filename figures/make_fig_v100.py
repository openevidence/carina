#!/usr/bin/env python3
"""Draw the CARINA v1.0.0 benchmark plate.

    python make_fig_v100.py --data fig_v100_data.json --out fig_v100_benchmarks

Writes <out>.png (300 dpi) and <out>.pdf. Every number on the plate comes from the data file. A JSON file
that holds the same block under the key "figure_data_v100" also works. Text is laid out for an
Arial-width font (Arial, Helvetica or Liberation Sans); --font-dir adds a folder of .ttf files.
"""
import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

BLUE, PALE, GREY, INK, SOFT = "#0067A5", "#A9CDE6", "#8C8C8C", "#1F1F1F", "#5C5C5C"
MID, FAINT = "#6BA9D1", "#C9DFEE"          # second and third shade of CARINA's blue
GREY2, GREY3 = "#B4B4B4", "#D6D6D6"        # the same for hifiasm
WARN = "#A84B00"                            # where CARINA is behind, or a check is not exact
GUIDE = "#ECECEC"
W = 183.0                                   # mm, a double-column page
SMALL, TEXT, HEAD, TITLE = 7.0, 7.4, 8.0, 9.4


def style(font_dir=None):
    if font_dir:
        for f in Path(font_dir).glob("*.ttf"):
            font_manager.fontManager.addfont(str(f))
    have = {f.name for f in font_manager.fontManager.ttflist}
    fam = [f for f in ("Arial", "Helvetica", "Liberation Sans", "Arimo", "DejaVu Sans") if f in have]
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": fam, "font.size": TEXT, "axes.linewidth": 0.6, "axes.edgecolor": "#3A3A3A",
        "axes.labelcolor": INK, "text.color": INK, "xtick.color": "#3A3A3A", "xtick.labelcolor": INK, "xtick.labelsize": SMALL,
        "xtick.major.size": 2.4, "xtick.major.width": 0.6, "xtick.major.pad": 1.8, "axes.labelsize": SMALL, "axes.labelpad": 2.0,
        "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.default": "regular", "axes.unicode_minus": False})


class Page:
    """A page measured in mm from its top left corner."""

    def __init__(self, height):
        self.h = height
        self.fig = plt.figure(figsize=(W / 25.4, height / 25.4), facecolor="white")

    def axes(self, x, y, w, h, rows, xlim, ticks, label, fmt=None, log=False):
        ax = self.fig.add_axes([x / W, 1 - (y + h) / self.h, w / W, h / self.h])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.set_ylim(rows - 0.5, -0.5)
        ax.yaxis.set_major_locator(NullLocator())
        if log:
            ax.set_xscale("log")
        ax.set_xlim(*xlim)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(fmt or (lambda v, _: f"{v:g}")))
        for k, line in enumerate(label.split("\n")):
            ax.annotate(line, (0.5, 0), (0, -18.6 - 8.1 * k), xycoords="axes fraction", textcoords="offset points",
                        ha="center", va="baseline", fontsize=SMALL)
        ax.patch.set_visible(False)
        return ax

    def text(self, x, y, s, size=TEXT, color=INK, ha="left", va="center", **k):
        return self.fig.text(x / W, 1 - y / self.h, s, fontsize=size, color=color, ha=ha, va=va, **k)

    def title(self, y, letter, title, sub):
        self.text(2, y, letter, size=12, fontweight="bold", va="baseline")
        self.text(7.5, y, title, size=TITLE, va="baseline")
        self.text(7.5, y + 4.1, sub, size=SMALL, color=SOFT, va="baseline")


def guides(ax, rows):
    for r in rows:
        ax.axhline(r, color=GUIDE, lw=0.7, zorder=0)


def sig(v, n=3):
    """n significant figures, without an exponent or a stripped zero."""
    d = max(0, n - 1 - math.floor(math.log10(abs(v)))) if v else 0
    return f"{v:.{d}f}"


def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n
    m, s = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, m - s) if k else 0.0, m + s


# ------------------------------------------------------------------ panel A
def panel_a(pg, d, y0):
    g = d["whole_genome"]
    order = [("carina_parents", BLUE), ("carina_hifi_only", BLUE), ("hifiasm_parents", GREY)]
    R = [g[k] for k, _ in order]
    C = [c for _, c in order]
    ca, _, hf = R
    err = lambda r: 10 ** (-r["base_quality_h1"] / 10) + 10 ** (-r["base_quality_h2"] / 10)
    both = lambda r, k: r[k + "_h1"] + r[k + "_h2"]
    total = lambda r: r["relocations"] + r["splits"] + r["large_indels"]
    pg.title(y0, "A", f"Whole human genome: {hf['hours'] / ca['hours']:.1f}× faster than hifiasm with fewer assembly errors, but shorter contigs",
             f"Diploid HG002, {g['genome_gb']:g} Gb, {g['coverage']}× PacBio HiFi reads, {g['cpus']} CPUs")
    # key
    key = pg.fig.add_axes([134 / W, 1 - (y0 + 5.0) / pg.h, 47 / W, 3.2 / pg.h]); key.axis("off")
    key.set_xlim(0, 47); key.set_ylim(0, 3.2)
    for x, m, s, t in ((8.6, "o", 4.6, "haplotype 1"), (28.6, "D", 4.0, "haplotype 2")):
        key.plot([x], [1.45], m, ms=s, color=INK, mew=0)
        key.text(x + 1.9, 1.35, t, fontsize=SMALL, va="center", color=INK)

    X, GAP, H = 33.0, 6.6, 18.6
    w = (W - 2 - X - 3 * GAP) / 4
    y1, y2 = y0 + 11.6, y0 + 46.8
    names = [(f"CARINA v{d['carina_version'][:3]}", "with parents' reads"), (f"CARINA v{d['carina_version'][:3]}", "HiFi reads only"),
             (f"hifiasm {d['hifiasm_version']}", "with truth k-mers*")]
    for y in (y1, y2):
        for i, (a, b) in enumerate(names):
            c = y + H * (i + 0.5) / 3
            pg.text(2, c - 1.45, a, size=TEXT, color=BLUE if i < 2 else "#4A4A4A", fontweight="bold")
            pg.text(2, c + 1.45, b, size=SMALL, color=INK)

    def head(k, y, s, color=BLUE):
        pg.text(X + k * (w + GAP), y - 2.2, s, size=HEAD, color=color, fontweight="bold", va="baseline")

    def slot(k, y, *a, span=1, **kw):
        return pg.axes(X + k * (w + GAP), y, w * span + GAP * (span - 1), H, 3, *a, **kw)

    def pair(ax, key_, fmt, pad, clip=None):
        guides(ax, range(3))
        for i, r in enumerate(R):
            v = [r[f"{key_}_h1"], r[f"{key_}_h2"]]
            if clip and min(v) > clip:
                ax.plot([clip * 0.985], [i], ">", ms=4.8, color=C[i], mew=0, clip_on=False)
                ax.text(clip * 0.94, i, f"off scale: {v[0]:.0f}, {v[1]:.0f}", ha="right", va="center", fontsize=SMALL,
                        bbox=dict(fc="white", ec="none", pad=0.6))
                continue
            ax.plot(v[:1], [i], "o", ms=5.2, color=C[i], mew=0.6, mec="white", zorder=3)
            ax.plot(v[1:], [i], "D", ms=4.5, color=C[i], mew=0.6, mec="white", zorder=4)
            ax.text(max(v) + pad, i, f"{fmt(v[0])}, {fmt(v[1])}", ha="left", va="center", fontsize=SMALL,
                    bbox=dict(fc="white", ec="none", pad=0.6))

    # run time, memory
    for k, key_, xl, tk, lab, s in (
            (0, "hours", (0, 10.4), (0, 4, 8), "Run time\n(hours, lower is better)", f"{hf['hours'] / ca['hours']:.1f}× faster"),
            (1, "memory_gib", (0, 146), (0, 50, 100), "Peak memory\n(GiB, lower is better)", f"{hf['memory_gib'] / ca['memory_gib']:.1f}× less memory")):
        ax = slot(k, y1, xl, tk, lab)
        for i, r in enumerate(R):
            ax.barh(i, r[key_], height=0.56, color=C[i], lw=0)
            ax.text(r[key_] + xl[1] * 0.02, i, f"{r[key_]:.1f}", va="center", ha="left", fontsize=SMALL)
        head(k, y1, s)
    # base quality, switch errors
    pair(slot(2, y1, (57, 63), (58, 60, 62), "Base quality vs finished genome\n(Phred scale, higher is better)"), "base_quality", lambda v: f"{v:.1f}", 0.32)
    head(2, y1, f"{err(hf) / err(ca):.1f}× fewer base errors")
    pair(slot(3, y1, (0, 0.47), (0, 0.1, 0.2, 0.3), "Haplotype switch errors\n(%, lower is better)"), "switch_pct", lambda v: sig(v, 2), 0.022)
    head(3, y1, f"{both(hf, 'switch_pct') / both(ca, 'switch_pct'):.1f}× fewer switches")
    # structural errors
    ax = slot(0, y2, (0, 100), (0, 20, 40, 60), "Large structural errors, ≥10 kb\n(count, lower is better)")
    for i, r in enumerate(R):
        x = 0
        for k_, c in zip(("relocations", "splits", "large_indels"), ((BLUE, MID, PALE), (BLUE, MID, PALE), (GREY, GREY2, GREY3))[i]):
            ax.barh(i, r[k_], left=x, height=0.56, color=c, lw=0)
            x += r[k_]
        ax.text(x + 2, i, f"{x}", va="center", ha="left", fontsize=SMALL, fontweight="bold")
        ax.text(x + 12.5, i, f"({r['relocations']}+{r['splits']}+{r['large_indels']})" + ("†" if i == 1 else ""), va="center", ha="left", fontsize=SMALL)
    head(0, y2, f"{total(hf) / total(ca):.1f}× fewer large errors")
    # Hamming
    pair(slot(1, y2, (0, 0.30), (0, 0.1, 0.2), "Markers on the wrong haplotype\n(%, lower is better)"), "hamming_pct", lambda v: f"{v:.2f}", 0.014, clip=0.30)
    lead = hf["hamming_pct_h2"] < ca["hamming_pct_h2"]
    head(1, y2, "hifiasm leads on hap. 2" if lead else "Fewer misplaced markers", WARN if lead else BLUE)
    # contiguity
    ax = slot(2, y2, (45, 95), (50, 60, 70, 80, 90), "Aligned haplotype contig length (NGA50, Mb, higher is better)", span=2)
    guides(ax, range(3))
    for i, r in enumerate(R):
        if i == 1:
            v = r["nga50_mb_closer_parent"]
            ax.plot([v], [i], "h", ms=6.0, color=C[i], mew=0.6, mec="white", zorder=3)
            ax.text(v + 1.4, i, f"{v:.1f}†", va="center", ha="left", fontsize=SMALL, bbox=dict(fc="white", ec="none", pad=0.6))
            continue
        a, b = r["nga50_mb_h1"], r["nga50_mb_h2"]
        ax.plot([a], [i], "o", ms=5.2, color=C[i], mew=0.6, mec="white", zorder=3)
        ax.plot([b], [i], "D", ms=4.5, color=C[i], mew=0.6, mec="white", zorder=3)
        ax.text(b + 1.4, i, f"{a:.1f}, {b:.1f}", va="center", ha="left", fontsize=SMALL, bbox=dict(fc="white", ec="none", pad=0.6))
    p = ca["primary_nga50_mb"]
    ax.plot([p], [0], "s", ms=4.6, mfc="white", mec=BLUE, mew=1.0, zorder=3)
    ax.text(p + 1.4, 0, f"{p:.1f}, primary‡", va="center", ha="left", fontsize=SMALL, color=INK, bbox=dict(fc="white", ec="none", pad=0.6))
    r1, r2 = hf["nga50_mb_h1"] / ca["nga50_mb_h1"], hf["nga50_mb_h2"] / ca["nga50_mb_h2"]
    lo, hi = sorted((f"{r1:.1f}", f"{r2:.1f}"))
    head(2, y2, f"hifiasm contigs {lo if lo == hi else lo + '–' + hi}× longer", WARN)
    return y2 + H + 9.4


# ------------------------------------------------------------------ panel B
def panel_b(pg, d, y0):
    rows = d["chromosomes"]
    f = lambda tool, ch, ex: next(r for r in rows if (r["tool"], r["chrom"], r["extra"]) == (tool, ch, ex))
    ca, no, hf = f("carina", "chr20", "hic"), f("carina", "chr20", "hifi"), f("hifiasm", "chr20", "hic")
    e = "hamming_within_contigs_pct"
    pg.title(y0, "B", f"No parents needed: Hi-C contacts cut chromosome 20 phasing error from {sig(no[e])}% to {sig(ca[e])}%",
             "Diploid HG002, PacBio HiFi reads plus the data named in each row; Hi-C is real Arima data")
    H, y1 = 24.6, y0 + 12.8
    n = len(rows) + 0.35
    pos = [i + (0.35 if r["chrom"] == "chr1" else 0) for i, r in enumerate(rows)]
    yy = lambda p: y1 + H * (p + 0.5) / n
    what = {"hifi": "HiFi reads only", "hic": "+ Hi-C contacts", "trio": "+ parents' reads"}
    seen = set()
    for r, p in zip(rows, pos):
        if r["chrom"] not in seen:
            pg.text(2, yy(p), "Chr " + r["chrom"][3:], fontweight="bold")
            seen.add(r["chrom"])
        car = r["tool"] == "carina"
        pg.text(12.5, yy(p), "CARINA" if car else "hifiasm", color=BLUE if car else "#4A4A4A", fontweight="bold")
        pg.text(25, yy(p), what[r["extra"]])
        pg.text(51.5, yy(p), str(r["cpus"]), ha="center")
        pg.text(166, yy(p), f"{r['minutes']:.1f}", ha="center")
        pg.text(177, yy(p), str(r["large_structural_errors"]), ha="center",
                fontweight="bold" if r["large_structural_errors"] else "normal")
    for x, s in ((51.5, "CPUs"), (166, "Run time\n(min)"), (177, "Large\nerrors")):
        for k, line in enumerate(reversed(s.split("\n"))):
            pg.text(x, y1 - 2.0 - 2.75 * k, line, size=SMALL, color=SOFT, ha="center", va="baseline")
    ax = pg.axes(58, y1, 41, H, n, (0.05, 90), (0.1, 1, 10), "Markers on the wrong haplotype\n(%, log scale, lower is better)", log=True)
    guides(ax, pos)
    for r, p in zip(rows, pos):
        c = BLUE if r["tool"] == "carina" else GREY
        v, wv = r[e], r["hamming_whole_chromosome_pct"]
        far = wv is not None and wv / v > 1.2
        if far:
            ax.plot([v, wv], [p, p], color=c, lw=1.0, zorder=2)
            ax.plot([wv], [p], "o", ms=4.8, mfc="white", mec=c, mew=1.0, zorder=3)
        ax.plot([v], [p], "o", ms=5.2, color=c, mew=0.6, mec="white", zorder=4)
        t = sig(v) + (f" (whole chr {sig(wv)})" if far else "")
        ax.text((wv if far else v) * 1.32, p, t, va="center", ha="left", fontsize=SMALL, bbox=dict(fc="white", ec="none", pad=0.5))
    pg.text(58, y1 - 2.0, f"With Hi-C, {hf[e] / ca[e]:.1f}× below hifiasm", size=HEAD, color=BLUE, fontweight="bold", va="baseline")
    for x, w, k, xl, tk, lab, s in (
            (105.5, 22, "memory_gib", (0, 23), (0, 10, 20), "Peak memory\n(GiB, lower is better)", f"{hf['memory_gib'] / ca['memory_gib']:.1f}× less"),
            (134, 21.5, "nga50_mb", (0, 90), (0, 40, 80), "Aligned contigs (NGA50)\n(Mb, higher is better)", "Similar length")):
        ax = pg.axes(x, y1, w, H, n, xl, tk, lab)
        for r, p in zip(rows, pos):
            ax.barh(p, r[k], height=0.58, color=BLUE if r["tool"] == "carina" else GREY, lw=0)
            ax.text(r[k] + xl[1] * 0.025, p, f"{r[k]:.2f}" if k == "memory_gib" else f"{r[k]:.1f}", va="center", ha="left", fontsize=SMALL)
        pg.text(x, y1 - 2.0, s, size=HEAD, color=BLUE, fontweight="bold", va="baseline")
    assert abs(hf["nga50_mb"] / ca["nga50_mb"] - 1) < 0.05, "contig lengths are no longer similar: rewrite the heading"
    return y1 + H + 9.6


# ------------------------------------------------------------------ panel C
def panel_c(pg, d, y0):
    rows = d["breadth"]
    prev = [r for r in rows if r.get("previous")]
    top = max(r["memory_gib"] for r in rows)
    v0 = "v" + d["previous_version"]
    pg.title(y0, "C", f"One command, no tuning: {len(rows)} data sets from bacteria to human in about {top:.0f} GiB of memory or less",
             "No read type, genome size or ploidy given; primary assembly (one merged copy) for all but the bacteria")
    H, y1 = 4.2 * len(rows), y0 + 12.8
    yy = lambda i: y1 + H * (i + 0.5) / len(rows)
    last = None
    for i, r in enumerate(rows):
        if r["group"] != last:
            pg.text(2, yy(i), r["group"], color=SOFT)
            last = r["group"]
        if r["group"] == "Human":
            pg.text(15, yy(i), r["species"])
        else:                               # species in italics, strain upright
            species, strain = " ".join(r["species"].split()[:2]), " ".join(r["species"].split()[2:])
            t = pg.text(15, yy(i) - 0.15, species, fontstyle="italic", va="center_baseline")
            end = t.get_window_extent(pg.fig.canvas.get_renderer()).x1 / pg.fig.bbox.width * W
            pg.text(end + 0.9, yy(i) - 0.15, strain, va="center_baseline")
        pg.text(39, yy(i), r["reads"])
        pg.text(56, yy(i), str(r["cpus"]), ha="center")
        k = f"{r['contigs']}"
        if r.get("haplotypes"):
            k = "1 per haplotype"
        elif r.get("closed_circles"):
            k += ", closed" if r["closed_circles"] == r["contigs"] else f", {r['closed_circles']} closed"
        pg.text(60.5, yy(i), k)
    for x, s, ha in ((39, "Reads", "left"), (56, "CPUs", "center"), (60.5, "Contigs", "left")):
        pg.text(x, y1 - 2.0, s, size=SMALL, color=SOFT, ha=ha, va="baseline")
    # key for the previous release
    key = pg.fig.add_axes([139.5 / W, 1 - (y0 + 5.0) / pg.h, 40 / W, 3.2 / pg.h]); key.axis("off")
    key.set_xlim(0, 40); key.set_ylim(0, 3.2)
    for x, c, t in ((3, BLUE, "v" + d["carina_version"][:3]), (17, FAINT, v0 + ", same data")):
        key.add_patch(Rectangle((x, 0.5), 3.4, 1.9, fc=c, ec="none"))
        key.text(x + 4.4, 1.35, t, fontsize=SMALL, va="center")
    box = dict(fc="white", ec="none", pad=0.5)

    ax = pg.axes(80.5, y1, 22, H, len(rows), (0, 29), (0, 10, 20), "Contig length, N50\n(Mb, higher is better)")
    guides(ax, range(len(rows)))
    for i, r in enumerate(rows):
        p = r.get("previous")
        if p and abs(p["n50_mb"] / r["n50_mb"] - 1) > 0.05:
            ax.plot([p["n50_mb"], r["n50_mb"]], [i, i], color=PALE, lw=1.4, zorder=1)
            ax.plot([p["n50_mb"]], [i], "o", ms=4.8, mfc=FAINT, mec=BLUE, mew=0.6, zorder=2)
            x, t = max(p["n50_mb"], r["n50_mb"]), f"{r['n50_mb']:.1f} (was {p['n50_mb']:.1f})"
        else:
            x, t = r["n50_mb"], f"{r['n50_mb']:.1f}"
        ax.plot([r["n50_mb"]], [i], "o", ms=5.2, color=BLUE, mew=0.6, mec="white", zorder=3)
        ax.text(x + 1.75, i, t, va="center", ha="left", fontsize=SMALL, bbox=box)
        if r.get("previous_crashed"):
            ax.text(0.3, i, f"{v0} failed", va="center", ha="left", fontsize=SMALL, color=SOFT, bbox=box)

    ax = pg.axes(106.3, y1, 23, H, len(rows), (18, 80), (20, 40, 60, 80), "Base quality from reads\n(Phred, higher is better)")
    guides(ax, range(len(rows)))
    for i, r in enumerate(rows):
        q, p = r["base_quality"], r.get("previous")
        if isinstance(q, str):
            if p:
                o = p["base_quality"]
                ax.plot([o, 78.5], [i, i], color=PALE, lw=1.4, zorder=1)
                ax.plot([o], [i], "o", ms=4.8, mfc=FAINT, mec=BLUE, mew=0.6, zorder=2)
                ax.text(o - 3.3, i, f"{o:.1f}", va="center", ha="right", fontsize=SMALL, color=SOFT, bbox=box)
                ax.plot([79], [i], ">", ms=5, color=BLUE, mew=0, clip_on=False, zorder=3)
                ax.text(76.5, i, "0 err", va="center", ha="right", fontsize=SMALL, bbox=box, zorder=4)
            else:
                ax.plot([79], [i], ">", ms=5, color=BLUE, mew=0, clip_on=False)
                ax.text(76, i, q, va="center", ha="right", fontsize=SMALL, bbox=box)
            continue
        if p:                                # both values, outside the pair: new in black, old in grey
            o = p["base_quality"]
            ax.plot([o, q], [i, i], color=PALE, lw=1.4, zorder=1)
            ax.plot([o], [i], "o", ms=4.8, mfc=FAINT, mec=BLUE, mew=0.6, zorder=2)
            ax.text(o + (3.3 if o > q else -3.3), i, f"{o:.1f}", va="center", ha="left" if o > q else "right", fontsize=SMALL, color=SOFT, bbox=box)
        right = not (p and p["base_quality"] > q)
        ax.plot([q], [i], "o", ms=5.2, color=BLUE, mew=0.6, mec="white", zorder=3)
        ax.text(q + (3.3 if right else -3.3), i, f"{q:.1f}", va="center", ha="left" if right else "right", fontsize=SMALL, bbox=box)

    up = lambda k: max(r["previous"][k] / r[k] for r in prev)
    for x, w, get, xl, tk, lab, s in (
            (135.5, 17.5, lambda r: r["memory_gib"], (0, 15.5), (0, 5, 10), "Peak memory\n(GiB, lower is better)", f"Up to {up('memory_gib'):.1f}× less"),
            (159.5, 18, lambda r: r["seconds"] / 60, (0, 15.8), (0, 5, 10), "Run time\n(min, lower is better)", f"Up to {up('seconds'):.1f}× faster")):
        ax = pg.axes(x, y1, w, H, len(rows), xl, tk, lab)
        for i, r in enumerate(rows):
            v, p = get(r), r.get("previous")
            if p:
                ax.barh(i, get(p), height=0.62, color=FAINT, lw=0)
                ax.text(get(p) + 0.35, i, f"{get(p):.1f}", va="center", ha="left", fontsize=SMALL, color=SOFT)
            ax.barh(i, v, height=0.62, color=BLUE, lw=0)
            ax.text(v + 0.35, i, f"{v:.1f}", va="center", ha="left", fontsize=SMALL)
        pg.text(x, y1 - 2.0, s, size=HEAD, color=BLUE, fontweight="bold", va="baseline")
    return y1 + H + 9.6


# ------------------------------------------------------------------ panel D
def panel_d(pg, d, y0):
    n = d["nulls"]
    zero = all(s["false_contigs"] == 0 for s in n["random_dna"]) and not any(n["same_output"].values())
    assert zero and n["uneven_depth_false_contigs"] == 0 and n["shuffled_hic_chr20_equals_no_hic"], "a null check is no longer zero: rewrite panel D"
    rc = n["hic"]["random_contacts"]
    pg.title(y0, "D", "Checks with a known answer: random DNA gives no contigs, and shuffled reads give the same assembly",
             "Circles hold the count of false results; the ideal everywhere is zero")
    y1 = y0 + 8.0
    cv = pg.fig.add_axes([0, 1 - (y1 + 29) / pg.h, 1, 29 / pg.h]); cv.axis("off")
    cv.set_xlim(0, W); cv.set_ylim(29, 0)

    def dot(x, y, v, r=1.75):
        cv.add_patch(Circle((x, y), r, fc=BLUE, ec="none"))
        cv.text(x, y + 0.05, str(v), color="white", fontsize=TEXT, fontweight="bold", ha="center", va="center_baseline")

    size = lambda b: f"{b // 1000000} Mb" if b >= 1000000 else f"{b // 1000} kb"
    cv.text(2, 1.6, "False contigs assembled", fontsize=HEAD, fontweight="bold", color=BLUE, va="center")
    cv.text(2, 6.0, "Reads from random DNA of five sizes", fontsize=TEXT, va="center")
    for i, s in enumerate(n["random_dna"]):
        dot(5 + 9.6 * i, 10.2, s["false_contigs"])
        cv.text(5 + 9.6 * i, 14.0, size(s["bases"]), fontsize=SMALL, ha="center", va="center")
    dot(5, 20.6, n["uneven_depth_false_contigs"])
    u = n["uneven_depth"]
    cv.text(8.4, 20.6, f"Uneven depth: {u['chromosome_x']}× chromosome,\n{u['plasmid_x']}× plasmid", fontsize=TEXT, va="center", linespacing=1.15)

    X = 60
    cv.text(X, 1.6, "Outputs that changed for the same data", fontsize=HEAD, fontweight="bold", color=BLUE, va="center")
    s = n["same_output"]
    items = [(s["reads_shuffled"], "Read order shuffled"), (s["all_reads_reverse_complemented"], "Every read reverse-complemented"),
             (s["parents_swapped"], "Parents swapped"), (s["hic_mates_swapped"], "Hi-C read pairs swapped"), (s["run_repeated"], "Same run repeated"),
             (0, "Real Hi-C pairs shuffled: same as no Hi-C")]
    for i, (v, t) in enumerate(items):
        y = 6.0 + 3.85 * i
        dot(X + 1.8, y, v, 1.6)
        cv.text(X + 5, y, t, fontsize=TEXT, va="center")
    pc = n["half_reads_reverse_complemented_length_change_pct"]
    y = 6.0 + 3.85 * len(items)
    cv.text(X, y, f"{pc:.2f}%", fontsize=TEXT, fontweight="bold", color=WARN, va="center")
    cv.text(X + 8.6, y, "length change if half the reads are flipped§", fontsize=TEXT, va="center")

    x0 = 124
    cv.text(x0, 1.6, "False Hi-C links in null simulations", fontsize=HEAD, fontweight="bold", color=BLUE, va="center")
    lab = {"random_contacts": "Random contacts", "signal_leaking": "Real signal elsewhere", "contacts_against_reads": "Contacts against the reads"}
    ax = pg.axes(x0, y1 + 3.6, W - 4 - x0, 20.0, 3, (0, 0.8), (0, 0.2, 0.4, 0.6, 0.8), "False links (% of trials, line = 95% interval)")
    for i, (k, t) in enumerate(lab.items()):
        v = n["hic"][k]
        lo, hi = wilson(v["false"], v["trials"])
        ax.text(0, i - 0.17, f"{t}: {v['false']} in {v['trials']:,}", fontsize=TEXT, va="center", ha="left")
        ax.plot([100 * lo, 100 * hi], [i + 0.22] * 2, color=BLUE, lw=1.8, solid_capstyle="butt", clip_on=False)
        ax.plot([100 * v["false"] / v["trials"]], [i + 0.22], "o", ms=5, color=BLUE, mew=0.6, mec="white", clip_on=False, zorder=4)
    return y1 + 31.0


def built_on_final(d):
    """Names the parts run on the final engine, or None when all of them were."""
    rows, n = d["breadth"], d["nulls"]
    new = [r for r in rows if r["release_build"]]
    quality = all(r["base_quality_release_build"] for r in rows)
    b_all = all(r.get("release_build", True) for r in d["chromosomes"] if r["tool"] == "carina")
    b_c20 = all(r.get("release_build", True) for r in d["chromosomes"] if r["tool"] == "carina" and r["chrom"] == "chr20")
    parts = ["A"] * d["whole_genome"]["release_build"] + (["B"] if b_all else (["B (chr20 phasing/RAM/time)"] if b_c20 else []))
    if len(new) == len(rows) and quality:
        parts.append("C")
    elif new:
        cpus = sorted({r["cpus"] for r in new})
        assert len(cpus) == 1 and all(r["cpus"] != cpus[0] for r in rows if not r["release_build"]), "name the final-engine rows of C another way"
        parts.append(f"the {cpus[0]}-CPU rows of C" + ("" if quality else " (except base quality)"))
    if n["release_build"] and n["hic_release_build"]:
        parts.append("D")
    elif n["release_build"]:
        parts.append("D (random DNA, depth, shuffle, 100%-RC, Trio swap, chr20 shuffled Hi-C)")
    elif n["hic_release_build"]:
        parts.append("the Hi-C nulls")
    if parts == ["A", "B", "C", "D"]:
        return None
    return ", ".join(parts[:-1]) + " and " + parts[-1] if len(parts) > 1 else "".join(parts) or "none"


def notes(pg, d, y, size=7.0, step=3.15):
    g = d["whole_genome"]
    cover = lambda r: g[r]["coverage_pct"]
    s = ["A: structural errors = relocations + splits + large indels. *hifiasm's haplotype markers came from the finished HG002 genome, "
         "CARINA's from the parents' reads. "
         f"† Scored against the closer parent; {cover('carina_hifi_only'):.0f}% of both haplotypes covered ({cover('carina_parents'):.0f}% with parents). "
         f"‡ Merged copy, may switch haplotype; N50 {g['carina_parents']['primary_n50_mb']:.1f} Mb.",
         "B: filled circles count markers within each contig, the open circle across the whole chromosome; large errors are scored against the closer parent.",
         f"C: N50 is contig length, not correctness. Illumina, mixed and noisier Nanopore reads still run the v{d['previous_version']} engine, unchanged.",
         "D: § read strand is evidence against sequencing errors, so flipping half the reads is new information; N50 is unchanged (fission yeast)."]
    made = built_on_final(d)
    if made:
        s.append(f"Run on the final v{d['carina_version'][:3]} engine: {made}. All other values: earlier v{d['carina_version'][:3]} release candidates.")
    probe = pg.fig.text(0, 0, "", fontsize=size)
    r = pg.fig.canvas.get_renderer()

    def wide(t):
        probe.set_text(t)
        return probe.get_window_extent(r).width / pg.fig.bbox.width * W

    lines = []
    for t in s:
        cur = ""
        for word in t.split(" "):
            if cur and wide(cur + " " + word) > W - 4.5:
                lines.append(cur)
                cur = word
            else:
                cur = (cur + " " + word).strip()
        lines.append(cur)
    probe.remove()
    for k, t in enumerate(lines):
        pg.text(2, y + step * k, t, size=size, color=SOFT, va="baseline")
    return y + step * len(lines)


def draw(d, height=None):
    if height is None:                      # first pass measures the page, second pass draws it
        pg = Page(300.0)
        height = compose(pg, d) + 0.6
        plt.close(pg.fig)
    pg = Page(height)
    compose(pg, d)
    return pg.fig


def compose(pg, d):
    y = panel_a(pg, d, 5.0)
    y = panel_b(pg, d, y + 5.8)
    y = panel_c(pg, d, y + 5.8)
    y = panel_d(pg, d, y + 5.8)
    return notes(pg, d, y + 3.4)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", default="fig_v100_benchmarks")
    ap.add_argument("--font-dir")
    a = ap.parse_args()
    d = json.loads(Path(a.data).read_text())
    d = d.get("figure_data_v100", d)
    style(a.font_dir)
    f = draw(d)
    f.savefig(a.out + ".png", dpi=300)
    f.savefig(a.out + ".pdf")
    print("wrote", a.out + ".png", a.out + ".pdf")


if __name__ == "__main__":
    main()

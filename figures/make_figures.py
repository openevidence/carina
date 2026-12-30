#!/usr/bin/env python3
"""Reproducible comparison plates for CARINA (reads the frozen benchmark JSONs of the current release).

Every plotted number is read from benchmarks/*.json; nothing is typed by hand.
Usage:  python figures/make_figures.py            (writes PNG + PDF beside this file)
"""
import json, math, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(os.path.dirname(HERE), "benchmarks")
load = lambda n: json.load(open(os.path.join(BENCH, n)))
SYN, DEV, BLIND, GPU = (load("synthetic_14_canaries.json"), load("real_dev_genomes.json"),
                        load("blind_holdout_genomes.json"), load("gpu_bethe_parity.json"))

CK = next(k for k in SYN if k.startswith("carina_v"))   # e.g. "carina_v020"
assert CK in DEV, "synthetic and real benchmark files come from different releases"

# ---------------------------------------------------------------- style
NAVY, GOLD, TEAL, PLUM, ROSE = "#2E3B8E", "#D98E00", "#2A9D8F", "#7B5EA7", "#B5567D"
GREY, LIGHT, BAND, CRIMSON, INK = "#8C8C8C", "#D9D9D9", "#F5F6FA", "#C0392B", "#222222"
TOOLS = {  # base tool -> (display name, colour, marker)
    "carina":  ("CARINA",  NAVY, "o"),
    "hifiasm": ("hifiasm", GOLD, "s"),
    "flye":    ("Flye",    TEAL, "^"),
    "spades":  ("SPAdes",  PLUM, "D"),
    "megahit": ("MEGAHIT", ROSE, "v"),
}
ORDER = list(TOOLS)
MODE = {"ont": "ONT mode", "dip": "diploid", "default": "default"}
HALO = [pe.withStroke(linewidth=2.0, foreground="white")]
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7,
    "axes.labelsize": 7.6, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
    "axes.linewidth": 0.75, "axes.edgecolor": "#2A2A2A", "axes.grid": False,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.75,
    "ytick.major.width": 0.75, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
W = 7.8  # plate width, inches


def base(tool):
    return tool.split("_")[0]


def tool_label(tool):
    b, _, m = tool.partition("_")
    return TOOLS[b][0] + (f" ({MODE[m]})" if m and m != "default" else "")


def axes_in(fig, x, y, w, h, **kw):
    """Axes placed in inches from the top-left corner of the plate."""
    H = fig.get_figheight()
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def despine(ax, left=False):
    for s in ("top", "right") + (("left",) if left else ()):
        ax.spines[s].set_visible(False)


def panel(fig, x, y, letter, title):
    H = fig.get_figheight()
    fig.text(x / W, 1 - y / H, letter, fontsize=11.5, fontweight="bold", color="#111111", va="baseline")
    fig.text((x + 0.19) / W, 1 - y / H, title, fontsize=8.3, color=INK, va="baseline")


def key(fig, x, y, tools, extra=()):
    """One-line marker key (inches from top-left)."""
    H = fig.get_figheight()
    ax = fig.add_axes([0, 1 - (y + 0.1) / H, 1, 0.2 / H]); ax.axis("off")
    ax.set_xlim(0, W); ax.set_ylim(0, 1)
    for t in tools:
        name, c, m = TOOLS[t]
        ax.plot([x], [0.5], marker=m, ms=5, color=c, mec="white", mew=0.4, ls="none")
        txt = name + (" (zero flags)" if t == "carina" else "")
        ax.text(x + 0.09, 0.5, txt, color=c, va="center", fontsize=7.2,
                fontweight="bold" if t == "carina" else "normal")
        x += 0.2 + 0.062 * len(txt)
    for draw, txt in extra:
        x += 0.15
        draw(ax, x); ax.text(x + 0.09, 0.5, txt, color="#555555", va="center", fontsize=6.8)
        x += 0.2 + 0.055 * len(txt)


def offsets(n, span=0.52):
    return np.linspace(span / 2, -span / 2, n) if n > 1 else np.array([0.0])


def rows_bg(ax, n):
    for i in range(n):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color=BAND, lw=0, zorder=0)
    ax.set_ylim(n - 0.5, -0.5)


def fmt_bp(v):
    return f"{v/1e6:.2f} Mb" if v >= 1e6 else f"{v/1e3:.0f} kb" if v >= 1e4 else f"{v/1e3:.1f} kb"


def save(fig, name):
    fig.savefig(os.path.join(HERE, name + ".png"), dpi=300)
    fig.savefig(os.path.join(HERE, name + ".pdf"))
    plt.close(fig)


# ---------------------------------------------------------------- data
SYN_CASES = [  # (key, plain label)
    ("T1_hifi", "Haploid · HiFi"),
    ("T1_ont", "Haploid · ONT"),
    ("T1_illumina", "Haploid · short paired-end"),
    ("T2_lowcov_ont_dip", "Diploid, low coverage · noisy ONT"),
    ("T3_highhet_short_dip", "Diploid, high heterozygosity · short"),
    ("T4_tetraploid_hifi", "Tetraploid · HiFi"),
    ("T4_tetraploid_ont", "Tetraploid · ONT"),
    ("T5_unlabeled_3way", "Unlabeled HiFi + ONT + short mix"),
    ("T6_uneven_plasmid", "Uneven coverage + plasmid · HiFi"),
    ("T7_segdup_trisomy", "Segmental dup. + trisomy · HiFi"),
    ("T8_chimera_unlinked", "Chimeras + unlinked repeat · HiFi"),
    ("T9_strand_sv", "Strand bias + large SV · HiFi"),
]


def syn_runs(case):
    """[(tool, record)] for one synthetic case, CARINA first, fixed tool order."""
    out = [("carina", SYN[CK][case])]
    out += [(r["tool"], r) for r in SYN["incumbents"] if r["case"] == case]
    return sorted(out, key=lambda tr: ORDER.index(base(tr[0])))


SPECIES = {"ecoli": "E. coli", "yeast": "S. cerevisiae", "bsubtilis": "B. subtilis", "saureus": "S. aureus"}
READS = {"hifi": "HiFi", "ont": "ONT", "ill": "Illumina PE", "illumina": "Illumina PE"}


def _real_cases():
    """[(key, species, reads, accession or None, source)] in file order, read from the JSONs."""
    out = []
    for src in (DEV, BLIND):
        recs = src["runs"] if "runs" in src else src[CK] + src["incumbents"]
        for r in recs:
            k = r["case"]
            if any(k == c[0] for c in out):
                continue
            parts = k.split("_")[1:]
            reads = READS[next(q for q in parts if q in READS)]
            if "r10" in parts: reads += " R10.4"
            if "dip" in parts: reads = "diploid · " + reads
            out.append((k, SPECIES[parts[0]], reads, r.get("accession"), src))
    return out


REAL_CASES = _real_cases()


def real_runs(case, src):
    recs = src["runs"] if "runs" in src else src[CK] + src["incumbents"]
    out = [(r["tool"], r) for r in recs if r["case"] == case]
    return sorted(out, key=lambda tr: ORDER.index(base(tr[0])))


def n50_tally(cases, tol=0.95):
    """How many genomes have CARINA's N50 within 5% of (or above) the best specialist's."""
    ok = 0
    for k, *_, src in cases:
        d = {t: r["n50"] for t, r in real_runs(k, src)}
        ok += d["carina"] >= tol * max(v for t, v in d.items() if t != "carina")
    return ok, len(cases)


def ont_vs_flye(cases, tol=0.95):
    """On ONT genomes with a reference: (genomes where CARINA's NGA50 is within 5% of Flye's or above, total)."""
    ok = n = 0
    for k, sp, reads, acc, src in cases:
        d = {base(t): r for t, r in real_runs(k, src)}
        if "ONT" in reads and "flye" in d and "ref_nga50" in d["carina"]:
            n += 1; ok += d["carina"]["ref_nga50"] >= tol * d["flye"]["ref_nga50"]
    return ok, n


def real_title(prefix, cases):
    a, b = n50_tally(cases)
    k, n = ont_vs_flye(cases)
    t = f"{prefix}: N50 within 5% of the best specialist on {a} of {b}"
    return t + (f"; ONT NGA50 level with Flye or above on {k} of {n}" if n else "")


# ================================================================ FIGURE 1
def fig1():
    n = len(SYN_CASES)
    runs = [syn_runs(k) for k, _ in SYN_CASES]
    H = 8.05
    fig = plt.figure(figsize=(W, H))
    top, rh = 0.98, 0.43
    hh = n * rh
    xA, wA, xB, wB, xM, wM, xC, wC = 2.08, 2.2, 4.5, 1.05, 5.68, 0.8, 6.66, 1.0

    n_collapse = sum(any(r["nga50"] == 0 for t, r in rr if t != "carina") for rr in runs)
    assert all(r["nga50"] > 0 for rr in runs for t, r in rr if t == "carina")
    mis_carina = sum(r["misassemblies"] for rr in runs for t, r in rr if t == "carina")
    sw_max = max(r["switch_error"] for rr in runs for t, r in rr if t == "carina")

    def hollow(ax, x):
        ax.plot([x], [0.5], marker="o", ms=5, mfc="white", mec=CRIMSON, mew=1.0, ls="none")
    key(fig, 0.12, 0.42, ORDER, extra=[(hollow, "hollow, red edge: under half of the genome recovered (NGA50 = 0)")])

    # ---- A: NGA50
    panel(fig, 0.1, 0.22, "A", f"CARINA assembles all {n} stress tests; a specialist collapses in {n_collapse}")
    ax = axes_in(fig, xA, top, wA, hh); rows_bg(ax, n); despine(ax, left=True)
    for i, rr in enumerate(runs):
        for (t, r), dy in zip(rr, offsets(len(rr))):
            _, c, m = TOOLS[base(t)]
            v = r["nga50"] / 1e3
            if r["nga50"] == 0:
                ax.plot(0, i - dy, marker=m, ms=5.2, mfc="white", mec=CRIMSON, mew=1.0, ls="none", zorder=4, clip_on=False)
                ax.text(14, i - dy, f"{TOOLS[base(t)][0]}: {100*r['genome_fraction']:.0f}% of genome",
                        color=CRIMSON, fontsize=6.3, va="center", zorder=5)
            else:
                ax.plot([0, v], [i - dy] * 2, color=c, lw=0.9 if t != "carina" else 1.6, alpha=0.55, zorder=2, solid_capstyle="butt")
                ax.plot(v, i - dy, marker=m, ms=5.6 if t == "carina" else 4.8, color=c, mec="white", mew=0.4, ls="none", zorder=4)
    ax.set_xlim(-16, 470); ax.set_xticks([0, 100, 200, 300, 400])
    ax.set_yticks(range(n)); ax.set_yticklabels([l for _, l in SYN_CASES], fontsize=7.0)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.set_xlabel("NGA50 against ground truth\n(kb, higher is better)")

    # ---- B: switch error + misassemblies
    mis_inc = sum(r["misassemblies"] for rr in runs for t, r in rr if t != "carina")
    assert mis_carina == 0, "CARINA has misassemblies: rewrite the panel B title"
    panel(fig, xB - 0.2, 0.72, "B", f"0 misassemblies (specialists: {mis_inc})")
    ax = axes_in(fig, xB, top, wB, hh); rows_bg(ax, n); despine(ax, left=True)
    for i, rr in enumerate(runs):
        for (t, r), dy in zip(rr, offsets(len(rr))):
            _, c, m = TOOLS[base(t)]
            ax.plot(100 * r["switch_error"], i - dy, marker=m, ms=5.6 if t == "carina" else 4.8, color=c,
                    mec="white", mew=0.4, ls="none", zorder=4, clip_on=False)
    ax.set_xlim(-1.2, 27); ax.set_xticks([0, 10, 20]); ax.set_yticks([])
    ax.set_xlabel("Phasing switch error\n(%, lower is better)")

    ax = axes_in(fig, xM, top, wM, hh); rows_bg(ax, n); ax.axis("off"); ax.set_xlim(-0.5, 4.5)
    rows_bg(ax, n)
    for j, t in enumerate(ORDER):
        ax.plot(j, -0.82, marker=TOOLS[t][2], ms=4.8, color=TOOLS[t][1], mec="white", mew=0.4, clip_on=False, ls="none")
    for i, rr in enumerate(runs):
        d = {base(t): r["misassemblies"] for t, r in rr}
        for j, t in enumerate(ORDER):
            if t in d:
                bad = d[t] > 0
                ax.text(j, i, str(d[t]), ha="center", va="center", fontsize=7.2,
                        color=CRIMSON if bad else (NAVY if t == "carina" else "#555555"),
                        fontweight="bold" if (bad or t == "carina") else "normal")
            else:
                ax.text(j, i, "·", ha="center", va="center", fontsize=7, color="#B0B0B0")
    ax.text(2, n - 0.5 + 0.45, "Misassemblies\n(· = not run)", ha="center", va="top", fontsize=7.6, linespacing=1.25)

    # ---- C: QV
    panel(fig, xC - 0.12, 0.72, "C", "Base accuracy")
    ax = axes_in(fig, xC, top, wC, hh); rows_bg(ax, n); despine(ax, left=True)
    for i, rr in enumerate(runs):
        for (t, r), dy in zip(rr, offsets(len(rr))):
            _, c, m = TOOLS[base(t)]
            ax.plot(r["qv"], i - dy, marker=m, ms=5.6 if t == "carina" else 4.8, color=c,
                    mec="white", mew=0.4, ls="none", zorder=4, clip_on=False)
    qcap = max(r["qv"] for rr in runs for _, r in rr)
    ax.axvline(qcap, color=GREY, lw=0.6, ls=(0, (2, 2)), zorder=1)
    ax.set_xlim(20, qcap + 3); ax.set_xticks([20, 30, 40, 50, 60]); ax.set_yticks([])
    ax.set_xlabel(f"Consensus QV\n({qcap:.0f} = no errors found)")

    # ---- D: scorecard
    yD = top + hh + 0.98
    panel(fig, 0.1, yD - 0.12, "D", "Structural and invariance checks (CARINA, same command)")
    cv = SYN[CK]
    circ = lambda k: f"{cv[k]['circular_closed']}/{cv[k]['circular_expected']}"
    nn, oi = cv["T10_null_noise"], cv["T10_order_invariance"]
    same = oi["sha256_orig"] == oi["sha256_shuf"] and oi["bit_exact"]
    tiles = [
        (circ("T1_hifi"), "circular replicons closed", f"haploid HiFi (ONT {circ('T1_ont')}, short {circ('T1_illumina')})"),
        (circ("T6_uneven_plasmid"), "circular replicons closed", "uneven coverage + plasmid, HiFi"),
        (f"{nn['bytes']} bytes", "output from pure-noise reads", "no contigs invented" if nn["pass"] else "FAILED"),
        ("bit-exact" if same else "DIFFERS", "after shuffling read order", f"SHA-256 {oi['sha256_orig'][:10]}… both runs"),
    ]
    tw, gap = (W - 0.24 - 3 * 0.12) / 4, 0.12
    for j, (big, mid, small) in enumerate(tiles):
        ax = axes_in(fig, 0.12 + j * (tw + gap), yD, tw, 0.78); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.add_patch(FancyBboxPatch((0.01, 0.02), 0.98, 0.96, boxstyle="round,pad=0,rounding_size=0.06",
                                    fc=BAND, ec="none", transform=ax.transAxes))
        ax.text(0.06, 0.68, big, fontsize=15, color=NAVY, fontweight="bold", va="center")
        ax.text(0.06, 0.36, mid, fontsize=7.4, color=INK, va="center")
        ax.text(0.06, 0.15, small, fontsize=6.3, color="#555555", va="center")
    save(fig, "fig1_unified_adversarial")


# ================================================================ FIGURE 2
def real_block(fig, y0, cases, rh=0.2, gap=0.13, xlabel=True):
    """Rows = genome x tool. Dot columns (N50, k-mer QV) + right-aligned numeric table."""
    rows, y = [], 0.0
    for key_, sp, reads, acc, src in cases:
        rr = real_runs(key_, src)
        rows.append((y, key_, sp, reads + (f" · {acc}" if acc else ""), rr)); y += len(rr) + gap / rh
    total = y - gap / rh
    hh = total * rh
    xT, xN, wN, xQ, wQ, xTab = 1.42, 2.55, 1.32, 4.0, 0.85, 4.98
    cols = [("Contigs", lambda r: f"{r['n_contigs']:,}"),
            ("Size\n(Mb)", lambda r: f"{r['total_len']/1e6:.1f}"),
            ("NGA50", lambda r: fmt_bp(r["ref_nga50"]) if "ref_nga50" in r else "–"),
            ("Genome\nfraction", lambda r: f"{100*r['ref_gf']:.1f}%" if "ref_gf" in r else "–"),
            ("Misas-\nsemblies", lambda r: f"{r['ref_mis']}" if "ref_mis" in r else "–"),
            ("QV vs\nreference", lambda r: f"{r['ref_qv']:.1f}" if "ref_qv" in r else "–")]
    cw_in = np.array([0.40, 0.36, 0.50, 0.48, 0.48, 0.48]); assert len(cw_in) == len(cols)
    edge = np.cumsum(cw_in) / cw_in.sum() * len(cols) - 0.12   # right edge of each column

    axL = axes_in(fig, 0.1, y0, xN - 0.1, hh); axL.axis("off"); axL.set_xlim(0.1, xN); axL.set_ylim(total - 0.5, -0.5)
    axN = axes_in(fig, xN, y0, wN, hh); axQ = axes_in(fig, xQ, y0, wQ, hh)
    axT = axes_in(fig, xTab, y0, W - 0.12 - xTab, hh); axT.axis("off")
    axT.set_xlim(0, len(cols)); axT.set_ylim(total - 0.5, -0.5)
    qmax = 70
    for ax in (axN, axQ):
        ax.set_ylim(total - 0.5, -0.5); ax.set_yticks([]); despine(ax, left=True)
    for gi, (ys, key_, sp, reads, rr) in enumerate(rows):
        lo, hi = ys - 0.5, ys + len(rr) - 0.5
        for ax in (axL, axN, axQ, axT):
            ax.axhspan(lo, hi, color=BAND, lw=0, zorder=0)
        mid = (lo + hi) / 2
        axL.text(0.16, mid - 0.42, sp, fontsize=7.4, fontstyle="italic", color=INK, va="center")
        axL.text(0.16, mid + 0.42, reads, fontsize=6.3, color="#555555", va="center")
        has_q = False
        for k, (t, r) in enumerate(rr):
            yy = ys + k
            name, c, m = TOOLS[base(t)]
            ms = 5.6 if t == "carina" else 4.8
            axL.plot(xT + 0.05, yy, marker=m, ms=ms - 0.6, color=c, mec="white", mew=0.4, ls="none")
            axL.text(xT + 0.15, yy, tool_label(t), color=c, fontsize=6.9, va="center",
                     fontweight="bold" if t == "carina" else "normal")
            axN.plot(r["n50"], yy, marker=m, ms=ms, color=c, mec="white", mew=0.4, ls="none", zorder=4)
            right = r["n50"] > 1.2e6
            axN.annotate(fmt_bp(r["n50"]), (r["n50"], yy), xytext=(-5 if right else 5, 0), textcoords="offset points",
                         ha="right" if right else "left", va="center", fontsize=6.3, color="#555555")
            q, qr = r.get("yak_qv_adj"), r.get("yak_qv_raw")
            if q is not None or r.get("yak_qv_zero_errors"):
                has_q = True
                if r.get("yak_qv_zero_errors") or (q is not None and math.isinf(q)):
                    axQ.plot(qmax - 1.2, yy, marker=">", ms=5.2, color=c, mec="white", mew=0.4, ls="none", zorder=4, clip_on=False)
                    axQ.text(qmax - 3.4, yy, "no errors found", ha="right", va="center", fontsize=6.0, color="#555555")
                else:
                    if qr is not None and abs(qr - q) >= 2.0:
                        axQ.plot([qr, q], [yy, yy], color=c, lw=0.8, alpha=0.6, zorder=2)
                        axQ.plot(qr, yy, marker=m, ms=ms - 0.8, mfc="white", mec=c, mew=0.8, ls="none", zorder=3)
                    axQ.plot(q, yy, marker=m, ms=ms, color=c, mec="white", mew=0.4, ls="none", zorder=4)
            for j, (_, f) in enumerate(cols):
                txt = f(r)
                worst = False
                axT.text(edge[j], yy, txt, ha="right", va="center", fontsize=6.6,
                         color=c if t == "carina" else ("#B0B0B0" if txt == "–" else "#444444"),
                         fontweight="bold" if t == "carina" else "normal")
        if not has_q:
            axQ.text(48, mid, "not measured", ha="center", va="center", fontsize=6.3, color="#9A9A9A", fontstyle="italic")
    axN.set_xscale("log"); axN.set_xlim(2.5e3, 9e6)
    axN.set_xticks([1e4, 1e5, 1e6]); axN.set_xticklabels(["10 kb", "100 kb", "1 Mb"]); axN.minorticks_off()
    axQ.set_xlim(26, qmax); axQ.set_xticks([30, 40, 50, 60])
    if xlabel:
        axN.set_xlabel("Contig N50 (log scale)")
        axQ.set_xlabel("k-mer QV (yak)\nopen: raw, if ≥2 apart")
    else:
        for ax in (axN, axQ):
            ax.set_xticks([]); ax.spines["bottom"].set_visible(False)
    for j, (h, _) in enumerate(cols):
        axT.text(edge[j], -0.75, h, ha="right", va="bottom", fontsize=6.3, color=INK, linespacing=1.1)
    return hh


def fig2():
    H = 9.95 + 0.2 * (sum(len(real_runs(c[0], c[4])) for c in REAL_CASES) - 25)
    fig = plt.figure(figsize=(W, H))
    dev = [c for c in REAL_CASES if c[4] is DEV]; blind = [c for c in REAL_CASES if c[4] is BLIND]
    panel(fig, 0.1, 0.22, "A", real_title("Public genomes", dev))
    yA = 0.72
    hA = real_block(fig, yA, dev, xlabel=False)
    yB = yA + hA + 0.72
    panel(fig, 0.1, yB - 0.42, "B", real_title("blind holdouts, run once", blind))
    hB = real_block(fig, yB, blind, xlabel=True)

    # ---- C: capability matrix (synthetic ground truth)
    yC = yB + hB + 1.08
    panel(fig, 0.1, yC - 0.42, "C", "Share of the true genome recovered, by input type (synthetic ground truth)")
    colsC = [("T1_illumina", "Short reads\nhaploid"), ("T3_highhet_short_dip", "Short reads\nhigh-het diploid"),
             ("T1_hifi", "HiFi\nhaploid"), ("T1_ont", "ONT\nhaploid"),
             ("T5_unlabeled_3way", "Unlabeled\n3-way mix"), ("T4_tetraploid_hifi", "Tetraploid\nHiFi"),
             ("T4_tetraploid_ont", "Tetraploid\nONT"), ("T10_null_noise", "Pure noise\n(should be empty)")]
    hC = 5 * 0.25
    ax = axes_in(fig, 1.3, yC, W - 1.3 - 0.95, hC)
    ax.set_xlim(0, len(colsC)); ax.set_ylim(5, 0)
    cmap = mpl.colormaps["YlGnBu"]; norm = mpl.colors.Normalize(0, 100)
    dagger = False
    for j, (case, lab) in enumerate(colsC):
        ax.text(j + 0.5, -0.12, lab, ha="center", va="bottom", fontsize=6.5, linespacing=1.1, color=INK)
        d = {}
        if case == "T10_null_noise":
            nn = SYN[CK][case]
            d["carina"] = ("carina", None, f"{nn['bytes']} bytes")
        else:
            for t, r in syn_runs(case):
                d[base(t)] = (t, 100 * r["genome_fraction"], None)
        for i, t in enumerate(ORDER):
            if t not in d:
                ax.add_patch(Rectangle((j, i), 1, 1, fc="#F2F2F2", ec="white", lw=1.2))
                ax.text(j + 0.5, i + 0.5, "not run", ha="center", va="center", fontsize=5.9, color="#A8A8A8")
                continue
            full, v, txt = d[t]
            if v is None:
                ax.add_patch(Rectangle((j, i), 1, 1, fc="white", ec="white", lw=1.2))
                ax.add_patch(Rectangle((j + 0.04, i + 0.08), 0.92, 0.84, fc="white", ec=NAVY, lw=0.9))
                ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center", fontsize=6.6, color=NAVY, fontweight="bold")
                continue
            mark = "†" if "_" in full and full.split("_")[1] != "default" else ""
            dagger |= bool(mark)
            ax.add_patch(Rectangle((j, i), 1, 1, fc=cmap(norm(v)), ec="white", lw=1.2))
            ax.text(j + 0.5, i + 0.5, f"{v:.0f}%{mark}", ha="center", va="center", fontsize=6.8,
                    color="white" if v > 62 else "#1A1A1A")
    ax.set_yticks(np.arange(5) + 0.5)
    ax.set_yticklabels([TOOLS[t][0] for t in ORDER], fontsize=7.2)
    for lab, t in zip(ax.get_yticklabels(), ORDER):
        lab.set_color(TOOLS[t][1]); lab.set_fontweight("bold" if t == "carina" else "normal")
    ax.tick_params(axis="both", length=0); ax.set_xticks([])
    for s in ax.spines.values(): s.set_visible(False)
    cax = axes_in(fig, W - 0.78, yC + 0.08, 0.1, hC - 0.16)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), cax=cax); cb.outline.set_visible(False)
    cb.set_ticks([0, 50, 100]); cb.ax.tick_params(length=2, labelsize=6.3)
    cb.set_label("genome fraction (%)", fontsize=6.5)
    note = "CARINA: one command, no read-type or ploidy flag."
    if dagger: note += "   † specialist run in its ONT mode."
    fig.text(1.3 / W, 1 - (yC + hC + 0.17) / H, note, fontsize=6.5, color="#555555", va="center")
    key(fig, 0.12, 0.42, ORDER)
    save(fig, "fig2_real_and_blind")


# ================================================================ FIGURE 3
def versus(rows, field):
    """{specialist: (cases where CARINA's value is lower, cases where both were measured)}."""
    out = {}
    for *_, rr in rows:
        d = {base(t): r[field] for t, r in rr if r.get(field) is not None}
        for t, v in d.items():
            if t != "carina" and "carina" in d:
                k, n = out.get(t, (0, 0)); out[t] = (k + (d["carina"] < v), n + 1)
    return out


def fig3():
    rowsA = []  # (section, label, reads or None, runs)
    for k, lab in SYN_CASES:
        rowsA.append(("Synthetic stress tests", lab, None, syn_runs(k)))
    for k, sp, reads, acc, src in REAL_CASES:
        rowsA.append(("Public genomes" if src is DEV else "blind holdouts", sp, reads, real_runs(k, src)))
    rh, top = 0.262, 1.08
    xA, wA, xB = 2.2, 2.55, 5.0
    wB = W - 0.2 - xB
    ypos, y, last = [], 0.0, None
    for sec, *_ in rowsA:
        if sec != last and last is not None: y += 0.2 / rh
        ypos.append(y); y += 1; last = sec
    total = y
    yC = top + total * rh + 1.22
    hC = 1.5
    H = yC + hC + 0.5
    fig = plt.figure(figsize=(W, H))
    key(fig, 0.12, 0.42, ORDER)

    # ---- titles from the data
    syn = rowsA[:len(SYN_CASES)]
    faster = sum(all(r["wall_s"] > rr[0][1]["wall_s"] for t, r in rr[1:]) for *_, rr in syn)
    real_w = [rr[0][1]["wall_s"] for *_, rr in rowsA[len(SYN_CASES):]]
    panel(fig, 0.1, 0.22, "A", f"CARINA is the fastest tool on {faster} of {len(SYN_CASES)} stress tests; "
                               f"real genomes take {min(real_w)/60:.1f}–{max(real_w)/60:.1f} min")
    mem = versus(rowsA, "peak_rss_mb")
    names = lambda ts: " and ".join(TOOLS[t][0] for t in ts)
    less = [t for t in ORDER if t in mem and mem[t][0] == mem[t][1]]
    more = [t for t in ORDER if t in mem and mem[t][0] == 0]
    mixed = [t for t in ORDER if t in mem and 0 < mem[t][0] < mem[t][1]]
    l1 = f"Less memory than {names(less)}" if less else "Peak memory"
    l2 = "; ".join(([f"more than {names(more)}"] if more else []) +
                   [f"below {TOOLS[t][0]} in {mem[t][0]} of {mem[t][1]}" for t in mixed])
    panel(fig, xB - 0.2, 0.72, "B", l1 + ("," if l2 else ""))
    fig.text((xB - 0.01) / W, 1 - 0.87 / H, l2, fontsize=8.3, color=INK, va="baseline")

    # ---- A wall clock, B peak memory: same rows
    axL = axes_in(fig, 0.1, top, xA - 0.1, total * rh); axL.axis("off"); axL.set_xlim(0, 1); axL.set_ylim(total - 0.5, -0.5)
    axW = axes_in(fig, xA, top, wA, total * rh); axM = axes_in(fig, xB, top, wB, total * rh)
    for ax in (axW, axM):
        despine(ax, left=True); ax.set_ylim(total - 0.5, -0.5); ax.set_yticks([])
    last = None
    for i, ((sec, lab, sub, rr), yy) in enumerate(zip(rowsA, ypos)):
        if i % 2 == 0:
            for ax in (axL, axW, axM): ax.axhspan(yy - 0.5, yy + 0.5, color=BAND, lw=0, zorder=0)
        if sub is None:
            axL.text(0.985, yy, lab, ha="right", va="center", fontsize=6.9, color=INK)
        else:
            t2 = axL.text(0.985, yy, " · " + sub, ha="right", va="center", fontsize=6.9, color=INK)
            fig.canvas.draw()
            bb = t2.get_window_extent().transformed(axL.transData.inverted())
            axL.text(bb.x0, yy, lab, ha="right", va="center", fontsize=6.9, color=INK, fontstyle="italic")
        for (t, r), dy in zip(rr, offsets(len(rr), 0.5)):
            _, c, m = TOOLS[base(t)]
            kw = dict(marker=m, ms=5.4 if t == "carina" else 4.6, color=c, mec="white", mew=0.4, ls="none", zorder=4)
            axW.plot(r["wall_s"], yy - dy, **kw)
            if r.get("peak_rss_mb") is not None:
                axM.plot(r["peak_rss_mb"] / 1024, yy - dy, **kw)
        if sec != last:
            first = last is None
            axW.text(1.0, yy - (0.42 if first else 0.5), sec, transform=axW.get_yaxis_transform(), ha="right",
                     va="top" if first else "bottom", fontsize=6.6, color="#777777", fontstyle="italic",
                     path_effects=HALO, zorder=6)
            last = sec
    wmax = max(r["wall_s"] for *_, rr in rowsA for _, r in rr)
    axW.set_xscale("log"); axW.set_xlim(1.2, wmax * 1.6)
    axW.set_xticks([t for t in (3, 10, 30, 100, 300, 1000) if t < wmax * 1.6])
    axW.set_xticklabels([f"{t:,}" for t in axW.get_xticks()]); axW.minorticks_off()
    axW.set_xlabel("Wall-clock time (s, log scale, lower is better)")
    axM.set_xscale("log"); axM.set_xlim(0.15, 40); axM.set_xticks([0.3, 1, 3, 10, 30])
    axM.set_xticklabels(["0.3", "1", "3", "10", "30"]); axM.minorticks_off()
    axM.set_xlabel("Peak memory (GiB, log scale, lower is better)")
    th = {f["threads"] for f in (SYN, DEV, BLIND) if "threads" in f}
    if th:
        fig.text(0.1 / W, 1 - (top + total * rh + 0.62) / H,
                 f"All tools run with the same thread count ({' or '.join(str(t) for t in sorted(th))}); "
                 "memory is the peak resident set size of the process.", fontsize=6.5, color="#555555", va="center")

    # ---- C: GPU
    g = GPU["runs"]; smax = max(r["speedup_x"] for r in g); dmax = max(r["max_eval_diff"] for r in g)
    kok = all(r["exact_k_match"] for r in g) and min(r["k_accuracy_1to4"] for r in g) == 1.0
    best = max(g, key=lambda r: r["speedup_x"])
    gpu = GPU["gpu_name"].replace("NVIDIA ", "").split(" ")[0]
    panel(fig, 0.1, yC - 0.22, "C", f"{gpu} GPU: up to {smax:.1f}× faster on the batched eigensolve, same eigenvalues")
    ax = axes_in(fig, 0.72, yC, 3.5, hC); despine(ax)
    xs = np.arange(len(g))
    for x, r in zip(xs, g):
        v = r["speedup_x"]
        ax.bar(x, v, width=0.56, color=NAVY if v >= 1 else GREY, lw=0, zorder=3)
        ax.text(x, v + 0.5, f"{v:.1f}×" if v >= 1 else f"{v:.2f}×\nGPU slower", ha="center", va="bottom", fontsize=7.0,
                color=NAVY if v >= 1 else "#555555", fontweight="bold" if v >= 1 else "normal", linespacing=1.1)
    ax.axhline(1, color=CRIMSON, lw=0.7, ls=(0, (3, 2)), zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{r['batch_B']:,} matrices\n{r['matrix_N']}×{r['matrix_N']}" for r in g], fontsize=6.6)
    ax.set_xlim(-0.5, len(g) - 0.45); ax.set_ylim(0, smax * 1.3); ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_ylabel("Speed-up over CPU\n(×; dashed = CPU)"); ax.tick_params(axis="x", length=0)
    tiles = [(f"{smax:.1f}×", "largest speed-up", f"{best['batch_B']:,} matrices of {best['matrix_N']}×{best['matrix_N']}"),
             (f"{dmax:.2e}", "largest eigenvalue gap", "GPU vs CPU, all batch sizes"),
             ("100%" if kok else "MISMATCH", "same component count", "K from 1 to 4, every matrix")]
    x0, tw, thh, gap = 4.55, W - 0.12 - 4.55, 0.5, 0.1
    for j, (big, mid, small) in enumerate(tiles):
        a = axes_in(fig, x0, yC - 0.1 + j * (thh + gap), tw, thh); a.axis("off"); a.set_xlim(0, 1); a.set_ylim(0, 1)
        a.add_patch(FancyBboxPatch((0.005, 0.03), 0.99, 0.94, boxstyle="round,pad=0,rounding_size=0.04",
                                   fc=BAND, ec="none", transform=a.transAxes))
        a.text(0.04, 0.5, big, fontsize=12.5, color=NAVY, fontweight="bold", va="center")
        a.text(0.44, 0.66, mid, fontsize=7.4, color=INK, va="center")
        a.text(0.44, 0.3, small, fontsize=6.4, color="#555555", va="center")
    save(fig, "fig3_systems_and_gpu")


if __name__ == "__main__":
    fig1(); fig2(); fig3()
    print("wrote 3 plates to", HERE)

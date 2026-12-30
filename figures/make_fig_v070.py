#!/usr/bin/env python3
"""CARINA v0.7.0 master benchmark plate.

Every plotted number is read from v070_benchmarks.json; nothing is typed by hand.

    python make_fig_v070.py [--json PATH] [--outdir DIR]
"""
import argparse
import json
import os

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
C = {"old": "#CBD5E1", "v061": "#7C98B3", "v070": "#0B6E6E", "hifi": "#C26D4A"}
NAME = {"old": "CARINA v0.4-ext (genome) / v0.5.0 (chromosomes)", "v061": "CARINA v0.6.1",
        "v070": "CARINA v0.7.0", "hifi": "hifiasm 0.25.0"}
INK, SOFT = "#1F2937", "#6B7280"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9.6,
    "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SOFT,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def find_json(arg):
    cands = [arg] if arg else [os.path.join(HERE, "..", "benchmarks", "v070_benchmarks.json"),
                               os.path.join(HERE, "v070_benchmarks.json")]
    for p in cands:
        if p and os.path.exists(p):
            return p
    raise SystemExit("v070_benchmarks.json not found; pass --json")


def hap(run, i):
    """Uniform per-haplotype record from any of the JSON's layouts (lengths in Mb)."""
    asm = run.get("assemblies")
    h = (asm or run).get(("hap%d" if (asm or "hap1" in run) else "h%d") % i)
    g = lambda *ks: next((h[k] for k in ks if k in h), None)
    mm = None
    for k in (("mm2_h1_pat", "mm2_h1_pat_v070") if i == 1 else ("mm2_h2_mat", "mm2_h2_mat_v070")):
        mm = mm or run.get(k)
    ng = g("ng50") or run.get("hap%d_ng50" % i)
    return {"n50": g("n50") / 1e6, "ng50": ng / 1e6 if ng else None,
            "nga50": mm["nga50"] / 1e6 if mm else None,
            "qv": g("qv_adj"), "sw": g("sw_pct", "switch_err_pct"),
            "ham": g("ham_pct", "hamming_err_pct"),
            "s10": mm["split_10k"] if mm else None, "s50": mm["split_50k"] if mm else None}


def title(ax, letter, text):
    ax.set_title(text, loc="left", pad=7, color=INK)
    ax.text(-0.02, 1.0, letter, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=12, fontweight="bold", color=INK,
            bbox=dict(fc="none", ec="none", pad=0), clip_on=False)
    ax.title.set_position((0.0, 1.0))


def two_level(ax, names, y=-0.115):
    ax.set_xticks(range(2 * len(names)))
    ax.set_xticklabels(["Hap1", "Hap2"] * len(names))
    ax.tick_params(axis="x", length=0)
    for i, n in enumerate(names):
        ax.text(2 * i + 0.5, y, n, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=8.2, color=INK)


def grouped(ax, groups, methods, val, fmt, labels=True, rot=0, width=0.8, fs=6.8, top=None):
    """groups: list of labels; val(method, gi) -> number or None."""
    w = width / len(methods)
    pos = {}
    for gi in range(len(groups)):
        for mi, m in enumerate(methods):
            v = val(m, gi)
            if v is None:
                continue
            x = gi - width / 2 + (mi + 0.5) * w
            pos[(m, gi)] = x
            ax.bar(x, v, w * 0.9, color=C[m], zorder=2)
            if labels:
                ax.annotate(fmt(v), (x, top(m, gi) if top else v), xytext=(0, 4 if top else 2), textcoords="offset points",
                            ha="center", va="bottom", fontsize=fs, rotation=rot,
                            color=INK, fontweight="bold" if m == "v070" else "normal")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(groups)
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="y", color="#E5E7EB", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    return pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    ap.add_argument("--outdir", default=HERE)
    a = ap.parse_args()
    D = json.load(open(find_json(a.json)))
    W, C20, C1 = D["hg002_wgs_3gb_32t"], D["hg002_chr20_full_32t"], D["hg002_chr1_blind_32t"]
    wgs = {"old": W["v04_ext_trio"], "v061": W["v061_trio"], "v070": W["v070_trio"],
           "hifi": W["hifiasm_0_25_0_trio"]}
    c20 = {"old": C20["v050_trio"], "v061": C20["v061_trio"], "v070": C20["v070_trio"],
           "hifi": C20["hifiasm_0_25_0_trio"]}
    c1 = {"old": C1["v050_trio"], "v061": C1["v061_trio"], "v070": C1["v070_trio"],
          "hifi": C1["hifiasm_0_25_0_trio"]}
    R = {ds: {m: (hap(r, 1), hap(r, 2)) for m, r in runs.items()}
         for ds, runs in (("wgs", wgs), ("c20", c20), ("c1", c1))}
    M4, M3 = ["old", "v061", "v070", "hifi"], ["v061", "v070", "hifi"]
    dia = dict(marker="D", ms=4.6, mfc="white", mec=INK, mew=1.0, ls="none", zorder=4)

    fig = plt.figure(figsize=(14, 8.4), facecolor="white")
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.985, top=0.84, bottom=0.105,
                          wspace=0.24, hspace=0.42)

    # ---- a: whole-genome contiguity
    ax = fig.add_subplot(gs[0, 0])
    gl = ["Hap1 (paternal)", "Hap2 (maternal)"]
    pos = grouped(ax, gl, M4, lambda m, g: R["wgs"][m][g]["n50"], lambda v: "%.1f" % v,
                  top=lambda m, g: max(x for x in (R["wgs"][m][g][k] for k in ("n50", "ng50", "nga50")) if x))
    for (m, g), x in pos.items():
        r = R["wgs"][m][g]
        if r["ng50"] is not None:
            ax.plot([x - 0.075, x + 0.075], [r["ng50"]] * 2, color=INK, lw=1.3, zorder=3)
        if r["nga50"] is not None:
            ax.plot(x, r["nga50"], **dia)
    ratios = [R["wgs"]["v070"][g]["nga50"] / R["wgs"]["v061"][g]["nga50"] for g in (0, 1)]
    for g in (0, 1):
        r = R["wgs"]["v070"][g]
        ax.annotate("NGA50 %.1f Mb\n%.2f\u00d7 v0.6.1" % (r["nga50"], ratios[g]),
                    (pos[("v070", g)], max(r["n50"], r["ng50"], r["nga50"])),
                    xytext=(-26, 34), textcoords="offset points", ha="center", va="bottom",
                    fontsize=7.4, color=C["v070"], fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=C["v070"], lw=0.7, shrinkB=16))
    ax.set_ylabel("Contig length (Mb)")
    ax.set_ylim(0, max(r[g]["n50"] for r in R["wgs"].values() for g in (0, 1)) * 1.12)
    title(ax, "a", "Whole-genome contiguity: %.2f\u00d7 / %.2f\u00d7 NGA50 over v0.6.1;\n"
                   "hifiasm remains well ahead" % tuple(ratios))

    # ---- b: chromosome-scale contiguity
    ax = fig.add_subplot(gs[0, 1])
    gl = ["Hap1", "Hap2", "Hap1", "Hap2"]
    rec = lambda m, g: R["c20" if g < 2 else "c1"][m][g % 2]
    pos = grouped(ax, gl, M4, lambda m, g: rec(m, g)["n50"], lambda v: "%.1f" % v,
                  width=0.88, fs=6.3,
                  top=lambda m, g: rec(m, g)["n50"] if (rec(m, g)["nga50"] or 0) > 1.5 * rec(m, g)["n50"]
                  else max(rec(m, g)["n50"], rec(m, g)["nga50"] or 0))
    two_level(ax, ["chr20", "chr1 (blind)"], y=-0.075)
    ax.axvline(1.5, color="#D1D5DB", lw=0.7)
    ymax = max(rec(m, g)["n50"] for m in M4 for g in range(4))
    for (m, g), x in pos.items():
        if rec(m, g)["nga50"] is not None:
            ax.plot(x, rec(m, g)["nga50"], **dia)
    v, h = rec("v070", 1), rec("hifi", 1)
    if v["n50"] > h["n50"]:
        ax.annotate("v0.7.0 %.1f Mb\n> hifiasm %.1f Mb" % (v["n50"], h["n50"]),
                    (pos[("v070", 1)], v["nga50"]), xytext=(0.95, 0.66 * ymax),
                    ha="center", va="bottom", fontsize=7.4, color=C["v070"], fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=C["v070"], lw=0.7, shrinkB=16))
    v = rec("v070", 2)
    ax.annotate("NGA50 %.1f Mb" % v["nga50"], (pos[("v070", 2)], v["nga50"]),
                xytext=(1.7, 0.43 * ymax), ha="center", va="bottom",
                fontsize=7.4, color=C["v070"], fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=C["v070"], lw=0.7, shrinkB=5))
    ax.set_ylabel("Contig length (Mb)")
    ax.set_ylim(0, max(rec(m, g)["n50"] for m in M4 for g in range(4)) * 1.1)
    fold = [rec("v070", g)["n50"] / rec("v061", g)["n50"] for g in range(4)]
    title(ax, "b", "Chromosome scale: N50 up %.1f\u2013%.1f\u00d7 over v0.6.1 on chr20\n"
                   "and on blind chr1" % (min(fold), max(fold)))

    # ---- c: base accuracy
    ax = fig.add_subplot(gs[0, 2])
    DS = [("c20", "chr20"), ("c1", "chr1 (blind)"), ("wgs", "Whole genome")]
    gl6 = ["Hap1", "Hap2"] * 3
    r6 = lambda m, g: R[DS[g // 2][0]][m][g % 2]
    off = {"v061": -0.22, "v070": 0.0, "hifi": 0.22}
    for g in range(6):
        ax.axvspan(g - 0.42, g + 0.42, color="#F3F4F6" if g // 2 % 2 == 0 else "white", zorder=0)
        for m in M3:
            q = r6(m, g)["qv"]
            ax.plot(g + off[m], q, "o", ms=7.5, color=C[m], zorder=3)
            up = q == max(r6(k, g)["qv"] for k in M3)
            ax.annotate("%.1f" % q, (g + off[m], q), xytext=(0, 7 if up else -7),
                        textcoords="offset points", ha="center",
                        va="bottom" if up else "top", fontsize=6.8, color=INK,
                        fontweight="bold" if m == "v070" else "normal")
    ge = {("v070", 0): W["v070_trio"]["ge_1mb_qv"]["h1"]["qv_adj"],
          ("v070", 1): W["v070_trio"]["ge_1mb_qv"]["h2"]["qv_adj"],
          ("v061", 0): W["v061_trio"]["hap1_ge_1mb"]["yak_qv_adj"]}
    for (m, i), q in ge.items():
        ax.plot(4 + i + off[m], q, marker="D", ms=5.2, mfc="white", mec=C[m], mew=1.4,
                ls="none", zorder=4)
        left = m == "v061"
        ax.annotate("%.1f" % q, (4 + i + off[m], q), xytext=(-6, 0) if left else (0, 5),
                    textcoords="offset points", ha="right" if left else "center",
                    va="center" if left else "bottom", fontsize=6.8, color=C[m])
    dq = [R["wgs"]["v070"][i]["qv"] - R["wgs"]["v061"][i]["qv"] for i in (0, 1)]
    two_level(ax, [n for _, n in DS], y=-0.075)
    ax.set_xlim(-0.5, 5.5)
    ax.set_ylabel("yak QV, adjusted  (\u2191 better)")
    ax.grid(axis="y", color="#E5E7EB", lw=0.6, zorder=0)
    lo = min(r6(m, g)["qv"] for m in M3 for g in range(6))
    hi = max(r6(m, g)["qv"] for m in M3 for g in range(6))
    ax.set_ylim(lo - 3.5, hi + 3.5)
    title(ax, "c", "Base accuracy: +%.1f / +%.1f QV genome-wide over v0.6.1;\n"
                   "hifiasm still higher except blind chr1 Hap1" % tuple(dq))

    # ---- d: phasing error (two stacked rows sharing x)
    sub = gs[1, 0].subgridspec(2, 1, hspace=0.16)
    axs, axh = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    for axx, key, lab in ((axs, "sw", "Switch error (%)"), (axh, "ham", "Hamming error (%)")):
        grouped(axx, gl6, M3, lambda m, g: r6(m, g)[key], lambda v: ("%.2f" % v).lstrip("0"),
                fs=6.2)
        axx.set_ylabel(lab)
        axx.set_ylim(0, max(r6(m, g)[key] for m in M3 for g in range(6)) * 1.22)
        axx.axvline(1.5, color="#D1D5DB", lw=0.7); axx.axvline(3.5, color="#D1D5DB", lw=0.7)
    axs.set_xticklabels([])
    two_level(axh, [n for _, n in DS], y=-0.16)
    wins = all(r6("v070", g)[k] < min(r6("v061", g)[k], r6("hifi", g)[k])
               for g in range(6) for k in ("sw", "ham"))
    title(axs, "d", ("Phasing: v0.7.0 has the lowest switch and Hamming error\n"
                     "on every haplotype of every dataset  (\u2193 better)") if wins else
          "Phasing error: switch and Hamming (\u2193 better)")

    # ---- e: structural splits
    ax = fig.add_subplot(gs[1, 1])
    gl = ["Hap1", "Hap2", "Hap1", "Hap2"]
    grouped(ax, gl, M3, lambda m, g: R["wgs"][m][g % 2]["s10" if g < 2 else "s50"],
            lambda v: "%d" % v, fs=8)
    ax.axvline(1.5, color="#D1D5DB", lw=0.7)
    two_level(ax, ["blocks \u2265 10 kb", "blocks \u2265 50 kb"], y=-0.075)
    ax.set_ylabel("Splits against the T2T haplotype  (\u2193 better)")
    ax.set_ylim(0, max(R["wgs"]["hifi"][g][k] for g in (0, 1) for k in ("s10", "s50")) * 1.15)
    title(ax, "e", "Whole-genome structural integrity: longer contigs\n"
                   "without added large-scale misjoins")

    # ---- f: runtime vs memory
    ax = fig.add_subplot(gs[1, 2])
    pt = {m: (wgs[m]["wall_s"] / 3600.0, wgs[m]["peak_rss_gb"]) for m in M4}
    short = {"old": "CARINA v0.4-ext", "v061": "CARINA v0.6.1", "v070": "CARINA v0.7.0",
             "hifi": "hifiasm 0.25.0"}
    lab_off = {"old": (10, 0, "left"), "v061": (0, 20, "center"), "v070": (-8, -20, "left"),
               "hifi": (-10, 0, "right")}
    for m in M4:
        t, g = pt[m]
        ax.plot(t, g, "o", ms=13 if m == "v070" else 10, color=C[m], mec="white", mew=1, zorder=3)
        dx, dy, ha = lab_off[m]
        ax.annotate("%s\n%.2f h \u00b7 %.1f GB" % (short[m], t, g), (t, g), xytext=(dx, dy),
                    textcoords="offset points", ha=ha, va="center", fontsize=7.6,
                    color=C[m] if m != "old" else SOFT,
                    fontweight="bold" if m == "v070" else "normal")
    sp = pt["hifi"][0] / pt["v070"][0]
    dm = pt["hifi"][1] - pt["v070"][1]
    ax.annotate("%.2f\u00d7 faster and %.1f GB less\nmemory than hifiasm" % (sp, dm), pt["v070"],
                xytext=(-8, -46), textcoords="offset points", ha="left", va="center",
                fontsize=7.6, color=INK)
    ts = [p[0] for p in pt.values()]; ms = [p[1] for p in pt.values()]
    ax.set_xlim(min(ts) - 0.9, max(ts) + 0.7); ax.set_ylim(min(ms) - 8.5, max(ms) + 3)
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(5))
    ax.set_xlabel("Wall time (h)  (\u2190 better)"); ax.set_ylabel("Peak memory (GB)  (\u2193 better)")
    ax.grid(color="#E5E7EB", lw=0.6, zorder=0)
    title(ax, "f", "Whole-genome cost: v0.7.0 is the fastest run\nwith the lowest peak memory")

    # ---- header, shared legend, footer
    fig.text(0.05, 0.965, "CARINA v0.7.0 benchmarks", fontsize=15, fontweight="bold",
             ha="left", va="center")
    fig.text(0.05, 0.932, "Trio-phased HG002 assembly from PacBio HiFi reads, scored against "
             "the T2T HG002v1.1 parental haplotypes", fontsize=9.5, color=SOFT, ha="left",
             va="center")
    hs = [Patch(fc=C[m], label=NAME[m]) for m in ("v070", "v061", "old", "hifi")]
    hs += [Line2D([], [], color=C["v070"], marker="s", ls="none", ms=0, label=" "),
           Line2D([], [], color=INK, marker="s", ls="none", ms=0, label="a, b bars: contig N50"),
           Line2D([], [], color=INK, lw=1.3, label="NG50 (a)"),
           Line2D([], [], label="NGA50, alignment-broken (a, b)", **{k: v for k, v in dia.items() if k != "zorder"}),
           Line2D([], [], marker="D", ms=5.2, mfc="white", mec=SOFT, mew=1.4, ls="none",
                  label="QV of contigs \u2265 1 Mb (c)")]
    del hs[4]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.045, 0.918), ncol=8,
               frameon=False, fontsize=8, handlelength=1.3, handletextpad=0.5, columnspacing=1.5)
    fig.text(0.05, 0.014, "Split (e): neighbouring alignment blocks of one contig that land on another chromosome "
             "or strand, or whose reference and contig spacing differ by > 100 kb.", fontsize=7.6,
             color=SOFT, ha="left")
    fig.text(0.05, 0.036, "HG002 trio HiFi (%.1f Gb, %s reads) \u00b7 genome and chromosome runs on a "
             "32-thread x86_64 CPU \u00b7 hifiasm chromosome runs report N50 only \u00b7 zero tuning knobs"
             % (W["reads_gb"], format(W["reads_count"], ",")), fontsize=7.6, color=SOFT, ha="left")

    os.makedirs(a.outdir, exist_ok=True)
    png = os.path.join(a.outdir, "fig_v070_benchmarks.png")
    pdf = os.path.join(a.outdir, "fig_v070_benchmarks.pdf")
    fig.savefig(png, dpi=300, facecolor="white",
                metadata={"Title": "CARINA v0.7.0 Benchmarks", "Software": "CARINA"})
    fig.savefig(pdf, facecolor="white",
                metadata={"Title": "CARINA v0.7.0 Benchmarks", "Creator": "CARINA",
                          "Producer": "CARINA", "CreationDate": None})
    print(png); print(pdf)


if __name__ == "__main__":
    main()

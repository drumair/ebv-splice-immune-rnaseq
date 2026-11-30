#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 5 (revision) - Figure 3 regenerated from FULL-DEPTH alignments.

Changes relative to the original harmonized Sashimi figure:
  * every track is drawn from the current uncapped bam/<sample>.ebv_viral.bam (the former SLE-1 track was a 30M-pair pilot);
    the sequencing depth (STAR 'Number of input reads') is printed in each track label;
  * adds the libraries that the text cites for wild-type exon 1a/II and A73 7a-7b but that were not plotted
    (GSE175913 GSM5351083, GSE344578 MS032 = GSM9981656);
  * junction arcs with maximum overhang < 10 bp (below the Tier-1 criterion) are drawn dashed and labelled;
  * adds a LMP2 exon 8-9 panel (1,500-5,600 bp) for full-depth SLE-1 (GSM3019883).

Run from the pipeline working directory on hpcserver (where bam/ lives):
    python 06_fig3_fulldepth_sashimi.py            # writes phase5_results/Fig3_BART_A73_WT_Exon1a_Sashimi_fulldepth.png
"""
import os
import re
import sys
import subprocess
import collections

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Rectangle

OUT_DIR = "phase5_results"
os.makedirs(OUT_DIR, exist_ok=True)

RPMS1_EXONS = [(138352, 138480), (149581, 149712), (149923, 150077), (150237, 150348), (155267, 156737), (156846, 156928), (158625, 160531)]
ALT_FEATURES = [(146233, 146334, "WT Ex1a/II"), (158625, 158751, "A73 7a"), (159781, 160531, "A73 7b")]
BART_LO, BART_HI = 138000, 161000
LMP2_LO, LMP2_HI = 1500, 5600

BART_PANELS = [
    ("GSE110999_GSM3019887", "SLE-2 Memory B"),
    ("GSE110999_GSM3019891", "SLE-3 Memory B"),
    ("GSE110999_GSM3019883", "SLE-1 Memory B"),
    ("GSE118254_GSM3323708", "SLE.969 DN2 B"),
    ("GSE235658_GSM7507140", "vHC_2671 Pop2 plasmablasts"),
    ("GSE175913_GSM5351083", "HC DN B (WT 1a/II, 24 bp)"),
    ("GSE344578_GSM9981640", "MS019 PreRelapse CD19+ B"),
    ("GSE344578_GSM9981656", "MS032 Relapse CD19+ B (A73 7a-7b)"),
    ("GSE110999_GSM3019888", "SLE-2 Naive B (same-donor neg.)"),
]
LMP2_PANEL = ("GSE110999_GSM3019883", "SLE-1 Memory B - LMP2 exon 8-9 (full depth)")


def input_pairs(sample):
    p = "bam/%s.Log.final.out" % sample
    if os.path.exists(p):
        for l in open(p):
            if "Number of input reads" in l:
                return int(l.split("|")[1].strip())
    return None


def load_cov_and_junc(sample, lo, hi):
    """Coverage (strict reads: -F 260 -q 255, clip<10%, nM<=6) and junctions (SJ.out.tab + CIGAR N) in [lo, hi]."""
    bam = "bam/%s.ebv_viral.bam" % sample
    cov = collections.Counter()
    cig = collections.Counter()
    if not os.path.exists(bam):
        return cov, []
    out = subprocess.run(["samtools", "view", "-F", "260", "-q", "255", bam, "NC_007605.1:%d-%d" % (lo, hi)],
                         stdout=subprocess.PIPE, universal_newlines=True).stdout.splitlines()
    for l in out:
        f = l.split("\t")
        if len(f) < 10:
            continue
        nm = 0
        for t in f[11:]:
            if t.startswith("nM:i:"):
                nm = int(t[5:])
                break
        clip = sum(int(x) for x in re.findall(r"(\d+)S", f[5]))
        if clip / float(max(len(f[9]), 1)) >= 0.10 or nm > 6:
            continue
        pos = int(f[3])
        for n_s, op in re.findall(r"(\d+)([MDN=XSI])", f[5]):
            n = int(n_s)
            if op in "M=X":
                for i in range(pos, pos + n):
                    cov[i] += 1
                pos += n
            elif op == "D":
                pos += n
            elif op == "N":
                cig[(pos, pos + n - 1)] += 1
                pos += n
    juncs = {}
    sj = "bam/%s.SJ.out.tab" % sample
    if os.path.exists(sj):
        for l in open(sj):
            f = l.split("\t")
            if f[0] == "NC_007605.1" and int(f[1]) >= lo and int(f[2]) <= hi and int(f[6]) > 0:
                juncs[(int(f[1]), int(f[2]))] = (int(f[6]), int(f[8]))     # unique reads, max overhang
    for (s, e), n in cig.items():
        if (s, e) not in juncs and s >= lo and e <= hi:
            juncs[(s, e)] = (n, 0)
    return cov, sorted((s, e, n, ov) for (s, e), (n, ov) in juncs.items())


def draw_track(ax, label, cov, juncs, lo, hi, shade=None):
    xs = list(range(lo, hi + 1))
    ys = [cov[x] for x in xs]
    ymax = max(max(ys) if ys else 0, 15)
    if shade:
        ax.axvspan(shade[0], shade[1], color="#fff3cd", alpha=0.45, zorder=0)
    ax.fill_between(xs, ys, step="mid", color="#2b5c8f", zorder=2)
    ax.set_ylim(0, ymax * 1.35)
    ax.set_ylabel("Reads", fontsize=8)
    ax.text(lo + (hi - lo) * 0.006, ymax * 1.08, label, fontsize=8.0, fontweight="bold")
    mx = max([j[2] for j in juncs]) if juncs else 1
    for s, e, n, ov in juncs:
        h = ymax * (0.28 + 0.22 * (n / float(mx)))
        weak = (ov or 0) < 10
        ax.add_patch(Arc(((s + e) / 2.0, 0), e - s, 2 * h, theta1=0, theta2=180, lw=1.0 + 1.8 * (n / float(mx)),
                         color="#c0392b" if not weak else "#7f8c8d", ls="-" if not weak else "--", zorder=3))
        ax.text((s + e) / 2.0, h + ymax * 0.03, "%d%s" % (n, "" if not ov else " (%dbp)" % ov), ha="center", fontsize=6.6,
                color="#900c3f" if not weak else "#555555")


def draw_annotation(ax, lo, hi, which):
    if which == "bart":
        ax.axvspan(139724, 151554, color="#fff3cd", alpha=0.7)
        ax.text((139724 + 151554) / 2.0, 0.86, "B95-8 lab-strain deletion (139,724-151,554)", ha="center", fontsize=7.5, color="#856404")
        ax.plot([138352, 160531], [0.58, 0.58], color="#333333", lw=1.0, zorder=1)
        for s, e in RPMS1_EXONS:
            ax.add_patch(Rectangle((s, 0.46), e - s + 1, 0.24, color="#333333", zorder=2))
        ax.plot([146233, 160531], [0.20, 0.20], color="#b03a2e", lw=0.8, ls="--", zorder=1)
        for s, e, nm in ALT_FEATURES:
            col = "#d35400" if "WT" in nm else "#1f618d"
            ax.add_patch(Rectangle((s, 0.08), e - s + 1, 0.24, color=col, zorder=2))
            ax.text((s + e) / 2.0, -0.08, nm, ha="center", va="top", fontsize=6.5, color=col)
        ax.set_yticks([0.58, 0.20]); ax.set_yticklabels(["RPMS1", "A73 / WT"], fontsize=7.5)
        ax.set_ylim(-0.22, 1.05)
    else:
        lm = [(58, 272), (360, 458), (540, 788), (871, 951), (1026, 1196), (1280, 1495), (1574, 1682), (5408, 5856)]
        ax.plot([lo, hi], [0.5, 0.5], color="#333333", lw=1.0)
        for s, e in lm:
            if e >= lo and s <= hi:
                ax.add_patch(Rectangle((max(s, lo), 0.38), min(e, hi) - max(s, lo) + 1, 0.24, color="#333333"))
        ax.text((lo + hi) / 2.0, 0.85, "LMP2_Ex2_9 (exon 8: 1,574-1,682; exon 9: 5,408-5,856; junction 1,683-5,407)", ha="center", fontsize=7.2)
        ax.set_yticks([]); ax.set_ylim(0, 1.1)
    ax.set_xlim(lo, hi)
    ax.set_xlabel("Position on NC_007605.1 (bp)", fontsize=9)


def plot_figure(bart_tracks, lmp2_track, out_png):
    n = len(bart_tracks)
    fig = plt.figure(figsize=(12, 1.55 * n + 1.5 + 2.6))
    gs = fig.add_gridspec(n + 3, 1, height_ratios=[1.0] * n + [0.9, 0.15, 1.2], hspace=0.35)
    axes = []
    for i, (label, cov, juncs) in enumerate(bart_tracks):
        ax = fig.add_subplot(gs[i, 0], sharex=axes[0] if axes else None)
        draw_track(ax, label, cov, juncs, BART_LO, BART_HI, shade=(139724, 151554))
        if i < n - 1:
            plt.setp(ax.get_xticklabels(), visible=False)
        axes.append(ax)
    axa = fig.add_subplot(gs[n, 0], sharex=axes[0])
    draw_annotation(axa, BART_LO, BART_HI, "bart")
    axa.set_xlim(BART_LO, BART_HI)
    axl = fig.add_subplot(gs[n + 2, 0])
    label, cov, juncs = lmp2_track
    draw_track(axl, label, cov, juncs, LMP2_LO, LMP2_HI)
    axl.set_xlim(LMP2_LO, LMP2_HI)
    axl.set_xlabel("Position on NC_007605.1 (bp)", fontsize=9)
    fig.savefig(out_png, dpi=250, bbox_inches="tight")
    plt.close(fig)


def main():
    tracks = []
    for sample, label in BART_PANELS:
        if not os.path.exists("bam/%s.ebv_viral.bam" % sample):
            print("MISSING BAM:", sample)
            continue
        cov, juncs = load_cov_and_junc(sample, BART_LO, BART_HI)
        ip = input_pairs(sample)
        tag = "%s - %s (%s pairs, full depth)" % (sample, label, "%.1fM" % (ip / 1e6) if ip else "n/a")
        tracks.append((tag, cov, juncs))
    if not tracks:
        print("No BAMs found; run from the pipeline directory.")
        sys.exit(1)
    cov2, j2 = load_cov_and_junc(LMP2_PANEL[0], LMP2_LO, LMP2_HI)
    ip = input_pairs(LMP2_PANEL[0])
    lm = ("%s - %s (%s pairs)" % (LMP2_PANEL[0], LMP2_PANEL[1], "%.1fM" % (ip / 1e6) if ip else "n/a"), cov2, j2)
    out_png = os.path.join(OUT_DIR, "Fig3_BART_A73_WT_Exon1a_Sashimi_fulldepth.png")
    plot_figure(tracks, lm, out_png)
    print("Saved", out_png)


if __name__ == "__main__":
    main()

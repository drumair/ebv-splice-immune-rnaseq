#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 6 Scorer for NARGAB / GigaScience 6-Way Benchmark & Replicated Titration Curves.
Scores any aligned BAM (STAR competitive, VIRTUS sequential viral STAR, or BWA-MEM) +
optional SJ.out.tab on NC_007605.1 for both PAIRED and SINGLE-end libraries.

Outputs 1 tab-separated row with granular per-locus junction recovery, low-overhang
rescued splice reads (3 <= overhang < 8 bp), BART EIR (4.091 kb / 18.089 kb), and both
original Tier-1 and EIR/splice-refined Tier-1 calls.
"""
import sys
import os
import re
import collections
import subprocess

BART_EXONS = [
    (138352, 138480), (146233, 146334), (149581, 149712), (149923, 150077),
    (150237, 150348), (155267, 156737), (156846, 156928), (158625, 160531),
]
BART_EXON_KB = sum(e - s + 1 for s, e in BART_EXONS) / 1000.0          # 4.091 kb
BART_INTRON_KB = (160531 - 138352 + 1) / 1000.0 - BART_EXON_KB         # 18.089 kb

CANONICAL_EXONS_ALL = BART_EXONS + [
    (6629, 6795), (6956, 7128), (58, 272), (360, 458), (540, 788), (871, 951),
    (1026, 1196), (1280, 1495), (1574, 1682), (5408, 5856), (166040, 166458), (169294, 169448),
    (36098, 37744), (38287, 40269), (42047, 42663), (50134, 50170), (55190, 55361), (95654, 97654),
    (79950, 80293), (80382, 82962), (83020, 83421), (83500, 89482),
    (89838, 90053), (90138, 90242), (90367, 92897), (70455, 71833), (71940, 72000),
    (67611, 68825), (77142, 79865), (161356, 164742), (165046, 165711),
    (166540, 167028), (167702, 168507), (168584, 168670), (168749, 169056),
]

LMP2_JUNCS = {
    (273, 359), (459, 539), (789, 870), (952, 1025),
    (1197, 1279), (1496, 1573), (1683, 5407),
}
RPMS1_CORE_JUNCS = {
    (138481, 149580), (149713, 149922), (150078, 150236),
    (150349, 155266), (156738, 156845), (156929, 158624),
}
WT_EX1A_UP = (138481, 146232)
WT_EX1A_DN = (146335, 149580)
A73_7A7B = (158752, 159780)
LMP2_89 = (1683, 5407)

KNOWN_CANON_JUNCS = LMP2_JUNCS | RPMS1_CORE_JUNCS | {
    WT_EX1A_UP, WT_EX1A_DN, A73_7A7B,
    (11480, 11625), (35506, 35589), (35712, 36097), (35712, 42046),
    (35712, 55189), (50171, 55189), (55362, 95653),
    (90054, 90137), (90243, 90366), (71834, 71939),
    (168508, 168583), (168671, 168748),
}

HEADER = (
    "label\tmethod\tlayout\twall_sec\ttot_ebv_frags\tbart_exonic_frags\tbart_intronic_frags\t"
    "bart_EIR\twt_b958_del_frags\tspliced_frags\tcanon_juncs_any\tcanon_juncs_ovh10\t"
    "canon_junc_reads_all\tcanon_junc_reads_ovh10\twt_ex1a_up_reads\twt_ex1a_dn_reads\t"
    "a73_7a7b_reads\tlmp2_89_reads\tlmp2_all_reads\trpms1_core_reads\t"
    "low_ovh_3to7_reads\ttier1_orig\ttier1_refined"
)


def in_iv(p, ivs):
    for s, e in ivs:
        if s <= p <= e:
            return True
    return False


def parse_sam_lines(lines):
    ebv_q = collections.defaultdict(list)
    for line in lines:
        if not line or line.startswith("@"):
            continue
        f = line.split("\t")
        if len(f) < 11:
            continue
        qname, pos, cigar, seq = f[0], int(f[3]), f[5], f[9]
        nm = 0
        for t in f[11:]:
            if t.startswith("nM:i:") or t.startswith("NM:i:"):
                nm = int(t.split(":")[-1])
                break
        clip = sum(int(x) for x in re.findall(r"(\d+)S", cigar))
        if (clip / float(max(len(seq), 1)) < 0.10) and (nm <= 6):
            ebv_q[qname].append((pos, cigar))
    return ebv_q


def score_records(label, method, layout, wall_sec, sam_lines, sj_lines):
    ebv_q = parse_sam_lines(sam_lines)

    seen = set()
    tot_frags = 0
    bart_ex = 0
    bart_in = 0
    all_ex = 0
    ex_starts = set()
    spliced_frags = 0
    wt_del_frags = 0

    for _, mates in ebv_q.items():
        sig = tuple(sorted(mates))
        if sig in seen:
            continue
        seen.add(sig)
        tot_frags += 1
        ps = [p for p, _ in mates]
        is_bart_ex = any(in_iv(p, BART_EXONS) for p in ps)
        if is_bart_ex:
            bart_ex += 1
        elif any(138352 <= p <= 160531 for p in ps):
            bart_in += 1
        if any(in_iv(p, CANONICAL_EXONS_ALL) for p in ps):
            all_ex += 1
            ex_starts.add(min(ps))
        if any("N" in c for _, c in mates):
            spliced_frags += 1
        if any(139724 <= p <= 151554 for p in ps):
            wt_del_frags += 1

    bart_eir = (
        round(((bart_ex / BART_EXON_KB) / ((bart_in + 0.5) / BART_INTRON_KB)), 2)
        if (bart_ex + bart_in) > 0 else 0.0
    )

    cj_any = 0
    cj_ovh10 = 0
    cj_reads_all = 0
    cj_reads_ovh10 = 0
    wt_up = 0
    wt_dn = 0
    a73_r = 0
    lmp2_89_r = 0
    lmp2_all_r = 0
    rpms1_r = 0
    low_ovh_r = 0

    for sl in sj_lines:
        if not sl.startswith("NC_007605"):
            continue
        sc = sl.rstrip("\n").split("\t")
        if len(sc) < 9:
            continue
        js, je, ur, ovh = int(sc[1]), int(sc[2]), int(sc[6]), int(sc[8])
        if ur < 1:
            continue
        key = (js, je)
        if key in KNOWN_CANON_JUNCS:
            cj_any += 1
            cj_reads_all += ur
            if ovh >= 10:
                cj_ovh10 += 1
                cj_reads_ovh10 += ur
            if 3 <= ovh < 8:
                low_ovh_r += ur
            if key == WT_EX1A_UP:
                wt_up += ur
            elif key == WT_EX1A_DN:
                wt_dn += ur
            elif key == A73_7A7B:
                a73_r += ur
            elif key in LMP2_JUNCS:
                lmp2_all_r += ur
                if key == LMP2_89:
                    lmp2_89_r += ur
            elif key in RPMS1_CORE_JUNCS:
                rpms1_r += ur

    tier1_orig = int((tot_frags >= 3) and ((cj_ovh10 >= 1) or (all_ex >= 3 and len(ex_starts) >= 2)))
    tier1_ref = int((tot_frags >= 3) and ((cj_ovh10 >= 1) or (all_ex >= 3 and len(ex_starts) >= 2 and bart_eir >= 5.0)))

    return "%s\t%s\t%s\t%.1f\t%d\t%d\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d" % (
        label, method, layout, float(wall_sec), tot_frags, bart_ex, bart_in, bart_eir,
        wt_del_frags, spliced_frags, cj_any, cj_ovh10, cj_reads_all, cj_reads_ovh10,
        wt_up, wt_dn, a73_r, lmp2_89_r, lmp2_all_r, rpms1_r, low_ovh_r,
        tier1_orig, tier1_ref
    )


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == "--header":
        print(HEADER)
        return
    if len(sys.argv) < 7:
        sys.stderr.write("Usage: 06_score_nargab_benchmark.py <label> <method> <layout> <wall_sec> <bam_or_sam> <sj_tab_or_NONE>\n")
        sys.exit(2)
    label, method, layout, wall_sec, aln_path, sj_path = sys.argv[1:7]
    min_mapq = "20" if method == "BWA_MEM" else "255"

    if aln_path.endswith(".sam"):
        with open(aln_path, "r") as f:
            sam_lines = []
            mq_i = int(min_mapq)
            for l in f:
                if l.startswith("@") or not l.strip():
                    continue
                p = l.split("\t")
                if len(p) >= 11 and p[2] == "NC_007605.1" and (int(p[1]) & 2308) == 0 and int(p[4]) >= mq_i:
                    sam_lines.append(l)
    else:
        proc = subprocess.run(
            ["samtools", "view", "-F", "2308", "-q", min_mapq, aln_path, "NC_007605.1"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True
        )
        sam_lines = proc.stdout.splitlines()

    sj_lines = []
    if sj_path != "NONE" and os.path.exists(sj_path):
        with open(sj_path, "r") as sf:
            sj_lines = sf.read().splitlines()

    print(score_records(label, method, layout, wall_sec, sam_lines, sj_lines))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Score a single aligned BAM (STAR or BWA-MEM) + optional SJ.out.tab on NC_007605.1
using the exact uniform Tier-1 calling rule and return 1 tab-separated metric row.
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
CANONICAL_EXONS_ALL = BART_EXONS + [
    (6629, 6795), (6956, 7128), (58, 272), (360, 458), (540, 788), (871, 951),
    (1026, 1196), (1280, 1495), (1574, 1682), (5408, 5856), (166040, 166458), (169294, 169448),
    (36098, 37744), (38287, 40269), (42047, 42663), (50134, 50170), (55190, 55361), (95654, 97654),
    (79950, 80293), (80382, 82962), (83020, 83421), (83500, 89482),
    (89838, 90053), (90138, 90242), (90367, 92897), (70455, 71833), (71940, 72000),
    (67611, 68825), (77142, 79865), (161356, 164742), (165046, 165711),
    (166540, 167028), (167702, 168507), (168584, 168670), (168749, 169056),
]
KNOWN_CANON_JUNCS = {
    (138481, 149580), (138481, 146232), (146335, 149580),
    (149713, 149922), (150078, 150236), (150349, 155266),
    (156738, 156845), (156929, 158624), (158752, 159780),
    (273, 359), (459, 539), (789, 870), (952, 1025),
    (1197, 1279), (1496, 1573), (1683, 5407),
    (11480, 11625), (35506, 35589), (35712, 36097), (35712, 42046),
    (35712, 55189), (50171, 55189), (55362, 95653),
    (90054, 90137), (90243, 90366), (71834, 71939),
    (168508, 168583), (168671, 168748),
}

def in_iv(p, ivs):
    for s, e in ivs:
        if s <= p <= e: return True
    return False

def main():
    label, method, bam_path, sj_path = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    min_mapq = "20" if method == "BWA_MEM" else "255"
    proc = subprocess.run(["samtools", "view", "-F", "2308", "-q", min_mapq, bam_path, "NC_007605.1"],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    ebv_q = collections.defaultdict(list)
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 11: continue
        qname, pos, cigar, seq = f[0], int(f[3]), f[5], f[9]
        nm = 0
        for t in f[11:]:
            if t.startswith("nM:i:") or t.startswith("NM:i:"):
                nm = int(t.split(":")[-1]); break
        clip = sum(int(x) for x in re.findall(r"(\d+)S", cigar))
        if (clip / float(max(len(seq), 1)) < 0.10) and (nm <= 6):
            ebv_q[qname].append((pos, cigar))

    seen = set()
    tot_frags = 0
    bart_ex = 0
    all_ex = 0
    ex_starts = set()
    spliced_frags = 0
    wt_del_frags = 0
    for qname, mates in ebv_q.items():
        sig = tuple(sorted(mates))
        if sig in seen: continue
        seen.add(sig)
        tot_frags += 1
        ps = [p for p, _ in mates]
        if any(in_iv(p, BART_EXONS) for p in ps): bart_ex += 1
        if any(in_iv(p, CANONICAL_EXONS_ALL) for p in ps):
            all_ex += 1
            ex_starts.add(ps[0])
        if any("N" in c for _, c in mates): spliced_frags += 1
        if any(139724 <= p <= 151554 for p in ps): wt_del_frags += 1

    canon_junc = 0
    canon_junc_reads = 0
    wt_ex1a_reads = 0
    lmp2_junc_reads = 0
    if sj_path != "NONE" and os.path.exists(sj_path):
        with open(sj_path, "r") as sf:
            for sl in sf:
                if not sl.startswith("NC_007605"): continue
                sc = sl.rstrip("\n").split("\t")
                if len(sc) < 9: continue
                js, je, ur = int(sc[1]), int(sc[2]), int(sc[6])
                if ur >= 1 and (js, je) in KNOWN_CANON_JUNCS:
                    canon_junc += 1
                    canon_junc_reads += ur
                    if (js, je) in ((138481, 146232), (146335, 149580)): wt_ex1a_reads += ur
                    if je <= 5500: lmp2_junc_reads += ur

    tier1 = int((tot_frags >= 3) and ((canon_junc >= 1) or (all_ex >= 3 and len(ex_starts) >= 2)))
    print("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d" % (
        label, method, tot_frags, bart_ex, wt_del_frags, spliced_frags,
        canon_junc, canon_junc_reads, wt_ex1a_reads, lmp2_junc_reads, tier1
    ))

if __name__ == "__main__":
    main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 4 Module 1: Complete STAR QC Audit (incl. GSE133028 5.4% root cause),
Uniform Tier-1 Calling, Strand Specificity, BART Exon-to-Intron Density Ratio (EIR),
Ribo-Depleted EBER1/2 Audit, BJAB 3-Read Inspection, GSE94897 Bleed Audit,
and GSE118254 HCMV Exact Coordinate Boundary Profiling across all 514 BAMs.
Compatible with Python 3.8+ on hpcserver.
"""
import os
import re
import glob
import collections
import subprocess
import pandas as pd

OUT_DIR = "phase4_results"
os.makedirs(OUT_DIR, exist_ok=True)

# Annotated EBV exons from NC_007605_curated_spliceosome.gtf (for uniform Tier-1 exonic check)
BART_EXONS = [
    (138352, 138480), (146233, 146334), (149581, 149712), (149923, 150077),
    (150237, 150348), (155267, 156737), (156846, 156928), (158625, 160531),
]
BART_EXON_KB = sum(e - s + 1 for s, e in BART_EXONS) / 1000.0   # ~4.406 kb
BART_INTRON_KB = (160531 - 138352 + 1) / 1000.0 - BART_EXON_KB  # ~17.774 kb

CANONICAL_EXONS_ALL = BART_EXONS + [
    (6629, 6795), (6956, 7128),                                  # EBER1/2
    (58, 272), (360, 458), (540, 788), (871, 951),               # LMP2
    (1026, 1196), (1280, 1495), (1574, 1682), (5408, 5856),
    (166040, 166458), (169294, 169448),                          # LMP2A/B Ex1
    (36098, 37744), (38287, 40269), (42047, 42663),              # EBNA2, BHLF1, BHRF1
    (50134, 50170), (55190, 55361), (95654, 97654),              # EBNA1
    (79950, 80293), (80382, 82962), (83020, 83421), (83500, 89482), # EBNA3A/B/C
    (89838, 90053), (90138, 90242), (90367, 92897),              # BZLF1/BRLF1
    (70455, 71833), (71940, 72000), (67611, 68825),              # SM, BMRF1
    (77142, 79865), (161356, 164742), (165046, 165711),          # BLLF1, BALF2, BARF1
    (166540, 167028), (167702, 168507), (168584, 168670), (168749, 169056), # BNLF2a/b, LMP1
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

def in_intervals(pos, intervals):
    for s, e in intervals:
        if s <= pos <= e:
            return True
    return False

def parse_full_star_log(log_path):
    rec = {
        "input_reads": 0, "avg_input_len": 0.0,
        "uniq_mapped_reads": 0, "uniq_mapped_pct": 0.0,
        "multi_mapped_pct": 0.0, "too_many_loci_pct": 0.0,
        "unmapped_mismatches_pct": 0.0, "unmapped_too_short_pct": 0.0,
        "unmapped_other_pct": 0.0,
    }
    if not os.path.exists(log_path):
        return rec
    with open(log_path, "r", errors="replace") as f:
        for line in f:
            if "|" not in line:
                continue
            k, v = [x.strip() for x in line.split("|", 1)]
            v_num = v.replace("%", "")
            try:
                if k == "Number of input reads": rec["input_reads"] = int(v_num)
                elif k == "Average input read length": rec["avg_input_len"] = float(v_num)
                elif k == "Uniquely mapped reads number": rec["uniq_mapped_reads"] = int(v_num)
                elif k == "Uniquely mapped reads %": rec["uniq_mapped_pct"] = float(v_num)
                elif k == "% of reads mapped to multiple loci": rec["multi_mapped_pct"] = float(v_num)
                elif k == "% of reads mapped to too many loci": rec["too_many_loci_pct"] = float(v_num)
                elif k == "% of reads unmapped: too many mismatches": rec["unmapped_mismatches_pct"] = float(v_num)
                elif k == "% of reads unmapped: too short": rec["unmapped_too_short_pct"] = float(v_num)
                elif k == "% of reads unmapped: other": rec["unmapped_other_pct"] = float(v_num)
            except Exception:
                pass
    return rec

def main():
    meta_path = "hpc_phase2/master_metadata_514.tsv"
    if not os.path.exists(meta_path):
        meta_path = os.path.join(os.path.dirname(__file__), "master_metadata_514.tsv")
    meta = pd.read_csv(meta_path, sep="\t")
    print("Loaded metadata:", len(meta))

    qc_rows = []
    auth_rows = []
    bjab_reads = []
    gse94897_starts = {}
    hcmv_bins = collections.Counter()
    hcmv_samples_detail = collections.defaultdict(list)

    for sample in meta["sample"].tolist():
        log_rec = parse_full_star_log("bam/%s.Log.final.out" % sample)
        log_rec["sample"] = sample
        qc_rows.append(log_rec)

        bam = "bam/%s.ebv_viral.bam" % sample
        if not os.path.exists(bam):
            continue

        proc = subprocess.run(["samtools", "view", "-F", "260", "-q", "255", bam],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

        ebv_qnames = collections.defaultdict(list)
        for line in proc.stdout.splitlines():
            f = line.split("\t")
            if len(f) < 11:
                continue
            qname, flag, rname, pos, cigar, seq = f[0], int(f[1]), f[2], int(f[3]), f[5], f[9]
            nm = 0
            for tag in f[11:]:
                if tag.startswith("nM:i:") or tag.startswith("NM:i:"):
                    nm = int(tag.split(":")[-1]); break
            clip_len = sum(int(x) for x in re.findall(r"(\d+)S", cigar))
            rlen = max(len(seq), 1)
            if (clip_len / float(rlen) >= 0.10) or (nm > 6):
                continue

            if rname == "NC_007605.1":
                ebv_qnames[qname].append((pos, cigar, flag, nm, seq))
            elif rname == "NC_006273.2" and sample in ("GSE118254_GSM3323667", "GSE118254_GSM3323680", "GSE118254_GSM3323697"):
                hcmv_bins[(pos // 500) * 500] += 1
                if len(hcmv_samples_detail[sample]) < 15:
                    hcmv_samples_detail[sample].append((pos, flag, cigar, seq))

        # Deduplicate EBV strict fragments
        seen_sigs = set()
        ebv_dedup = 0
        bart_exonic = 0
        bart_intronic = 0
        all_exonic = 0
        exonic_starts = set()
        eber1_frags = 0
        eber2_frags = 0
        bart_r1_fwd = 0
        bart_r1_rev = 0
        win_20kb = collections.Counter()
        starts_94897 = set()

        for qname, mates in ebv_qnames.items():
            sig = tuple(sorted((p, c) for p, c, _, _, _ in mates))
            if sig in seen_sigs:
                continue
            seen_sigs.add(sig)
            ebv_dedup += 1

            if sample == "BJAB_SRR33308751":
                for p, c, flg, nm_v, sq in mates:
                    bjab_reads.append("%s\tflag=%d\tpos=%d\tcigar=%s\tnM=%d\tseq=%s" % (qname, flg, p, c, nm_v, sq))
            if sample.startswith("GSE94897_"):
                for p, _, _, _, _ in mates:
                    starts_94897.add(p)

            positions = [p for p, _, _, _, _ in mates]
            win_20kb[positions[0] // 20000] += 1

            is_bart_ex = any(in_intervals(p, BART_EXONS) for p in positions)
            is_bart_in = (not is_bart_ex) and any(138352 <= p <= 160531 for p in positions)
            is_any_ex = any(in_intervals(p, CANONICAL_EXONS_ALL) for p in positions)
            if is_bart_ex:
                bart_exonic += 1
            elif is_bart_in:
                bart_intronic += 1
            if is_any_ex:
                all_exonic += 1
                exonic_starts.add(positions[0])
            if any(6629 <= p <= 6795 for p in positions):
                eber1_frags += 1
            if any(6956 <= p <= 7128 for p in positions):
                eber2_frags += 1

            # Strand audit for BART locus using R1 (or SE) orientation
            if is_bart_ex or is_bart_in:
                for p, _, flg, _, _ in mates:
                    if (flg & 1) == 0 or (flg & 64):  # SE or Read 1
                        if flg & 16:
                            bart_r1_rev += 1
                        else:
                            bart_r1_fwd += 1
                        break

        if sample.startswith("GSE94897_"):
            gse94897_starts[sample] = starts_94897

        # Canonical splice junctions with >=10 bp overhang from SJ.out.tab
        sj_path = "bam/%s.SJ.out.tab" % sample
        canon_sj_ovh10 = 0
        canon_sj_any = 0
        if os.path.exists(sj_path):
            with open(sj_path, "r", errors="replace") as sf:
                for sl in sf:
                    if not sl.startswith("NC_007605"):
                        continue
                    sc = sl.rstrip("\n").split("\t")
                    if len(sc) < 9:
                        continue
                    js, je, unq_r, max_ovh = int(sc[1]), int(sc[2]), int(sc[6]), int(sc[8])
                    if unq_r >= 1 and (js, je) in KNOWN_CANON_JUNCS:
                        canon_sj_any += 1
                        if max_ovh >= 10:
                            canon_sj_ovh10 += 1

        # Uniform Tier-1 Positive Call Rule (applied identically across all 514 samples incl. BJAB!)
        tier1_pos = (ebv_dedup >= 3) and ((canon_sj_ovh10 >= 1) or (all_exonic >= 3 and len(exonic_starts) >= 2))
        bart_eir = round(((bart_exonic / BART_EXON_KB) / ((bart_intronic + 0.5) / BART_INTRON_KB)), 2) if (bart_exonic + bart_intronic) > 0 else 0.0
        top20kb_frac = round(max(win_20kb.values()) / float(ebv_dedup), 3) if ebv_dedup > 0 else 0.0

        auth_rows.append({
            "sample": sample,
            "uniq_mapped_reads": log_rec["uniq_mapped_reads"],
            "uniq_mapped_pct": log_rec["uniq_mapped_pct"],
            "ebv_dedup_frags": ebv_dedup,
            "ebv_per_10M_uniq": round(ebv_dedup * 1e7 / float(max(log_rec["uniq_mapped_reads"], 1)), 3),
            "tier1_uniform_pos": tier1_pos,
            "all_exonic_frags": all_exonic,
            "distinct_exonic_starts": len(exonic_starts),
            "bart_exonic_frags": bart_exonic,
            "bart_intronic_frags": bart_intronic,
            "bart_EIR": bart_eir,
            "top20kb_window_frac": top20kb_frac,
            "canon_sj_any": canon_sj_any,
            "canon_sj_ovh10": canon_sj_ovh10,
            "bart_r1_fwd": bart_r1_fwd,
            "bart_r1_rev": bart_r1_rev,
            "eber1_frags": eber1_frags,
            "eber2_frags": eber2_frags,
        })

    df_qc = pd.merge(meta[["sample", "gse", "disease", "tissue", "subset_fine", "subset_broad"]], pd.DataFrame(qc_rows), on="sample")
    df_qc.to_csv(os.path.join(OUT_DIR, "01a_star_qc_all_514.tsv"), sep="\t", index=False)

    qc_grp = df_qc.groupby("gse").agg(
        n=("sample", "count"),
        med_input_M=("input_reads", lambda x: round(x.median() / 1e6, 2)),
        med_len=("avg_input_len", "median"),
        med_uniq_pct=("uniq_mapped_pct", "median"),
        med_multi_pct=("multi_mapped_pct", "median"),
        med_toomany_pct=("too_many_loci_pct", "median"),
        med_unmap_mm_pct=("unmapped_mismatches_pct", "median"),
        med_unmap_short_pct=("unmapped_too_short_pct", "median"),
        med_unmap_other_pct=("unmapped_other_pct", "median"),
    ).reset_index()
    qc_grp.to_csv(os.path.join(OUT_DIR, "01b_cohort_qc_summary.tsv"), sep="\t", index=False)
    print("\n=== COHORT STAR QC SUMMARY (LOOK AT GSE133028!) ===")
    print(qc_grp.to_string(index=False))

    df_auth = pd.merge(meta[["sample", "gse", "disease", "donor_id", "tissue", "subset_fine", "subset_broad"]], pd.DataFrame(auth_rows), on="sample")
    df_auth.to_csv(os.path.join(OUT_DIR, "01c_uniform_tier1_strand_eir_eber.tsv"), sep="\t", index=False)

    # Save BJAB + GSE94897 bleed check
    with open(os.path.join(OUT_DIR, "01d_bjab_and_gse94897_bleed.txt"), "w") as outf:
        outf.write("=== BJAB_SRR33308751 EXACT EBV READS ===\n")
        for r in bjab_reads:
            outf.write(r + "\n")
        outf.write("\n=== GSE94897 PAIRWISE START OVERLAP (BLEED CHECK) ===\n")
        s94 = sorted(gse94897_starts.keys())
        for i in range(len(s94)):
            for j in range(i + 1, len(s94)):
                a, b = gse94897_starts[s94[i]], gse94897_starts[s94[j]]
                if a or b:
                    sh = len(a & b)
                    jac = sh / float(max(len(a | b), 1))
                    outf.write("%s (%d starts) vs %s (%d starts): shared=%d, jaccard=%.4f\n" % (s94[i], len(a), s94[j], len(b), sh, jac))

    # Save HCMV exact coordinate histogram
    with open(os.path.join(OUT_DIR, "01e_hcmv_gse118254_profile.txt"), "w") as outf:
        outf.write("=== GSE118254 HCMV 500-bp COORDINATE HISTOGRAM (NC_006273.2) ===\n")
        for bpos, cnt in sorted(hcmv_bins.items()):
            outf.write("%d-%d\t%d\n" % (bpos, bpos + 499, cnt))
        outf.write("\n=== SAMPLE HCMV READS (TOP 3 LIBRARIES) ===\n")
        for smp, rlist in sorted(hcmv_samples_detail.items()):
            outf.write("\n[%s]\n" % smp)
            for p, flg, cg, sq in rlist:
                outf.write("pos=%d flag=%d cigar=%s seq=%s\n" % (p, flg, cg, sq))

    print("\nSaved Module 1 outputs to phase4_results/")

if __name__ == "__main__":
    main()

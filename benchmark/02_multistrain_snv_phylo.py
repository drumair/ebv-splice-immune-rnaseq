#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 4 Module 2: Multi-Strain EBV Genotyping & Distance Matrix
Aligns strict EBV reads from primary clinical positive samples + GM12878/SavI/MutuI controls
directly against 7 complete EBV reference genomes (B95-8, Raji, Akata, Mutu, AG876 Type 2, GD1,
NC_007605.1) using BWA-MEM to compute mapped %, mismatch rate (NM/kb), and fixed homozygous SNV
differences against every reference strain.
"""
import os
import re
import glob
import collections
import subprocess
import pandas as pd

OUT_DIR = "phase4_results"
os.makedirs(OUT_DIR, exist_ok=True)
BWA = "/opt/apps/bwa-0.7.17/bwa"
if not os.path.exists(BWA):
    BWA = "bwa"

TARGET_SAMPLES = [
    "GSE110999_GSM3019887",  # SLE-2
    "GSE110999_GSM3019883",  # SLE-1 (uncapped)
    "GSE110999_GSM3019891",  # SLE-3
    "GSE118254_GSM3323708",  # SLE.969 DN2
    "GSE175913_GSM5351083",  # HC DN (WT Ex1a)
    "GSE235658_GSM7507140",  # vHC Pop2
    "GSE344578_GSM9981640",  # MS019 PreRelapse
    "GSE344578_GSM9981656",  # MS032 Relapse
    "GSE344578_GSM9981711",  # MS071 Remission
    "GSE99006_GSM2629901",   # RA4 CCP+
    "GSE99006_GSM2629905",   # RA4 CCP-
    "GSE94897_GSM2491495",   # RA_118 Synovial FcRL4-
    "LCL_SRR22950336",       # GM12878 B95-8 Control
    "Control_LatI_SavI_GSM3258272",
    "Control_LatI_MutuI_GSM3258270",
]

def load_fasta_seq(fa_path):
    seq = []
    with open(fa_path, "r") as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)

def main():
    ref_dir = os.path.join(os.path.dirname(__file__), "refs")
    strain_fas = sorted(glob.glob(os.path.join(ref_dir, "*_*.fa")))
    strain_fas = [p for p in strain_fas if "vector" not in os.path.basename(p).lower()]
    print("Found %d EBV reference strains:" % len(strain_fas))
    strain_seqs = {}
    for sf in strain_fas:
        sname = os.path.basename(sf).replace(".fa", "")
        strain_seqs[sname] = load_fasta_seq(sf)
        if not os.path.exists(sf + ".bwt"):
            subprocess.run([BWA, "index", sf], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        print("  Indexed:", sname, len(strain_seqs[sname]), "bp")

    tmp_dir = "tmp_phase4_phylo"
    os.makedirs(tmp_dir, exist_ok=True)
    summary_rows = []
    snv_detail_rows = []

    for sample in TARGET_SAMPLES:
        bam = "bam/%s.ebv_viral.bam" % sample
        if not os.path.exists(bam):
            continue
        # Extract strict NC_007605.1 reads (cap controls at 2000 reads for speed)
        proc = subprocess.run(["samtools", "view", "-F", "260", "-q", "255", bam, "NC_007605.1"],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        fq_path = os.path.join(tmp_dir, "%s.fa" % sample)
        n_ext = 0
        max_reads = 2500 if ("LCL_" in sample or "Control_" in sample) else 50000
        seen_r = set()
        with open(fq_path, "w") as outf:
            for line in proc.stdout.splitlines():
                f = line.split("\t")
                if len(f) < 11: continue
                qname, flag, pos, cigar, seq = f[0], int(f[1]), int(f[3]), f[5], f[9]
                clip_len = sum(int(x) for x in re.findall(r"(\d+)S", cigar))
                if clip_len / float(max(len(seq), 1)) >= 0.10:
                    continue
                sig = (pos, cigar, flag & 192)
                if sig in seen_r:
                    continue
                seen_r.add(sig)
                n_ext += 1
                outf.write(">r%d\n%s\n" % (n_ext, seq))
                if n_ext >= max_reads:
                    break
        if n_ext == 0:
            continue

        for sf in strain_fas:
            sname = os.path.basename(sf).replace(".fa", "")
            rseq = strain_seqs[sname]
            p_bwa = subprocess.run([BWA, "mem", "-t", "4", sf, fq_path],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            mapped_reads = 0
            tot_aligned_bp = 0
            tot_nm = 0
            pileup = collections.defaultdict(collections.Counter)

            for sline in p_bwa.stdout.splitlines():
                if sline.startswith("@"):
                    continue
                cols = sline.split("\t")
                if len(cols) < 11: continue
                flg = int(cols[1])
                if flg & 2308:  # unmapped, secondary, supplementary
                    continue
                pos = int(cols[3]) - 1
                cigar = cols[5]
                seq = cols[9].upper()
                mapped_reads += 1
                nm = 0
                for tag in cols[11:]:
                    if tag.startswith("NM:i:"):
                        nm = int(tag[5:]); break
                tot_nm += nm

                # Pileup aligned match bases for fixed homozygous SNV count
                r_i = pos
                q_i = 0
                for l_s, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                    ln = int(l_s)
                    if op in ("M", "=", "X"):
                        tot_aligned_bp += ln
                        for k in range(ln):
                            if 0 <= r_i + k < len(rseq) and q_i + k < len(seq):
                                pileup[r_i + k][seq[q_i + k]] += 1
                        r_i += ln; q_i += ln
                    elif op in ("I", "S"):
                        q_i += ln
                    elif op in ("D", "N"):
                        r_i += ln

            fixed_snvs_d3 = 0
            covered_d3 = 0
            for p0, cnts in pileup.items():
                dp = sum(cnts.values())
                if dp >= 3:
                    covered_d3 += 1
                    maj_b, maj_c = cnts.most_common(1)[0]
                    ref_b = rseq[p0]
                    if maj_b != ref_b and (maj_c / float(dp) >= 0.90) and maj_b in "ACGT" and ref_b in "ACGT":
                        fixed_snvs_d3 += 1
                        if sample in ("GSE110999_GSM3019887", "GSE110999_GSM3019883", "GSE94897_GSM2491495", "GSE344578_GSM9981640"):
                            snv_detail_rows.append({
                                "sample": sample, "strain": sname, "pos_1based": p0 + 1,
                                "ref_base": ref_b, "alt_base": maj_b, "alt_count": maj_c, "depth": dp
                            })

            summary_rows.append({
                "sample": sample, "strain": sname, "input_ebv_reads": n_ext,
                "mapped_reads": mapped_reads,
                "mapped_pct": round(100.0 * mapped_reads / float(n_ext), 2),
                "aligned_bp": tot_aligned_bp,
                "nm_per_kb": round(1000.0 * tot_nm / float(max(tot_aligned_bp, 1)), 3),
                "covered_sites_d3": covered_d3,
                "fixed_homozygous_snvs_d3": fixed_snvs_d3,
                "fixed_snvs_per_kb_d3": round(1000.0 * fixed_snvs_d3 / float(max(covered_d3, 1)), 2),
            })

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(OUT_DIR, "02a_multistrain_distance_matrix.tsv"), sep="\t", index=False)
    pd.DataFrame(snv_detail_rows).to_csv(os.path.join(OUT_DIR, "02b_multistrain_fixed_snvs.tsv"), sep="\t", index=False)

    # Print pivot table of fixed_homozygous_snvs_d3 and nm_per_kb across all 7 strains
    piv_nm = df_sum.pivot(index="sample", columns="strain", values="nm_per_kb")
    piv_snv = df_sum.pivot(index="sample", columns="strain", values="fixed_homozygous_snvs_d3")
    print("\n=== MULTI-STRAIN MISMATCH RATE (NM per kb) ===")
    print(piv_nm.to_string())
    print("\n=== MULTI-STRAIN FIXED HOMOZYGOUS SNV DIFFERENCES (depth >= 3, AF >= 90%) ===")
    print(piv_snv.to_string())

    # Cleanup temp
    import shutil
    shutil.rmtree(tmp_dir, ignore_errors=True)

if __name__ == "__main__":
    main()

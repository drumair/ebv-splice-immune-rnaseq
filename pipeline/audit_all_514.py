#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Unified 514-Sample Viral, Isoform, Decoy, HCMV-Vector, Host-Coupling & TRUST4 BCR Audit
Compatible with Python 3.8+ on hpcserver.niih.org.in
"""
import os
import re
import glob
import math
import collections
import subprocess
import pandas as pd

try:
    from scipy.stats import fisher_exact, wilcoxon, mannwhitneyu
    HAS_SCIPY = True
except Exception:
    HAS_SCIPY = False

OUT_DIR = "phase2_3_results"
os.makedirs(OUT_DIR, exist_ok=True)

VIRUS_CONTIGS = {
    "NC_007605.1": "EBV",
    "NC_001806.2": "HSV1",
    "NC_001798.2": "HSV2",
    "NC_001348.1": "VZV",
    "NC_006273.2": "HCMV",
    "NC_001664.4": "HHV6A",
    "NC_000898.1": "HHV6B",
    "NC_001716.2": "HHV7",
    "NC_009333.1": "KSHV",
    "NC_001422.1": "PhiX174",
}
DECOY_HERPES = ["HSV1", "HSV2", "VZV", "HCMV", "HHV6A", "HHV6B", "HHV7", "KSHV"]

BART_EXONS = [
    (138352, 138480, "BART_Ex1"),
    (146233, 146334, "BART_Ex1a_WT_only"),
    (149581, 149712, "BART_Ex2"),
    (149923, 150077, "BART_Ex3"),
    (150237, 150348, "BART_Ex4"),
    (155267, 156737, "BART_Ex5"),
    (156846, 156928, "BART_Ex6"),
    (158625, 160531, "BART_Ex7_A73"),
]

KNOWN_EBV_JUNCTIONS = {
    (138481, 149580): "RPMS1_Exon1_to_Exon2",
    (138481, 146232): "BART_WT_Exon1_to_CassetteExon1a (B95-8_deleted_WT_only)",
    (146335, 149580): "BART_WT_CassetteExon1a_to_Exon2 (B95-8_deleted_WT_only)",
    (149713, 149922): "RPMS1_Exon2_to_Exon3",
    (150078, 150236): "RPMS1_Exon3_to_Exon4",
    (150349, 155266): "RPMS1_Exon4_to_Exon5",
    (156738, 156845): "RPMS1_A73_Exon5_to_Exon6",
    (156929, 158624): "RPMS1_A73_Exon6_to_Exon7",
    (158752, 159780): "A73_Exon7a_to_Exon7b",
    (273, 359): "LMP2_Exon2_to_Exon3",
    (459, 539): "LMP2_Exon3_to_Exon4",
    (789, 870): "LMP2_Exon4_to_Exon5",
    (952, 1025): "LMP2_Exon5_to_Exon6",
    (1197, 1279): "LMP2_Exon6_to_Exon7",
    (1496, 1573): "LMP2_Exon7_to_Exon8",
    (1683, 5407): "LMP2_Exon8_to_Exon9",
    (11480, 11625): "Cp_EBNA_C1_to_C2",
    (35506, 35589): "EBNA_Y1_to_Y2",
    (35712, 36097): "EBNA2_Y2_to_YH",
    (35712, 42046): "BHRF1_Y2_to_BHRF1",
    (35712, 55189): "Cp_EBNA_Y2_to_U",
    (50171, 55189): "Qp_EBNA1_Q_to_U (Latency_I)",
    (55362, 95653): "EBNA1_U_to_K",
    (89652, 89734): "BZLF1_intron_alt",
    (90054, 90137): "BZLF1_Zta_Exon2_to_Exon3",
    (90243, 90366): "BZLF1_Zta_Exon1_to_Exon2",
    (71834, 71939): "BSLF2_BMLF1_SM_intron",
    (168508, 168583): "LMP1_Exon2_to_Exon3",
    (168671, 168748): "LMP1_Exon1_to_Exon2",
}

MODULES = {
    "Mod_EBNA2_APC_Younis2025": [
        "TBX21", "ZEB2", "ITGAX", "CD27", "CD80", "CD86", "CD40",
        "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1",
        "CIITA", "CD74", "ICAM1", "FAS"
    ],
    "Mod_DN2_Extrafollicular": [
        "TBX21", "ZEB2", "ITGAX", "FCRL5", "FCRL4", "FCRL3",
        "SOX5", "TLR7", "MYD88", "IRF5", "AICDA"
    ],
    "Mod_TypeI_IFN_ISG": [
        "ISG15", "IFI44L", "IFI44", "IFIT1", "IFIT3", "MX1",
        "OAS1", "OAS2", "OAS3", "RSAD2", "SIGLEC1", "EPSTI1",
        "LY6E", "STAT1", "IRF7", "USP18", "ZBP1"
    ],
    "Mod_LMP1_NFkB_Survival": [
        "TRAF1", "EBI3", "NFKBIA", "NFKB2", "RELB", "BIRC3",
        "BCL2A1", "CFLAR", "TNFAIP3", "CCL3", "CCL4", "CCL22",
        "IL10", "GPR183"
    ],
    "Mod_Plasmablast_ASC": [
        "PRDM1", "XBP1", "IRF4", "SDC1", "JCHAIN", "MZB1",
        "CD38", "MKI67", "TYMS"
    ],
}
EXTRA_GENES = ["CR2", "CXCR5", "IGHV4-34", "IGHV1-69", "IGHV3-23", "IGHG1", "IGHA1", "IGHM"]
ALL_TARGET_GENES = sorted({g for m in MODULES.values() for g in m} | set(EXTRA_GENES))

def classify_ebv_pos(pos):
    if 6629 <= pos <= 7128:
        return "EBER1_2"
    if 7315 <= pos <= 9312 or 12001 <= pos <= 35355 or 95950 <= pos <= 96660:
        return "Repeat_OriP_IR1_GlyAla"
    if 38000 <= pos <= 40600:
        return "BHLF1_IR2"
    if 138352 <= pos <= 160531:
        for s, e, _ in BART_EXONS:
            if s <= pos <= e:
                return "BART_Exonic"
        return "BART_Intronic"
    if pos >= 166011 or pos <= 5860:
        return "LMP1_BNLF2ab_LMP2"
    if 36098 <= pos <= 37999:
        return "EBNA2"
    if 50130 <= pos <= 50200 or 55185 <= pos <= 55370 or (95650 <= pos <= 97660 and not (95950 <= pos <= 96660)):
        return "EBNA1_Unique"
    if 79950 <= pos <= 89500:
        return "EBNA3ABC"
    if 89501 <= pos <= 93900:
        return "BZLF1_BRLF1_IE"
    return "Other_Lytic_Unique"

def annotate_junction(s, e):
    if (s, e) in KNOWN_EBV_JUNCTIONS:
        return KNOWN_EBV_JUNCTIONS[(s, e)]
    if 138352 <= s <= 160531 and 138352 <= e <= 160531:
        return "BART_Alt_or_Internal"
    if 11300 <= s <= 36100 and 11300 <= e <= 55400:
        return "Wp_Cp_EBNA_Repeat_Splice"
    return "Other_EBV_Junction"

def parse_star_log(log_path):
    inp, uniq_pct = 0, 0.0
    if not os.path.exists(log_path):
        return inp, uniq_pct
    with open(log_path, "r", errors="replace") as f:
        for line in f:
            if "Number of input reads" in line:
                try: inp = int(line.split("|")[1].strip())
                except Exception: pass
            elif "Uniquely mapped reads %" in line:
                try: uniq_pct = float(line.split("|")[1].strip().replace("%", ""))
                except Exception: pass
    return inp, uniq_pct

def load_gene_map():
    id_to_sym = {}
    for gi_path in ["ref/idx_host_ebv_v2/geneInfo.tab", "ref/idx_host_ebv/geneInfo.tab"]:
        if os.path.exists(gi_path):
            with open(gi_path, "r", errors="replace") as f:
                for line in f.read().splitlines()[1:]:
                    p = line.split("\t")
                    if len(p) >= 2 and p[0].startswith("ENSG"):
                        id_to_sym[p[0].strip()] = p[1].strip()
            if id_to_sym:
                return id_to_sym
    return id_to_sym

def main():
    meta_path = os.path.join(os.path.dirname(__file__), "master_metadata_514.tsv")
    meta = pd.read_csv(meta_path, sep="\t")
    print("Loaded master metadata:", len(meta))

    bams = sorted(glob.glob("bam/*.ebv_viral.bam"))
    print("Found viral BAMs:", len(bams))

    id_to_sym = load_gene_map()
    sample_rows = []
    junc_rows = []
    hcmv_ie_frags = 0
    hcmv_other_frags = 0

    for bam in bams:
        sample = os.path.basename(bam)[:-len(".ebv_viral.bam")]
        inp, uniq_pct = parse_star_log("bam/%s.Log.final.out" % sample)
        proc = subprocess.run(["samtools", "view", "-F", "260", "-q", "255", bam],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        contig_qnames = collections.defaultdict(lambda: collections.defaultdict(list))
        ebv_qname_mates = collections.defaultdict(list)
        hcmv_qname_pos = {}

        for line in proc.stdout.splitlines():
            f = line.split("\t")
            if len(f) < 11: continue
            qname, flag, rname, pos, cigar, seq = f[0], int(f[1]), f[2], int(f[3]), f[5], f[9]
            if rname not in VIRUS_CONTIGS: continue
            nm = 0
            for tag in f[11:]:
                if tag.startswith("nM:i:") or tag.startswith("NM:i:"):
                    nm = int(tag.split(":")[-1]); break
            clip_len = sum(int(x) for x in re.findall(r"(\d+)S", cigar))
            rlen = max(len(seq), 1)
            if (clip_len / float(rlen) < 0.10) and (nm <= 6):
                contig_qnames[rname][qname].append((pos, cigar))
                if rname == "NC_007605.1":
                    ebv_qname_mates[qname].append((pos, cigar, flag))
                elif rname == "NC_006273.2" and sample.startswith("GSE118254_"):
                    hcmv_qname_pos[qname] = pos

        for p_hc in hcmv_qname_pos.values():
            if 169000 <= p_hc <= 181000:
                hcmv_ie_frags += 1
            else:
                hcmv_other_frags += 1

        # Deduplicate EBV fragments (works for both PAIRED and SINGLE)
        seen_sigs = set()
        loc_cnt = collections.Counter()
        n_spliced = 0
        n_b958_wt = 0
        for qname, mates in ebv_qname_mates.items():
            sig = tuple(sorted((p, c) for p, c, _ in mates))
            if sig in seen_sigs: continue
            seen_sigs.add(sig)
            m_cls = [classify_ebv_pos(p) for p, _, _ in mates]
            f_cls = "BART_Exonic" if "BART_Exonic" in m_cls else ("EBER1_2" if "EBER1_2" in m_cls else m_cls[0])
            loc_cnt[f_cls] += 1
            if any("N" in c for _, c, _ in mates): n_spliced += 1
            if any(139724 <= p <= 151554 for p, _, _ in mates): n_b958_wt += 1

        ebv_dedup = len(seen_sigs)

        # Deduplicate decoys
        decoy_counts = {}
        for rname, vlabel in VIRUS_CONTIGS.items():
            if vlabel == "EBV": continue
            # Approximate dedup count
            decoy_counts[vlabel] = len({tuple(sorted(v)) for v in contig_qnames[rname].values()})

        # Parse SJ.out.tab
        sj_path = "bam/%s.SJ.out.tab" % sample
        n_known_junc = 0
        has_wt_junc = 0
        has_qp_junc = 0
        if os.path.exists(sj_path):
            with open(sj_path, "r", errors="replace") as sf:
                for sline in sf:
                    if not sline.startswith("NC_"): continue
                    sc = sline.rstrip("\n").split("\t")
                    if len(sc) < 9: continue
                    ctg, js, je, unq_r, max_ovh = sc[0], int(sc[1]), int(sc[2]), int(sc[6]), int(sc[8])
                    ann = annotate_junction(js, je) if ctg == "NC_007605.1" else "Decoy_Junction"
                    if ctg == "NC_007605.1" and unq_r >= 1:
                        if (js, je) in KNOWN_EBV_JUNCTIONS: n_known_junc += 1
                        if (js, je) in ((138481, 146232), (146335, 149580)): has_wt_junc = 1
                        if (js, je) == (50171, 55189): has_qp_junc = 1
                    junc_rows.append({
                        "sample": sample, "contig": ctg, "virus": VIRUS_CONTIGS.get(ctg, ctg),
                        "intron_start": js, "intron_end": je, "star_unique_reads": unq_r,
                        "max_overhang": max_ovh, "annotation": ann
                    })

        # Host module scores from ReadsPerGene.out.tab (excluding EBV_* rows from denominator!)
        rpg_path = "bam/%s.ReadsPerGene.out.tab" % sample
        mod_vals = {m: float("nan") for m in MODULES}
        gene_vals = {"log2CPM_" + g: float("nan") for g in EXTRA_GENES}
        if os.path.exists(rpg_path) and id_to_sym:
            tot = [0, 0, 0]
            sym_cnt = collections.defaultdict(lambda: [0, 0, 0])
            with open(rpg_path, "r", errors="replace") as rf:
                for rline in rf:
                    if rline.startswith("N_") or rline.startswith("EBV_"): continue
                    p = rline.rstrip("\n").split("\t")
                    if len(p) < 4: continue
                    c0, c1, c2 = int(p[1]), int(p[2]), int(p[3])
                    tot[0] += c0; tot[1] += c1; tot[2] += c2
                    sym = id_to_sym.get(p[0])
                    if sym in ALL_TARGET_GENES:
                        sym_cnt[sym][0] += c0; sym_cnt[sym][1] += c1; sym_cnt[sym][2] += c2
            u = max(tot[0], 1)
            col_i = 1 if (tot[1] / float(u) > 0.72 and tot[1] > tot[2] * 2) else (2 if (tot[2] / float(u) > 0.72 and tot[2] > tot[1] * 2) else 0)
            denom = max(tot[col_i], 1)
            cpm_map = {g: math.log2(sym_cnt[g][col_i] * 1e6 / float(denom) + 1.0) for g in ALL_TARGET_GENES}
            for mname, glist in MODULES.items():
                mod_vals[mname] = round(sum(cpm_map[g] for g in glist) / float(len(glist)), 4)
            for g in EXTRA_GENES:
                gene_vals["log2CPM_" + g] = round(cpm_map[g], 4)

        # TRUST4 BCR check (if available)
        t4_path = "trust4/%s_report.tsv" % sample
        t4_bcr_clones, t4_ighv434_reads, t4_top_frac = 0, 0, 0.0
        if os.path.exists(t4_path):
            tot_bcr = 0
            max_cnt = 0
            with open(t4_path, "r", errors="replace") as tf:
                for tline in tf:
                    if tline.startswith("#"): continue
                    tp = tline.rstrip("\n").split("\t")
                    if len(tp) < 8: continue
                    vgene = tp[4]
                    if not vgene.startswith("IGH"): continue
                    cnt = int(float(tp[0]))
                    t4_bcr_clones += 1
                    tot_bcr += cnt
                    if cnt > max_cnt: max_cnt = cnt
                    if "IGHV4-34" in vgene: t4_ighv434_reads += cnt
            if tot_bcr > 0:
                t4_top_frac = round(max_cnt / float(tot_bcr), 4)

        bart_tot = loc_cnt["BART_Exonic"] + loc_cnt["BART_Intronic"]
        row = {
            "sample": sample, "input_reads": inp, "uniq_map_pct": uniq_pct,
            "EBV_dedup_frags": ebv_dedup,
            "EBV_per_10M": round(ebv_dedup * 1e7 / float(inp), 3) if inp > 0 else 0.0,
            "BART_Exonic_frags": loc_cnt["BART_Exonic"],
            "BART_total_frags": bart_tot,
            "B958_WT_zone_frags": n_b958_wt,
            "EBNA1_Unique_frags": loc_cnt["EBNA1_Unique"],
            "EBNA2_frags": loc_cnt["EBNA2"],
            "EBNA3ABC_frags": loc_cnt["EBNA3ABC"],
            "LMP1_BNLF2ab_LMP2_frags": loc_cnt["LMP1_BNLF2ab_LMP2"],
            "BZLF1_BRLF1_frags": loc_cnt["BZLF1_BRLF1_IE"],
            "Other_Lytic_Unique_frags": loc_cnt["Other_Lytic_Unique"],
            "spliced_frags_cigar": n_spliced,
            "exact_known_EBV_junctions": n_known_junc,
            "has_B958_WT_junction": has_wt_junc,
            "has_Qp_LatencyI_junction": has_qp_junc,
            "sum_7_nonCMV_decoys": sum(decoy_counts[d] for d in DECOY_HERPES if d != "HCMV"),
            "HCMV": decoy_counts["HCMV"],
            "TRUST4_IGH_clones": t4_bcr_clones,
            "TRUST4_IGHV4_34_reads": t4_ighv434_reads,
            "TRUST4_top_clone_frac": t4_top_frac,
        }
        row.update(mod_vals)
        row.update(gene_vals)
        sample_rows.append(row)

    df_s = pd.DataFrame(sample_rows)
    df = pd.merge(meta, df_s, on="sample", how="inner")
    df.to_csv(os.path.join(OUT_DIR, "01_master_514_viral_host_bcr.tsv"), sep="\t", index=False)
    pd.DataFrame(junc_rows).to_csv(os.path.join(OUT_DIR, "02_all_514_viral_junctions.tsv"), sep="\t", index=False)

    # Cohort summary
    grp = df.groupby(["gse", "disease", "tissue", "subset_broad", "subset_fine"], dropna=False).agg(
        n_libs=("sample", "count"),
        n_donors=("donor_id", "nunique"),
        n_ebv_ge1=("EBV_dedup_frags", lambda x: int((x >= 1).sum())),
        n_ebv_ge3=("EBV_dedup_frags", lambda x: int((x >= 3).sum())),
        n_bart_ge3=("BART_total_frags", lambda x: int((x >= 3).sum())),
        n_spliced=("exact_known_EBV_junctions", lambda x: int((x >= 1).sum())),
        sum_EBV=("EBV_dedup_frags", "sum"),
        sum_BART=("BART_total_frags", "sum"),
        mean_LMP1_NFkB=("Mod_LMP1_NFkB_Survival", "mean"),
        mean_EBNA2_APC=("Mod_EBNA2_APC_Younis2025", "mean"),
    ).reset_index()
    grp.to_csv(os.path.join(OUT_DIR, "03_cohort_subset_514_summary.tsv"), sep="\t", index=False)

    # Key Statistical Report
    lines = ["=== UNIFIED 514-SAMPLE STATISTICAL SUMMARY ===", "Total analyzed BAMs: %d" % len(df)]
    lines.append("GSE118254 HCMV UL122/123 IE-vector region (169-181kb): %d / %d fragments (%.2f%%)" % (
        hcmv_ie_frags, max(hcmv_ie_frags + hcmv_other_frags, 1),
        100.0 * hcmv_ie_frags / float(max(hcmv_ie_frags + hcmv_other_frags, 1))
    ))

    prim = df[~df["tissue"].astype(str).str.startswith("Cell_Line")].copy()
    lines.append("Primary clinical libraries: %d | non-CMV herpes decoy libs >=3: %d" % (
        len(prim), int((prim["sum_7_nonCMV_decoys"] >= 3).sum())
    ))

    # 1. Paired Ag-Experienced vs Naive across all cohorts
    ag_d = prim[prim["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical", "Plasmablast_ASC"])].groupby("donor_id")["BART_total_frags"].max()
    nv_d = prim[prim["subset_broad"] == "Naive_Transitional"].groupby("donor_id")["BART_total_frags"].max()
    common_d = sorted(set(ag_d.index) & set(nv_d.index))
    ag_gt = sum(1 for d in common_d if ag_d[d] > nv_d[d])
    nv_gt = sum(1 for d in common_d if nv_d[d] > ag_d[d])
    lines.append("\n[1] Paired Ag-Experienced vs Naive B cells: %d donors | Ag>Naive=%d vs Naive>Ag=%d" % (len(common_d), ag_gt, nv_gt))
    if HAS_SCIPY and ag_gt + nv_gt > 0:
        _, pw = wilcoxon([ag_d[d] for d in common_d], [nv_d[d] for d in common_d])
        lines.append("    Wilcoxon p = %.6f" % pw)

    # 2. 4-Cohort SLE vs HC Memory + DN2
    sle_hc = prim[(prim["gse"].isin(["GSE110999", "GSE118254", "GSE92387", "GSE175913"])) &
                  (prim["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical"])) &
                  (prim["disease"].isin(["SLE", "HC"]))]
    for dis in ["SLE", "HC"]:
        sub = sle_hc[sle_hc["disease"] == dis]
        d_max = sub.groupby("donor_id")["BART_total_frags"].max()
        d_ebv = sub.groupby("donor_id")["EBV_dedup_frags"].max()
        lines.append("[2] 4-Cohort %s Memory/DN2: donors=%d | BART>=1: %d | BART>=3: %d | EBV>=3: %d | sum_BART=%d | sum_reads=%.1fM" % (
            dis, len(d_max), int((d_max >= 1).sum()), int((d_max >= 3).sum()), int((d_ebv >= 3).sum()),
            int(sub["BART_total_frags"].sum()), sub["input_reads"].sum() / 1e6
        ))

    # 3. GSE133028 Paired MS CSF vs Blood
    g133 = prim[prim["gse"] == "GSE133028"]
    if len(g133) > 0:
        lines.append("\n[3] GSE133028 MS CSF vs Peripheral Blood B cells (libs=%d):" % len(g133))
        for tis in ["CSF", "Blood"]:
            ts = g133[g133["tissue"] == tis]
            lines.append("    %s: libs=%d | EBV>=1=%d | EBV>=3=%d | spliced=%d | sum_EBV=%d | mean_LMP1_NFkB=%.3f | mean_EBNA2_APC=%.3f" % (
                tis, len(ts), int((ts["EBV_dedup_frags"] >= 1).sum()), int((ts["EBV_dedup_frags"] >= 3).sum()),
                int((ts["exact_known_EBV_junctions"] >= 1).sum()), int(ts["EBV_dedup_frags"].sum()),
                ts["Mod_LMP1_NFkB_Survival"].mean(), ts["Mod_EBNA2_APC_Younis2025"].mean()
            ))

    # 4. GSE99006 RA CCP+ vs CCP-
    g99 = prim[prim["gse"] == "GSE99006"]
    if len(g99) > 0:
        lines.append("\n[4] GSE99006 RA Autoantigen-Specific (CCP+) vs Bystander (CCP-) B cells:")
        for sf, ssub in g99.groupby("subset_fine"):
            lines.append("    %s: libs=%d | EBV>=1=%d | sum_EBV=%d | mean_LMP1_NFkB=%.3f | mean_EBNA2_APC=%.3f" % (
                sf, len(ssub), int((ssub["EBV_dedup_frags"] >= 1).sum()), int(ssub["EBV_dedup_frags"].sum()),
                ssub["Mod_LMP1_NFkB_Survival"].mean(), ssub["Mod_EBNA2_APC_Younis2025"].mean()
            ))

    report_txt = "\n".join(lines) + "\n"
    with open(os.path.join(OUT_DIR, "04_statistical_summary_514.txt"), "w") as outf:
        outf.write(report_txt)
    print(report_txt)

if __name__ == "__main__":
    main()

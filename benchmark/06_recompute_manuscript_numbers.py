#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 5 (revision) - deterministic recomputation of every manuscript number that can be derived from the
summary TSVs (no BAMs required). Run from the repository root:

    python benchmark/06_recompute_manuscript_numbers.py results/ results/06_manuscript_numbers.txt

It documents (i) the exact BART exon/intron lengths used in the EIR, (ii) per-library exonic/intronic counts behind
every reported EIR, (iii) the library-level denominator of Fig. 2A, (iv) paired-donor effect sizes, (v) the donor
aggregation + naive pooled SLE:HC ratio on the same 43 QC-passing donors used by the NB GLM, and (vi) HCMV decoy accounting.
"""
import os
import sys
import numpy as np
import pandas as pd

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(RES, "06_manuscript_numbers.txt")

BART_EXONS = [(138352, 138480), (146233, 146334), (149581, 149712), (149923, 150077),
              (150237, 150348), (155267, 156737), (156846, 156928), (158625, 160531)]
EXON_KB = sum(e - s + 1 for s, e in BART_EXONS) / 1000.0
INTRON_KB = (160531 - 138352 + 1) / 1000.0 - EXON_KB
ZERO_INTRON_MULT = (1.0 / EXON_KB) / (0.5 / INTRON_KB)


def eir(e, i):
    return round((e / EXON_KB) / ((i + 0.5) / INTRON_KB), 2) if (e + i) > 0 else 0.0


L = []
P = L.append
df = pd.read_csv(os.path.join(RES, "01c_uniform_tier1_strand_eir_eber.tsv"), sep="\t")
prim = df[(~df["tissue"].astype(str).str.startswith("Cell_Line")) & (df["uniq_mapped_pct"] >= 50.0)].copy()

P("=== [A] EIR constants (as implemented in 01_deep_authentication_and_qc.py) ===")
P("BART exonic length = %.3f kb | BART intronic length (138,352-160,531 minus exons) = %.3f kb" % (EXON_KB, INTRON_KB))
P("EIR = (E/%.3f) / ((I+0.5)/%.3f) = %.4f x E/(I+0.5); at I=0: %.4f per exonic fragment" % (
    EXON_KB, INTRON_KB, INTRON_KB / EXON_KB, ZERO_INTRON_MULT))

P("\n=== [B] Per-library counts behind reported EIR (QC-passing Tier-1+ libraries) ===")
t1 = prim[prim["tier1_uniform_pos"].astype(bool)]
P("Tier-1+ libraries among QC-passing clinical libraries: %d" % len(t1))
for _, r in t1.sort_values("bart_EIR", ascending=False).iterrows():
    P("  %-26s %-16s uniq=%5.1fM  E=%2d I=%2d  EIR(reported)=%7.2f  EIR(recomputed)=%7.2f  all_exonic=%d starts=%d canon_sj>=10bp=%d" % (
        r["sample"], r["subset_broad"], r["uniq_mapped_reads"] / 1e6, r["bart_exonic_frags"], r["bart_intronic_frags"],
        r["bart_EIR"], eir(r["bart_exonic_frags"], r["bart_intronic_frags"]), r["all_exonic_frags"],
        r["distinct_exonic_starts"], r["canon_sj_ovh10"]))

P("\n=== [C] Fig. 2A denominators ===")
ag = prim[prim["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical", "Plasmablast_ASC"])]
P("Antigen-experienced sorted B-cell libraries (CD27+ memory / DN2 / ASC; QC-passing): n=%d  Tier-1+ = %d (%.1f%%)" % (
    len(ag), int(ag["tier1_uniform_pos"].sum()), 100.0 * ag["tier1_uniform_pos"].mean()))
P(ag.groupby("gse").agg(libs=("sample", "size"), tier1=("tier1_uniform_pos", "sum")).to_string())
P("By subset: " + str(ag.groupby("subset_broad").size().to_dict()))
P("Other QC-passing compartments (library-level Tier-1+):")
for sb, g in prim.groupby("subset_broad"):
    if sb in ("Memory_CD27pos", "DN2_Atypical", "Plasmablast_ASC"):
        continue
    P("   %-20s n=%3d Tier-1+=%d" % (sb, len(g), int(g["tier1_uniform_pos"].sum())))

P("\n=== [D] Paired-donor effect sizes (57 QC-passing donors with Ag-experienced AND naive/transitional B libraries) ===")
agd = prim[prim["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical", "Plasmablast_ASC"])].groupby("donor_id").agg(
    bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"), reads=("uniq_mapped_reads", "sum"))
nvd = prim[prim["subset_broad"] == "Naive_Transitional"].groupby("donor_id").agg(
    bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"), reads=("uniq_mapped_reads", "sum"))
com = sorted(set(agd.index) & set(nvd.index))
P("paired donors = %d" % len(com))
for col, nm in (("bart", "BART exonic"), ("ebv", "Total EBV")):
    ra = agd.loc[com, col] * 1e7 / agd.loc[com, "reads"]
    rn = nvd.loc[com, col] * 1e7 / nvd.loc[com, "reads"]
    d = ra - rn
    P("%-12s mean rate/10M uniq: Ag=%.3f Naive=%.3f | mean diff=%+.3f median diff=%+.3f | donors Ag>Naive=%d, ties=%d, Naive>Ag=%d" % (
        nm, ra.mean(), rn.mean(), d.mean(), d.median(), int((d > 0).sum()), int((d == 0).sum()), int((d < 0).sum())))

P("\n=== [E] SLE vs HC donor aggregation (CD27+ memory + DN2 libraries summed within donor) ===")
sh = prim[(prim["gse"].isin(["GSE110999", "GSE118254", "GSE92387", "GSE175913"])) &
          (prim["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical"])) & (prim["disease"].isin(["SLE", "HC"]))]
d = sh.groupby(["donor_id", "gse", "disease"]).agg(bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"),
                                                   reads=("uniq_mapped_reads", "sum"), nlib=("sample", "size")).reset_index()
P("libraries=%d donors=%d (SLE=%d, HC=%d)" % (len(sh), len(d), int((d.disease == "SLE").sum()), int((d.disease == "HC").sum())))
for col in ("bart", "ebv"):
    s, h = d[d.disease == "SLE"], d[d.disease == "HC"]
    r_all = (s[col].sum() / s.reads.sum()) / (h[col].sum() / h.reads.sum())
    d2 = d[d.donor_id != "GSE110999_SLE-2"]
    s2, h2 = d2[d2.disease == "SLE"], d2[d2.disease == "HC"]
    r_ex = (s2[col].sum() / s2.reads.sum()) / (h2[col].sum() / h2.reads.sum())
    share = d[d.donor_id == "GSE110999_SLE-2"][col].sum() / float(s[col].sum())
    P("naive pooled SLE:HC ratio (%s fragments / uniq reads): all 43 donors = %.2f | excl. SLE-2 = %.2f | SLE-2 share of SLE fragments = %.1f%%" % (
        col, r_all, r_ex, 100 * share))

P("\n=== [F] HCMV decoy accounting (master 514 table) ===")
_mp = os.path.join(RES, "phase2_3", "01_master_514_viral_host_bcr.tsv")
m = pd.read_csv(_mp, sep="\t") if os.path.exists(_mp) else None
if m is not None:
    h = m[m.gse == "GSE118254"]
    top3 = h.sort_values("HCMV", ascending=False).head(3)
    P("GSE118254: %d libraries | >=1 dedup HCMV fragment: %d | >=3: %d | total dedup HCMV fragments: %d | top-3 libraries: %d (%.1f%%)" % (
        len(h), int((h.HCMV > 0).sum()), int((h.HCMV >= 3).sum()), int(h.HCMV.sum()), int(top3.HCMV.sum()), 100.0 * top3.HCMV.sum() / h.HCMV.sum()))
    o = m[(m.gse != "GSE118254") & (m.HCMV >= 3)]
    P("Libraries outside GSE118254 with >=3 dedup HCMV fragments: " + str(o[["sample", "HCMV"]].values.tolist()))
else:
    P("(results/phase2_3/01_master_514_viral_host_bcr.tsv not found; skip)")

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(L) + "\n")
print("\n".join(L))

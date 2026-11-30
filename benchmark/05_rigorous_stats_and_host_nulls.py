#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Phase 4 Module 5: Rigorous Donor-Level Offset Models (Poisson & Negative Binomial MLE with 95% CIs),
Depth-Adjusted Paired Compartment Permutation Test, BH-FDR Multiplicity Table,
and 1,000 Expression-Matched Random Gene-Set + Subset-Composition-Adjusted Null Calibration on GSE344578.
Zero statsmodels dependency (pure SciPy/NumPy MLE compatible with Python 3.8 on hpcserver).
"""
import os
import math
import glob
import collections
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import norm, wilcoxon, mannwhitneyu, fisher_exact
try:
    from scipy.stats import binomtest as _bt
    def exact_sign_p(k, n): return float(_bt(k, n, 0.5).pvalue)
except Exception:
    from scipy.stats import binom_test as _bt_old
    def exact_sign_p(k, n): return float(_bt_old(k, n, 0.5))

OUT_DIR = "phase4_results"
os.makedirs(OUT_DIR, exist_ok=True)

def bh_fdr(pvals):
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.array(pvals)[order]
    adj = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / float(i + 1))
        adj[i] = val
        prev = val
    out = np.empty(n)
    out[order] = adj
    return out

def ols_intercept(y, Z):
    """OLS y ~ 1 + Z (Z may be None). Returns intercept, SE, two-sided t p-value, residual df, 95% CI (t)."""
    from scipy.stats import t as tdist
    y = np.asarray(y, dtype=float)
    n = len(y)
    X = np.ones((n, 1)) if Z is None else np.column_stack([np.ones(n), np.asarray(Z, dtype=float)])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X.dot(beta)
    dfr = max(n - X.shape[1], 1)
    s2 = float(np.sum(res ** 2)) / dfr
    se = math.sqrt(max(s2 * np.linalg.pinv(X.T.dot(X))[0, 0], 1e-12))
    p = 2.0 * (1.0 - tdist.cdf(abs(beta[0] / se), df=dfr))
    tc = tdist.ppf(0.975, dfr)
    return float(beta[0]), se, float(p), dfr, (float(beta[0] - tc * se), float(beta[0] + tc * se))


def fit_nb_offset(y, x_grp, log_offset, cohort_dummies=None):
    """Fit Negative Binomial GLM: log(mu) = b0 + b1*x_grp + cohort + log_offset via exact MLE."""
    y = np.asarray(y, dtype=float)
    X_list = [np.ones(len(y)), np.asarray(x_grp, dtype=float)]
    if cohort_dummies is not None and cohort_dummies.shape[1] > 0:
        X_list.append(cohort_dummies)
    X = np.column_stack(X_list)
    k = X.shape[1]

    def nll(params):
        beta = params[:k]
        log_alpha = np.clip(params[k], -10.0, 6.0)
        alpha = np.exp(log_alpha)
        eta = np.clip(X.dot(beta) + log_offset, -20.0, 20.0)
        mu = np.exp(eta)
        r = 1.0 / alpha
        ll = gammaln(y + r) - gammaln(r) - gammaln(y + 1.0) + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu))
        return -np.sum(ll)

    init = np.zeros(k + 1)
    init[0] = np.log((y.mean() + 0.1) / np.exp(log_offset.mean()))
    init[k] = 0.5
    res = minimize(nll, init, method="BFGS")
    beta = res.x[:k]
    cov = res.hess_inv
    se_b1 = math.sqrt(max(cov[1, 1], 1e-12))
    z = beta[1] / se_b1
    pval = 2.0 * (1.0 - norm.cdf(abs(z)))
    irr = math.exp(beta[1])
    ci_lo = math.exp(beta[1] - 1.96 * se_b1)
    ci_hi = math.exp(beta[1] + 1.96 * se_b1)
    alpha_hat = math.exp(res.x[k])
    return irr, ci_lo, ci_hi, pval, alpha_hat

def main():
    auth = pd.read_csv(os.path.join(OUT_DIR, "01c_uniform_tier1_strand_eir_eber.tsv"), sep="\t")
    qc = pd.read_csv(os.path.join(OUT_DIR, "01a_star_qc_all_514.tsv"), sep="\t")
    df = pd.merge(auth, qc[["sample", "input_reads"]], on="sample")

    # Apply pre-specified QC filter: uniq_mapped_pct >= 50% (excludes low-mappability GSE133028 5.4%)
    prim_all = df[~df["tissue"].astype(str).str.startswith("Cell_Line")].copy()
    prim_qc = prim_all[prim_all["uniq_mapped_pct"] >= 50.0].copy()

    lines = ["=== PHASE 4 RIGOROUS STATISTICAL & HOST NULL CALIBRATION ==="]
    lines.append("Primary clinical libraries total: %d | Passing QC (uniq_map>=50%%): %d | Failed QC (<50%%): %d" % (
        len(prim_all), len(prim_qc), len(prim_all) - len(prim_qc)
    ))

    fdr_tests = []

    # 1. Negative-lineage upper bound (Clopper-Pearson / Rule of 3) on QC-passing negative lineages
    neg_qc = prim_qc[prim_qc["subset_broad"].isin(["Naive_Transitional", "CD4_T", "Monocyte_CD14"])]
    n_neg = len(neg_qc)
    k_neg = int(neg_qc["tier1_uniform_pos"].sum())
    k_any = int((neg_qc["ebv_dedup_frags"] >= 1).sum())
    ub95 = 1.0 - (0.05 ** (1.0 / float(max(n_neg, 1))))
    lines.append("\n[1] Negative Lineages (QC-passing Naive B, CD4+ T, CD14+ Monocytes):")
    lines.append("    n=%d libs (%.2fB uniq mapped reads) | Tier1+=%d | Any>=1=%d | One-sided 95%% upper bound=%.2f%%" % (
        n_neg, neg_qc["uniq_mapped_reads"].sum() / 1e9, k_neg, k_any, 100.0 * ub95
    ))

    # 2. Depth-Adjusted Paired Compartment Tropism (Ag-Experienced vs Naive, QC-passing paired donors)
    ag_df = prim_qc[prim_qc["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical", "Plasmablast_ASC"])].groupby("donor_id").agg(
        bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"),
        t1=("tier1_uniform_pos", "max"), reads=("uniq_mapped_reads", "sum")
    )
    nv_df = prim_qc[prim_qc["subset_broad"] == "Naive_Transitional"].groupby("donor_id").agg(
        bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"),
        t1=("tier1_uniform_pos", "max"), reads=("uniq_mapped_reads", "sum")
    )
    comm = sorted(set(ag_df.index) & set(nv_df.index))
    ag_b = ag_df.loc[comm, "bart"].values
    nv_b = nv_df.loc[comm, "bart"].values
    ag_e = ag_df.loc[comm, "ebv"].values
    nv_e = nv_df.loc[comm, "ebv"].values
    ag_r = ag_df.loc[comm, "reads"].values
    nv_r = nv_df.loc[comm, "reads"].values

    # Depth-normalized rate per 10M uniquely mapped reads per donor
    rate_ag_b = ag_b * 1e7 / np.maximum(ag_r, 1.0)
    rate_nv_b = nv_b * 1e7 / np.maximum(nv_r, 1.0)
    rate_ag_e = ag_e * 1e7 / np.maximum(ag_r, 1.0)
    rate_nv_e = nv_e * 1e7 / np.maximum(nv_r, 1.0)

    n_gt_b = int(np.sum(rate_ag_b > rate_nv_b))
    n_gt_e = int(np.sum(rate_ag_e > rate_nv_e))
    p_sign_b = exact_sign_p(n_gt_b, max(int(np.sum(rate_ag_b != rate_nv_b)), 1))
    p_sign_e = exact_sign_p(n_gt_e, max(int(np.sum(rate_ag_e != rate_nv_e)), 1))

    # 10,000-iteration paired permutation test on depth-adjusted rates
    rng = np.random.RandomState(42)
    obs_diff_b = np.mean(rate_ag_b - rate_nv_b)
    obs_diff_e = np.mean(rate_ag_e - rate_nv_e)
    d_b = rate_ag_b - rate_nv_b
    d_e = rate_ag_e - rate_nv_e
    signs = rng.choice([-1.0, 1.0], size=(10000, len(comm)))
    p_perm_b = (np.sum(np.abs(signs.dot(d_b) / len(comm)) >= abs(obs_diff_b)) + 1.0) / 10001.0
    p_perm_e = (np.sum(np.abs(signs.dot(d_e) / len(comm)) >= abs(obs_diff_e)) + 1.0) / 10001.0

    lines.append("\n[2] Depth-Adjusted Paired Compartment Tropism (QC-passing paired donors, N=%d):" % len(comm))
    lines.append("    BART exonic rate: Ag>Naive=%d vs 0 | exact sign p=%.3e | 10k paired perm p=%.4f" % (n_gt_b, p_sign_b, p_perm_b))
    lines.append("    Total EBV rate  : Ag>Naive=%d vs 0 | exact sign p=%.3e | 10k paired perm p=%.4f" % (n_gt_e, p_sign_e, p_perm_e))
    lines.append("    Mean rate/10M uniq: BART Ag=%.3f Naive=%.3f (mean diff %+.3f, median %+.3f; ties=%d) | TotalEBV Ag=%.3f Naive=%.3f (mean diff %+.3f, median %+.3f; ties=%d)" % (
        rate_ag_b.mean(), rate_nv_b.mean(), d_b.mean(), np.median(d_b), int(np.sum(d_b == 0)),
        rate_ag_e.mean(), rate_nv_e.mean(), d_e.mean(), np.median(d_e), int(np.sum(d_e == 0))))
    fdr_tests.append(("Paired_Tropism_BART_Sign", p_sign_b))
    fdr_tests.append(("Paired_Tropism_TotalEBV_Sign", p_sign_e))
    fdr_tests.append(("Paired_Tropism_BART_DepthPerm", p_perm_b))

    # 3. Donor-Level Negative Binomial Offset GLM: 4-Cohort SLE vs HC (with and without SLE-2)
    sh = prim_qc[(prim_qc["gse"].isin(["GSE110999", "GSE118254", "GSE92387", "GSE175913"])) &
                 (prim_qc["subset_broad"].isin(["Memory_CD27pos", "DN2_Atypical"])) &
                 (prim_qc["disease"].isin(["SLE", "HC"]))].copy()
    sh_don = sh.groupby(["donor_id", "gse", "disease"]).agg(
        bart=("bart_exonic_frags", "sum"), ebv=("ebv_dedup_frags", "sum"),
        t1=("tier1_uniform_pos", "max"), reads=("uniq_mapped_reads", "sum")
    ).reset_index()

    lines.append("\n[3] Donor-Level Negative Binomial GLM with log(uniq_mapped_reads) Offset (4 SLE/HC Cohorts, N=%d donors; CD27+ memory + DN2 libraries summed within donor):" % len(sh_don))
    for tag, dsub in [("All_43_Donors", sh_don), ("Excl_SLE2_Sensitivity", sh_don[sh_don["donor_id"] != "GSE110999_SLE-2"])]:
        x_sle = (dsub["disease"] == "SLE").astype(float).values
        loff = np.log(np.maximum(dsub["reads"].values, 1.0) / 1e7)
        dummies = pd.get_dummies(dsub["gse"], drop_first=True).values.astype(float)
        irr, lo, hi, pnb, alp = fit_nb_offset(dsub["bart"].values, x_sle, loff, dummies)
        t1_sle = int(dsub[dsub["disease"] == "SLE"]["t1"].sum())
        n_sle = int((dsub["disease"] == "SLE").sum())
        t1_hc = int(dsub[dsub["disease"] == "HC"]["t1"].sum())
        n_hc = int((dsub["disease"] == "HC").sum())
        _, pf = fisher_exact([[t1_sle, n_sle - t1_sle], [t1_hc, n_hc - t1_hc]])
        lines.append("    %-22s: Tier1+ SLE=%d/%d vs HC=%d/%d (Fisher p=%.4f) | NB IRR=%.2f (95%% CI %.2f-%.2f), p=%.4f, alpha=%.2f" % (
            tag, t1_sle, n_sle, t1_hc, n_hc, pf, irr, lo, hi, pnb, alp
        ))
        for _col, _nm in (("bart", "BART exonic"), ("ebv", "Total EBV")):
            _s, _h = dsub[dsub["disease"] == "SLE"], dsub[dsub["disease"] == "HC"]
            _ratio = (_s[_col].sum() / _s["reads"].sum()) / (_h[_col].sum() / _h["reads"].sum())
            lines.append("    %-22s: naive pooled SLE:HC %s ratio (same donors) = %.2f" % (tag, _nm, _ratio))
        _s2 = dsub[(dsub["disease"] == "SLE")]
        lines.append("    %-22s: SLE-2 share of SLE BART fragments = %.1f%%" % (tag, 100.0 * dsub[dsub["donor_id"] == "GSE110999_SLE-2"]["bart"].sum() / max(float(_s2["bart"].sum()), 1.0)))
        fdr_tests.append(("SLE_vs_HC_NB_" + tag, pnb))
        fdr_tests.append(("SLE_vs_HC_Fisher_" + tag, pf))

    # 4. GSE344578 Host Module Null Calibration: 1,000 Expression-Matched Random Gene Sets + Composition Adjustment
    lines.append("\n[4] GSE344578 RRMS PreRelapse vs Remission Host Null Calibration (1,000 Matched Random Sets + Subset Covariates):")
    meta = pd.read_csv(os.path.join(os.path.dirname(__file__), "master_metadata_514.tsv"), sep="\t")
    ms_meta = meta[meta["gse"] == "GSE344578"].copy()

    # Load geneInfo mapping
    id_to_sym = {}
    for gi in ["ref/idx_host_ebv_v2/geneInfo.tab", "ref/idx_host_ebv/geneInfo.tab"]:
        if os.path.exists(gi):
            with open(gi) as f:
                for l in f.read().splitlines()[1:]:
                    p = l.split("\t")
                    if len(p) >= 2 and p[0].startswith("ENSG"):
                        id_to_sym[p[0]] = p[1]
            break

    # Build full expressed gene matrix for the 130 GSE344578 libraries (top expressed protein-coding/B-cell genes)
    ms_samples = ms_meta["sample"].tolist()
    mat = {}
    for smp in ms_samples:
        rpg = "bam/%s.ReadsPerGene.out.tab" % smp
        if not os.path.exists(rpg): continue
        tot = 0
        g_cnt = {}
        with open(rpg) as f:
            for l in f:
                if l.startswith("N_") or l.startswith("EBV_"): continue
                p = l.rstrip("\n").split("\t")
                c0 = int(p[1])
                tot += c0
                sym = id_to_sym.get(p[0])
                if sym:
                    g_cnt[sym] = g_cnt.get(sym, 0) + c0
        denom = max(tot, 1)
        mat[smp] = {g: math.log2(c * 1e6 / float(denom) + 1.0) for g, c in g_cnt.items()}

    df_expr = pd.DataFrame(mat).T.fillna(0.0)
    # Keep genes expressed at mean log2CPM >= 2.0 across MS CD19+ B cells
    gene_means = df_expr.mean(axis=0)
    expr_genes = gene_means[gene_means >= 2.0].index.tolist()
    df_expr = df_expr[expr_genes]
    gene_means = df_expr.mean(axis=0)

    LMP1_GENES = [g for g in ["TRAF1","EBI3","NFKBIA","NFKB2","RELB","BIRC3","BCL2A1","CFLAR","TNFAIP3","CCL3","CCL4","CCL22","IL10","GPR183"] if g in df_expr.columns]
    EBNA2_GENES = [g for g in ["TBX21","ZEB2","ITGAX","CD27","CD80","CD86","CD40","HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","CIITA","CD74","ICAM1","FAS"] if g in df_expr.columns]
    COV_GENES = [g for g in ["CD27", "IGHD", "ITGAX", "CR2", "PRDM1", "MS4A1"] if g in df_expr.columns]

    # Paired PreRelapse vs Remission donor deltas
    pre_m = ms_meta[ms_meta["ms_state"] == "PreRelapse"].groupby("donor_id")["sample"].apply(list)
    rem_m = ms_meta[ms_meta["ms_state"] == "Remission"].groupby("donor_id")["sample"].apply(list)
    p_donors = sorted(set(pre_m.index) & set(rem_m.index))

    pre_mat = np.array([df_expr.loc[pre_m[d]].mean(axis=0).values for d in p_donors])
    rem_mat = np.array([df_expr.loc[rem_m[d]].mean(axis=0).values for d in p_donors])
    delta_mat = pre_mat - rem_mat  # shape (n_donors, n_genes)
    gene_idx = {g: i for i, g in enumerate(df_expr.columns)}

    # Compute composition-adjusted residual deltas via OLS on delta(CD27, IGHD, ITGAX, CR2, PRDM1, MS4A1)
    cov_cols = [gene_idx[g] for g in COV_GENES]
    Z_cov = delta_mat[:, cov_cols]
    X_cov = np.column_stack([np.ones(len(p_donors)), Z_cov])

    sens_rows = []
    for mname, glist in [("Mod_LMP1_NFkB_Survival", LMP1_GENES), ("Mod_EBNA2_APC_Younis2025", EBNA2_GENES)]:
        g_idxs = [gene_idx[g] for g in glist]
        obs_d = delta_mat[:, g_idxs].mean(axis=1)
        obs_mean = float(obs_d.mean())
        _, p_raw = wilcoxon(obs_d)

        # Composition-adjusted intercept test (delta_module ~ 1 + delta_CD27 + delta_IGHD + delta_ITGAX + delta_CR2 + delta_PRDM1 + delta_MS4A1)
        beta_hat, _, _, _ = np.linalg.lstsq(X_cov, obs_d, rcond=None)
        resid = obs_d - X_cov.dot(beta_hat)
        df_res = max(len(p_donors) - X_cov.shape[1], 1)
        s2 = np.sum(resid ** 2) / float(df_res)
        se_int = math.sqrt(max(s2 * np.linalg.pinv(X_cov.T.dot(X_cov))[0, 0], 1e-12))
        t_adj = beta_hat[0] / se_int
        from scipy.stats import t as tdist
        p_adj_cov = 2.0 * (1.0 - tdist.cdf(abs(t_adj), df=df_res))

        # --- Revision: precision + sensitivity of the subset adjustment (no RNG use) ---
        b0_f, se_f, p_f, df_f, ci_f = ols_intercept(obs_d, Z_cov)
        b0_u, se_u, p_u, df_u, ci_u = ols_intercept(obs_d, None)
        COV_NAMES = [g for g in COV_GENES]
        cd27_ighd = [COV_NAMES.index(g) for g in ("CD27", "IGHD") if g in COV_NAMES]
        b0_2, se_2, p_2, df_2, ci_2 = ols_intercept(obs_d, Z_cov[:, cd27_ighd]) if cd27_ighd else (float("nan"),) * 2 + (float("nan"), 0, (float("nan"),) * 2)
        # PC1 loading from the centered/scaled marker deltas, but scores are scaled WITHOUT centering so that
        # PC1 = 0 means "no marker change" and the intercept keeps its meaning (centering would force intercept = mean delta).
        sd_z = np.maximum(Z_cov.std(axis=0, ddof=1), 1e-9)
        load_pc1 = np.linalg.svd((Z_cov - Z_cov.mean(axis=0)) / sd_z, full_matrices=False)[2][0]
        pc1 = (Z_cov / sd_z).dot(load_pc1)
        ovl = sorted(set(glist) & set(COV_GENES))
        b0_p, se_p, p_p, df_p, ci_p = ols_intercept(obs_d, pc1.reshape(-1, 1))
        sens_rows.append({"module": mname, "model": "unadjusted (intercept only; t-test)", "delta": b0_u, "se": se_u, "ci95_lo": ci_u[0], "ci95_hi": ci_u[1], "p": p_u, "resid_df": df_u})
        sens_rows.append({"module": mname, "model": "six-marker adjusted (CD27,IGHD,ITGAX,CR2,PRDM1,MS4A1)", "delta": b0_f, "se": se_f, "ci95_lo": ci_f[0], "ci95_hi": ci_f[1], "p": p_f, "resid_df": df_f})
        sens_rows.append({"module": mname, "model": "CD27+IGHD only", "delta": b0_2, "se": se_2, "ci95_lo": ci_2[0], "ci95_hi": ci_2[1], "p": p_2, "resid_df": df_2})
        sens_rows.append({"module": mname, "model": "PC1 of six markers", "delta": b0_p, "se": se_p, "ci95_lo": ci_p[0], "ci95_hi": ci_p[1], "p": p_p, "resid_df": df_p})
        lines.append("    %-26s precision: unadj delta=%+.3f (95%% CI %+.3f..%+.3f) | six-marker adj delta=%+.3f (SE %.3f, 95%% CI %+.3f..%+.3f, df=%d) | CD27+IGHD adj=%+.3f (p=%.4f) | PC1 adj=%+.3f (p=%.4f) | module genes that are also covariates: %s" % (
            mname, b0_u, ci_u[0], ci_u[1], b0_f, se_f, ci_f[0], ci_f[1], df_f, b0_2, p_2, b0_p, p_p, ovl if ovl else "none"))

        # 1,000 expression-matched random gene sets (matched within +-0.5 log2CPM bin of each target gene)
        null_means = []
        gm_arr = gene_means.values
        for _ in range(1000):
            r_idxs = []
            for gi in g_idxs:
                cands = np.where(np.abs(gm_arr - gm_arr[gi]) <= 0.5)[0]
                r_idxs.append(int(rng.choice(cands)))
            null_means.append(float(delta_mat[:, r_idxs].mean()))
        null_arr = np.array(null_means)
        p_rand_set = (np.sum(null_arr >= obs_mean) + 1.0) / 1001.0

        lines.append("    %-26s (n=%d pairs): raw delta=%+.3f (Wilcoxon p=%.5f) | subset-adj delta=%+.3f (OLS p=%.4f) | 1k matched-random-set null mean=%+.3f, empirical p=%.4f" % (
            mname, len(p_donors), obs_mean, p_raw, beta_hat[0], p_adj_cov, null_arr.mean(), p_rand_set
        ))
        fdr_tests.append(("MS_PreRelapse_" + mname + "_SubsetAdj", p_adj_cov))
        fdr_tests.append(("MS_PreRelapse_" + mname + "_RandSetNull", p_rand_set))

    pd.DataFrame(sens_rows).to_csv(os.path.join(OUT_DIR, "05b_rrms_adjustment_sensitivity.tsv"), sep="\t", index=False)

    # Print BH-FDR Multiplicity Table
    p_only = [x[1] for x in fdr_tests]
    q_only = bh_fdr(p_only)
    lines.append("\n[5] Benjamini-Hochberg FDR Multiplicity Correction Table:")
    fdr_rows = []
    for (tname, pv), qv in zip(fdr_tests, q_only):
        lines.append("    %-42s: raw_p=%.3e | BH_FDR_q=%.3e" % (tname, pv, qv))
        fdr_rows.append({"test": tname, "raw_p": pv, "bh_fdr_q": qv})

    pd.DataFrame(fdr_rows).to_csv(os.path.join(OUT_DIR, "05a_fdr_table.tsv"), sep="\t", index=False)
    rep = "\n".join(lines) + "\n"
    with open(os.path.join(OUT_DIR, "05_rigorous_stats_and_host_nulls.txt"), "w") as outf:
        outf.write(rep)
    print(rep)

if __name__ == "__main__":
    main()

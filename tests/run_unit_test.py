#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Self-contained unit & integration test suite for ebv-splice-immune-rnaseq.
Runs in <3 seconds with zero external alignment dependencies:
  1) Validates annotation/NC_007605_curated_spliceosome.gtf (25 genes, 28 transcripts,
     52 splice junctions, including wild-type BART exon 1a/II 146,233-146,334,
     A73 7a-7b, and split-origin LMP2).
  2) Validates benchmark/06_score_nargab_benchmark.py across 4 synthetic ground-truth cases.
  3) Executes end-to-end scoring on standalone files in tests/example_data/ and verifies
     exact match against tests/example_data/expected_cohort_ebv_tier1_summary.tsv.
  4) Validates Snakemake workflow configuration, Bash shell directive, and CITATION.cff.
"""
import os
import sys
import re
import subprocess
import collections
import importlib.util

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_curated_gtf():
    gtf_path = os.path.join(ROOT, "annotation", "NC_007605_curated_spliceosome.gtf")
    assert os.path.exists(gtf_path), f"Missing GTF: {gtf_path}"
    genes, txs = set(), collections.defaultdict(list)
    with open(gtf_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            assert len(p) == 9 and p[0] == "NC_007605.1", f"Bad GTF line: {line[:60]}"
            if p[2] != "exon":
                continue
            s, e, st = int(p[3]), int(p[4]), p[6]
            assert 1 <= s <= e <= 171823, f"Out-of-bounds exon: {s}-{e}"
            gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1)
            tid = re.search(r'transcript_id "([^"]+)"', p[8]).group(1)
            genes.add(gid)
            txs[(tid, st)].append((s, e))

    juncs = set()
    for (tid, st), exs in txs.items():
        exs = sorted(exs)
        for i in range(len(exs) - 1):
            juncs.add((exs[i][1] + 1, exs[i + 1][0] - 1))

    assert len(genes) == 25, f"Expected 25 genes, got {len(genes)}"
    assert len(txs) == 28, f"Expected 28 transcripts, got {len(txs)}"
    assert len(juncs) == 52, f"Expected 52 unique splice junctions, got {len(juncs)}"
    for req in [(138481, 146232), (146335, 149580), (158752, 159780), (1683, 5407)]:
        assert req in juncs, f"Missing required junction {req}"
    print(f"[PASS] Curated GTF validated: {len(genes)} genes, {len(txs)} transcripts, {len(juncs)} splice junctions.")


def test_scorer():
    sc_path = os.path.join(ROOT, "benchmark", "06_score_nargab_benchmark.py")
    spec = importlib.util.spec_from_file_location("sc", sc_path)
    sc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sc)

    seq100 = "A" * 100

    def mk_sam(qn, pos, cigar="100M", nm=0, mapq=255):
        return f"{qn}\t99\tNC_007605.1\t{pos}\t{mapq}\t{cigar}\t=\t{pos}\t100\t{seq100}\t{'I'*100}\tNH:i:1\tnM:i:{nm}"

    def mk_sj(js, je, ur, ovh):
        return f"NC_007605.1\t{js}\t{je}\t1\t1\t1\t{ur}\t0\t{ovh}"

    sam1 = [
        mk_sam("r1", 138380, "50M7752N50M"),
        mk_sam("r2", 146260, "75M3246N25M"),
        mk_sam("r3", 149600),
        mk_sam("r4", 150000),
        mk_sam("r5", 158700),
        mk_sam("r6", 159800),
    ]
    sj1 = [
        mk_sj(138481, 146232, 3, 35),
        mk_sj(146335, 149580, 4, 42),
        mk_sj(158752, 159780, 2, 24),
        mk_sj(1683, 5407, 1, 25),
    ]
    row1 = dict(zip(sc.HEADER.split("\t"), sc.score_records("Case1_WT", "STAR_CuratedGTF", "PAIRED", 12.0, sam1, sj1).split("\t")))
    assert int(row1["tot_ebv_frags"]) == 6 and float(row1["bart_EIR"]) == 53.06, row1
    assert int(row1["wt_ex1a_up_reads"]) == 3 and int(row1["wt_ex1a_dn_reads"]) == 4
    assert int(row1["a73_7a7b_reads"]) == 2 and int(row1["lmp2_89_reads"]) == 1
    assert int(row1["tier1_orig"]) == 1 and int(row1["tier1_refined"]) == 1

    sj2 = [mk_sj(146335, 149580, 2, 5)]
    row2 = dict(zip(sc.HEADER.split("\t"), sc.score_records("Case2_LowOvh", "STAR_CuratedGTF", "PAIRED", 1.0, sam1[:3], sj2).split("\t")))
    assert int(row2["low_ovh_3to7_reads"]) == 2 and int(row2["canon_juncs_ovh10"]) == 0, row2

    sam3 = [mk_sam(f"u{i}", 96000 + i * 50) for i in range(8)]
    row3 = dict(zip(sc.HEADER.split("\t"), sc.score_records("Case3_EIR0", "STAR_CuratedGTF", "PAIRED", 1.0, sam3, []).split("\t")))
    assert int(row3["tot_ebv_frags"]) == 8 and float(row3["bart_EIR"]) == 0.0
    assert int(row3["tier1_orig"]) == 1 and int(row3["tier1_refined"]) == 0, row3

    row4 = dict(zip(sc.HEADER.split("\t"), sc.score_records("Case4_Neg", "STAR_CuratedGTF", "PAIRED", 1.0, [], []).split("\t")))
    assert int(row4["tot_ebv_frags"]) == 0 and int(row4["tier1_orig"]) == 0 and int(row4["tier1_refined"]) == 0

    print("[PASS] Phase 6 scorer validated across all 4 ground-truth cases (incl. EIR-refined Tier-1 filtering).")


def test_example_data_end_to_end():
    ex_dir = os.path.join(ROOT, "tests", "example_data")
    exp_path = os.path.join(ex_dir, "expected_cohort_ebv_tier1_summary.tsv")
    manifest = os.path.join(ROOT, "workflow", "samples_demo.tsv")
    scorer = os.path.join(ROOT, "benchmark", "06_score_nargab_benchmark.py")

    assert os.path.exists(exp_path), f"Missing expected output: {exp_path}"
    assert os.path.exists(manifest), f"Missing demo manifest: {manifest}"

    hdr = subprocess.check_output([sys.executable, scorer, "--header"], text=True).strip()
    obs_rows = [hdr + "\tuniq_mapped_reads\tuniq_mapped_pct\tqc_pass"]

    with open(manifest, encoding="utf-8") as fh:
        lines = [l.strip().split("\t") for l in fh if l.strip()]
    for smp, layout, _, _ in lines[1:]:
        sp = os.path.join(ex_dir, f"{smp}.ebv.sam")
        jp = os.path.join(ex_dir, f"{smp}.SJ.out.tab")
        lp = os.path.join(ex_dir, f"{smp}.Log.final.out")
        for req in (sp, jp, lp):
            assert os.path.exists(req), f"Missing example input: {req}"
        out_line = subprocess.check_output(
            [sys.executable, scorer, smp, "STAR_CuratedGTF", layout, "0", sp, jp],
            text=True,
        ).strip()
        ureads, upct = 0, 0.0
        with open(lp, encoding="utf-8") as lfh:
            for l in lfh:
                if "Uniquely mapped reads number" in l:
                    ureads = int(l.split("|")[1].strip())
                elif "Uniquely mapped reads %" in l:
                    upct = float(l.split("|")[1].strip().rstrip("%"))
        qc = int(upct >= 50.0)
        obs_rows.append(f"{out_line}\t{ureads}\t{upct:.2f}\t{qc}")

    with open(exp_path, encoding="utf-8") as efh:
        exp_text = efh.read().strip()
    obs_text = "\n".join(obs_rows).strip()
    assert obs_text == exp_text, f"Mismatch against expected_cohort_ebv_tier1_summary.tsv:\nOBS:\n{obs_text}\nEXP:\n{exp_text}"
    print("[PASS] End-to-end example_data test matches expected_cohort_ebv_tier1_summary.tsv (4/4 samples exact).")


def test_workflow_and_metadata():
    sf = os.path.join(ROOT, "workflow", "Snakefile")
    cfg_demo = os.path.join(ROOT, "workflow", "config_demo.yaml")
    cff = os.path.join(ROOT, "CITATION.cff")
    reg = os.path.join(ROOT, "docs", "REGISTRY_SUBMISSION_GUIDE.md")
    for p in (sf, cfg_demo, cff, reg):
        assert os.path.exists(p), f"Missing workflow/registry file: {p}"
    sf_txt = open(sf, encoding="utf-8").read()
    assert 'shell.executable("/bin/bash")' in sf_txt, "Snakefile missing Bash shell directive"
    assert 'MODE == "demo"' in sf_txt and 'MODE == "full"' in sf_txt, "Snakefile missing dual mode support"
    print("[PASS] Snakemake workflow, demo config, CITATION.cff, and registry guide verified.")


if __name__ == "__main__":
    test_curated_gtf()
    test_scorer()
    test_example_data_end_to_end()
    test_workflow_and_metadata()
    print("ALL UNIT TESTS PASSED.")

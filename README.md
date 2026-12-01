# ebv-splice-immune-rnaseq

**A curated spliceosome reference, replicated six-way benchmark, and 514-library audit of Epstein-Barr virus transcription and study-design pitfalls in human autoimmune RNA-seq**

**Authors:** Umair Ahmed Bargir¹, Manisha Madkaikar¹*  
**Affiliation:** ¹ICMR–National Institute of Immunohaematology (ICMR-NIIH), Mumbai, India  
**Repository:** `https://github.com/drumair/ebv-splice-immune-rnaseq`

---

## Key Highlights (v5 / Phase 6 Release)
- **Curated 52-Junction EBV Spliceosome (`annotation/NC_007605_curated_spliceosome.gtf`):** 25 genes, 28 transcripts, 52 splice junctions including wild-type BART cassette `Exon 1a/II` (`146,233–146,334`), `A73` (`7a–7b`), linearized `LMP2A/B` (`Exons 2–9`), `Cp/Wp/Qp EBNA`, `LMP1`, `BZLF1`, `BRLF1`, `BHRF1`, and `EBER1/2`.
- **Full-Depth 6-Way Benchmark (`results/phase6/06a_fulldepth_6way_benchmark.tsv`):** Across 10 full-depth libraries (8 EBV+ + 2 EBV-neg controls; 60 alignments), `STAR + Curated GTF` achieved #1 canonical splice-junction recall (**2,067** SJ reads; **+43.9%** wild-type `BART Exon 1a/II` [380 vs. 264] and **+20.9%** `LMP2` [81 vs. 67] over linear RefSeq GFF3; **+48.6%** upstream exon 1→1a/II over Flemington B95-8/Raji GTF; **+14.9%** more SJs and **2.52× faster** than sequential VIRTUS-style STAR; **0/12** false positives; `BWA-MEM` = `0` SJs and `3.08×` slower).
- **5-Replicate Empirical Spike-In Detection Curves (`results/phase6/06b_replicated_titration_curves.tsv`):** 72 real-read competitive 10M-pair mixtures (`n = 5` non-overlapping replicates per dilution) establishing a **~26× viral-load gap** between Latency III (`GM12878`) and Latency I (`Sav I`; `LOD50 ~1.3e-3`, `LOD95 ~4e-3`, 100% concordant between original and EIR/splice-refined Tier-1).
- **514-Library Clinical Immune RNA-seq Audit (`results/Supplementary_Tables_v5_Complete.xlsx`, Tables S1–S14):** Uniform QC (`uniq_map >= 50%`, identifying `GSE133028` 5.4% unique / 73.1% multimapped failure), **EIR/splice-refined Tier-1** (`14/14` EBV+ cell lines, `0/3` EBV-neg, `0/107` negative clinical lineages across `2.19B` reads, `18/18` authentic clinical positives with median `EIR = 35.4×`), strict antigen-experienced B-cell tropism (`57` paired donors: `15 vs. 0`, `q = 0.00067`), 7-strain genotyping, **8-library internal `GSE118254` plasmid proof** (`r = 0.99987`, `p = 5.21e-12`; `0` `IE1/IE2` CDS), donor-level NB GLMs (`SLE` vs `HC`: `IRR = 1.78`, `p = 0.79`), and RRMS covariate sensitivity (`Table S11`).

---

## Quickstart: Portable Snakemake Workflow, Container & Unit Tests
```bash
# 1. Create pinned Conda environment & run 2-second unit tests
conda env create -f environment.yml
conda activate ebv-splice-immune-rnaseq
python tests/run_unit_test.py

# 2. Run portable end-to-end workflow (fastp -> competitive STAR -> Tier-1/EIR -> plasmid screen)
snakemake --snakefile workflow/Snakefile --configfile workflow/config.yaml --cores 16

# Or build the reproducible container
docker build -t ebv-splice-immune-rnaseq:latest .
```

## Repository Structure
- `annotation/` — `NC_007605_curated_spliceosome.gtf`, `flemington_NC_007605.gtf`, `common_vector_backbones.fa`, `adapters_all_v2.fa`
- `workflow/` — Portable `Snakefile`, `config.yaml`, `samples.tsv`
- `environment.yml`, `Dockerfile` — Reproducible Conda and Docker container specifications
- `tests/` — Automated GTF and Tier-1/EIR scorer unit test suite (`run_unit_test.py`)
- `pipeline/` & `benchmark/` — Full 514-library HPC scripts and Phase 4–6 benchmark suites
- `results/` — Phase 4–6 TSV tables + `Supplementary_Tables_v5_Complete.xlsx` (S1–S14)
- `figures/` — Standalone 300-DPI v5 Figures 1–4

## Citation
Bargir UA, Madkaikar M. *A curated spliceosome reference, replicated six-way benchmark, and 514-library audit of Epstein-Barr virus transcription and study-design pitfalls in human autoimmune RNA-seq.* bioRxiv (2026).

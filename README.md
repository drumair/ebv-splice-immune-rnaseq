# ebv-splice-immune-rnaseq

**A curated spliceosome reference, replicated six-way benchmark, and 514-library audit of Epstein–Barr virus transcription and study-design pitfalls in human autoimmune RNA-seq**

* **Authors:** Umair Ahmed Bargir¹\* ([ORCID: 0000-0001-6785-8042](https://orcid.org/0000-0001-6785-8042); `drumairbargir@gmail.com`), Manisha Madkaikar¹ ([ORCID: 0000-0001-6380-3116](https://orcid.org/0000-0001-6380-3116); `madkaikarmanisha@gmail.com`)
* **Affiliation:** ¹ICMR–National Institute of Immunohaematology (ICMR-NIIH), 13th Floor, New Multistoreyed Building, KEM Hospital Campus, Parel, Mumbai-400 012, India
* **Corresponding Author:** \*Umair Ahmed Bargir (`drumairbargir@gmail.com`)
* **License:** MIT (OSI-approved; see [`LICENSE`](LICENSE))
* **Repository:** `https://github.com/drumair/ebv-splice-immune-rnaseq`
* **Zenodo Archive DOI:** [`10.5281/zenodo.24771078`](https://doi.org/10.5281/zenodo.24771078)
* **WorkflowHub DOI:** [`10.48546/workflowhub.workflow.2417.1`](https://doi.org/10.48546/workflowhub.workflow.2417.1)
* **SciCrunch RRID:** `RRID:SCR_029373`
* **ELIXIR bio.tools:** [`biotools:ebv-splice-immune-rnaseq`](https://bio.tools/ebv-splice-immune-rnaseq)

---

## Key Highlights (Technical Note — Release v1.0.0)
- **Curated 52-Junction EBV Spliceosome (`annotation/NC_007605_curated_spliceosome.gtf`):** 25 genes, 28 transcripts, 52 splice junctions restoring wild-type BART cassette `Exon 1a/II` (`146,233–146,334`, inside the 11.8 kb B95-8 deletion), `A73` (`7a–7b`), linearized `LMP2A/B` (`Exons 2–9`), `Cp/Wp/Qp EBNA`, `LMP1`, `BZLF1`, `BRLF1`, `BHRF1`, and `EBER1/2`.
- **Full-Depth 6-Way Benchmark (`results/phase6/06a_fulldepth_6way_benchmark.tsv`):** Across 10 full-depth libraries (8 EBV+ + 2 EBV-neg controls; 60 alignments), `STAR + Curated GTF` ranked #1 in canonical splice-junction recall (**2,067** SJ reads; **+43.9%** wild-type `BART Exon 1a/II` [380 vs. 264] and **+20.9%** `LMP2` [81 vs. 67] over linear RefSeq GFF3; **+48.6%** upstream exon 1→1a/II over Flemington B95-8/Raji GTF; **+14.9%** more SJs and **2.52× faster** than sequential VIRTUS-style STAR; **0/12** false positives; `BWA-MEM` = `0` SJs and `3.08×` slower).
- **5-Replicate Empirical Spike-In Detection Curves (`results/phase6/06b_replicated_titration_curves.tsv`):** 72 real-read competitive 10M-pair mixtures (`n = 5` non-overlapping replicates per dilution) quantifying a **~26× viral-load gap** between Latency III (`GM12878`) and Latency I (`Sav I`; `LOD50 ~1.3e-3`, `LOD95 ~4e-3`, 100% concordant between original and EIR/splice-refined Tier-1).
- **514-Library Clinical Immune RNA-seq Audit (`results/Supplementary_Tables_v5_Complete.xlsx`, Tables S1–S14):** Uniform QC (`uniq_map >= 50%`, identifying `GSE133028` 5.4% unique / 73.1% multimapped failure), **EIR/splice-refined Tier-1** (`14/14` EBV+ cell lines, `0/3` EBV-neg, `0/107` negative clinical lineages across `2.19B` reads, `18/18` authentic clinical positives with median `EIR = 35.4×`), strict antigen-experienced B-cell tropism (`57` paired donors: `15 vs. 0`, `q = 0.00067`), 7-strain genotyping, **8-library internal `GSE118254` plasmid proof** (`r = 0.99987`, `p = 5.21e-12`; `0` `IE1/IE2` CDS), donor-level NB GLMs (`SLE` vs `HC`: `IRR = 1.78`, `p = 0.79`), and RRMS covariate sensitivity (`Table S11`).

---

## Quickstart: 5-Second Reviewer Verification & Full Snakemake Workflow

### 1. Run Self-Contained Unit + Example-Data Tests (Zero Large Downloads)
```bash
python tests/run_unit_test.py
```
This validates:
1. `annotation/NC_007605_curated_spliceosome.gtf` (25 genes, 28 transcripts, 52 splice junctions),
2. `benchmark/06_score_nargab_benchmark.py` across 4 synthetic ground-truth cases (WT BART+ spliced, low-overhang rescue, non-BART EIR=0 artifact rejection, negative control),
3. Standalone files in `tests/example_data/` against `tests/example_data/expected_cohort_ebv_tier1_summary.tsv`.

### 2. Run Snakemake End-to-End Demo Mode (`<5` seconds)
```bash
conda env create -f environment.yml
conda activate ebv-splice-immune-rnaseq

snakemake --snakefile workflow/Snakefile --configfile workflow/config_demo.yaml --cores 2
diff -u tests/example_data/expected_cohort_ebv_tier1_summary.tsv demo_results/cohort_ebv_tier1_summary.tsv
```

### 3. Run Full Competitive Alignment & Plasmid-Screen Workflow on Real FASTQs
Populate `workflow/samples.tsv` and reference paths in `workflow/config.yaml` (`mode: "full"`), then run:
```bash
snakemake --snakefile workflow/Snakefile --configfile workflow/config.yaml --cores 16
```
Or build and run via Docker:
```bash
docker build -t ebv-splice-immune-rnaseq:latest .
docker run --rm -v "$PWD":/work -w /work ebv-splice-immune-rnaseq:latest \
    --configfile workflow/config_demo.yaml --cores 2
```

---

## Repository Structure
- `annotation/` — `NC_007605_curated_spliceosome.gtf`, `flemington_NC_007605.gtf`, `common_vector_backbones.fa`, `adapters_all_v2.fa`
- `workflow/` — Portable `Snakefile` (supporting `mode: full` and `mode: demo`), `config.yaml`, `config_demo.yaml`, `samples.tsv`, `samples_demo.tsv`
- `tests/` — Automated test suite (`run_unit_test.py`) + standalone test input/output data (`tests/example_data/`)
- `environment.yml`, `Dockerfile`, `.github/workflows/ci.yml` — Pinned Conda environment, Docker container, and automated GitHub Actions CI
- `CITATION.cff` — Machine-readable citation metadata (Zenodo & WorkflowHub compatible)
- `pipeline/` & `benchmark/` — Full 514-library HPC scripts and Phase 4–6 benchmark suites
- `results/` — Phase 4–6 TSV tables + `Supplementary_Tables_v5_Complete.xlsx` (S1–S14)
- `figures/` — Standalone 300-DPI v5 Figures 1–4

## Citation
Bargir UA, Madkaikar M. *A curated spliceosome reference, replicated six-way benchmark, and 514-library audit of Epstein–Barr virus transcription and study-design pitfalls in human autoimmune RNA-seq.* bioRxiv (2026). See [`CITATION.cff`](CITATION.cff).

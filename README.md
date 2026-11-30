# ebv-splice-immune-rnaseq

**A curated spliceosome reference, in silico titration benchmark, and 514-library audit of Epstein-Barr virus transcript detection and authentication in human immune RNA-seq**

**Authors:** Umair Ahmed Bargir¹, Manisha Madkaikar¹*  
**Affiliation:** ¹ICMR–National Institute of Immunohaematology (ICMR-NIIH), Mumbai, India  

---

## Overview
This repository provides the curated 52-junction Epstein-Barr virus (EBV; `NC_007605.1`) spliceosome annotation, competitive human-plus-virome alignment workflow, ground-truth real-read spike-in titration benchmark (`STAR + Curated GTF` vs. `STAR + RefSeq GFF3` vs. `STAR + No EBV GTF` vs. `BWA-MEM`), multi-strain genotyping scripts, plasmid backbone forensics, and complete 514-library benchmark tables accompanying our preprint.

### Key Highlights
- **Curated 52-Junction EBV Spliceosome (`annotation/NC_007605_curated_spliceosome.gtf`):** Encodes canonical `RPMS1`, `A73` (`Exon 7a→7b`), wild-type `BART` cassette `Exon 1a/II` (`146,233–146,334`, located inside the 11.8 kb `B95-8` deletion), split-origin circular `LMP2A/LMP2B`, `Cp/Wp/Qp EBNA`, `LMP1`, `BZLF1`, `BRLF1`, `BHRF1`, and `EBER1/2`.
- **Ground-Truth In Silico Spike-In Benchmark (`benchmark/04_insilico_spikein_benchmark.sh`):** 52 competitive alignments (`13` real-read mixtures × `4` pipelines) demonstrating `0/8` false positives at `f = 0`, a **~26× viral-fragment-load gap** between Latency III (`GM12878`) and Latency I (`Sav I`) (5–50× on the tested spike-in grid), complete splice failure of unspliced `BWA-MEM` (`0/15`), and `+36%` canonical splice-read recovery over unannotated `STAR`.
- **514-Library Immune RNA-seq Audit (`results/Supplementary_Tables_v4_Complete.xlsx`):** 496 primary clinical libraries across 11 GEO series (`423` passing `uniq_map >= 50%` QC; transparently identifying `GSE133028`'s `5.4%` unique / `73.1%` multimapping failure) + 18 standardized cell-line benchmarks.
- **Multi-Layer Authentication & Artifact Forensics:**
  - `0/107` Tier-1 positives across QC-passing naive B, `CD4+` T, and `CD14+` monocyte libraries (`2.19B` uniquely mapped reads; one-sided 95% upper bound `2.76%`).
  - Strict antigen-experienced B-cell tropism across `57` QC-passing paired donors (`15 vs. 0` total EBV, `sign p = 6.10e-5`, `BH-FDR q = 0.00067`; `11 vs. 0` BART exonic, `q = 0.0037`).
  - `BART` exon-to-intron density ratios (`EIR` median 35.4×, range 5.9–106.1× in 18/19 Tier-1+ libraries), `7/7` sense-strand concordance in stranded PBMCs (`p = 0.0156`), 7-strain EBV genotyping (`7–46` fixed SNV differences in high-depth clinical hits), and direct plasmid backbone proof (`18,068` `pUC19/pEGFP/SV40` reads, `0` `IE1/IE2` CDS) explaining `GSE118254` `HCMV` decoy hits.
  - Donor-level Negative Binomial GLMs with depth offsets (`SLE` vs. `HC`: `IRR = 1.78`, `p = 0.79`) and B-cell subset-composition null calibration for unfractionated RRMS host modules.

---

## Repository Structure
```text
ebv-splice-immune-rnaseq/
├── annotation/
│   ├── NC_007605_curated_spliceosome.gtf   # 25 genes, 28 transcripts, 52 splice junctions
│   ├── adapters_all_v2.fa                  # Illumina, Nextera, SMART-seq TSO/ISPCR, MGI adapters
│   └── common_vector_backbones.fa          # pUC19, pEGFP-C1/N1, SV40 backbone screening panel
├── metadata/
│   ├── master_metadata_514.tsv             # Complete curated GEO/SRA metadata for all 514 libraries
│   ├── phase2_realign_30pilots.tsv
│   └── phase3_expansion_150.tsv
├── pipeline/                               # Harmonized competitive STAR alignment & audit workflow
├── benchmark/                              # Spike-in titration, 7-strain genotyping, plasmid test, NB GLMs
├── results/                                # Summary TSV tables + Supplementary_Tables_v4_Complete.xlsx
├── figures/                                # Standalone 300-DPI Figures 1-4
├── LICENSE                                 # MIT License
└── README.md
```

## Revision 1 (post-review)
See [`docs/REVISION_NOTES.md`](docs/REVISION_NOTES.md). New/changed items: `benchmark/05_rigorous_stats_and_host_nulls.py` (adds SE/CI, sensitivity adjustments and effect sizes; writes `results/05b_rrms_adjustment_sensitivity.tsv`), `benchmark/06_recompute_manuscript_numbers.py` (reproduces EIR counts, Fig. 2A denominators, paired effect sizes, donor aggregation, HCMV accounting from `results/`), and `benchmark/06_fig3_fulldepth_sashimi.py` (full-depth Figure 3, run on the HPC where `bam/` lives; output in `figures/`).

## Software Requirements
- `STAR >= 2.7.9a`, `fastp >= 0.21.0`, `samtools >= 1.3.1`, `bwa >= 0.7.17`, `sra-toolkit >= 2.10.9`
- `Python >= 3.8` (`pandas`, `numpy`, `scipy`, `matplotlib`)

## Quickstart
1. Concatenate `GRCh38.primary_assembly.genome.fa`, `NC_007605.1`, decoy herpesvirus genomes (`NC_001806.2`, `NC_001798.2`, `NC_001348.1`, `NC_006273.2`, `NC_001664.4`, `NC_000898.1`, `NC_001716.2`, `NC_009333.1`), and `NC_001422.1` (`PhiX174`) into `ref/host_virus.fa`.
2. Append `annotation/NC_007605_curated_spliceosome.gtf` to `gencode.v50.primary_assembly.annotation.gtf` and index with `pipeline/step1_index_and_tools.pbs`.
3. Align samples with `pipeline/run_sample_v2.sh` and run authentication/benchmark suites in `benchmark/`.

## Portable Snakemake Workflow & Container (NARGAB / GigaScience Packaging)
```bash
# 1. Create Conda environment & run 2-second unit test suite
conda env create -f environment.yml
conda activate ebv-splice-immune-rnaseq
python tests/run_unit_test.py

# 2. Run portable end-to-end workflow (alignment + Tier-1/EIR scoring + plasmid screen)
snakemake --snakefile workflow/Snakefile --configfile workflow/config.yaml --cores 16

# Or build the reproducible container image
docker build -t ebv-splice-immune-rnaseq:latest .
```

## Citation
Bargir UA, Madkaikar M. *A curated spliceosome reference, in silico titration benchmark, and 514-library audit of Epstein-Barr virus transcript detection and authentication in human immune RNA-seq.* bioRxiv (2026).

# Revision 1 notes

Changes made after an external review of the preprint draft (all numbers are reproducible from `results/` with `benchmark/06_recompute_manuscript_numbers.py`).

* **EIR definition** corrected to the lengths actually used in the code (BART exons 4.091 kb; remaining BART-locus sequence 18.089 kb; zero-intron multiplier 8.843). Reported EIR values were already computed with these constants; only the Methods text was wrong.
* **Spike-in design** now lists all 13 mixtures with their recipient background (Sav I and Mutu III into CA46; GM12878 into ST486) and Table 2 shows every mixture. Library chemistry of donor and recipient libraries was checked in ENA/GEO (all poly(A)).
* **~25-fold claim** reframed as a 25.9-fold viral-load ratio (71,276 vs 2,747 fragments per 10M pairs) that corresponds to a 5-50-fold shift on the discrete grid.
* **Curated GTF vs RefSeq GFF3**: the two tie at 10M pairs because the distinguishing junctions were not sampled; text now says so explicitly.
* **Table 3** shows all m = 11 BH-FDR tests; labels corrected from 44 to 43 donors; naive pooled ratio recomputed on the same 43 donors (6.22x, not 6.48x).
* **HCMV accounting** corrected (37,261 fragments before and 22,284 after de-duplication; one library outside GSE118254 reaches >=3 fragments).
* **References** updated (GSE221623, GSE344578, GSE235658, GSE251872; AG876 and the NC_007605 composite reference separated); VIRTUS, UTS/UCDS and long-read atlases are now cited.
* **RRMS host-module adjustment**: the ~61% attenuation occurs only with the six-marker OLS model (7 parameters, 12 df); CD27+IGHD-only and PC1 adjustments leave the LMP1/NF-kB shift essentially unchanged (+0.381, +0.371). The EBNA2/APC module contains CD27 and ITGAX, so its adjusted estimates are partly circular. Full table: `results/05b_rrms_adjustment_sensitivity.tsv` (Supplementary Table S11).
* **Figure 3** regenerated from full-depth alignments (adds GSM5351083, MS032 and an LMP2 panel).
* **Exon 1a/II recovery** restated to the three cohorts with >=10 bp overhang; the SLE-1 read has a 7 bp overhang.

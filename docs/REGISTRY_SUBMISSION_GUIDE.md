# Registry Submission Guide (*GigaScience* Technical Note Compliance)

This guide contains exact, copy-paste-ready metadata for registering **`ebv-splice-immune-rnaseq`** across the four open-science registries required or recommended by ***GigaScience* Technical Notes**:
1. **GitHub & Zenodo** (public repository + permanent archival DOI for release `v1.0.0`)
2. **SciCrunch / RRID Portal** (`RRID:SCR_XXXXXX` — required for *GigaScience* Technical Notes)
3. **ELIXIR bio.tools** (`biotools:ebv-splice-immune-rnaseq` with EDAM ontology annotations)
4. **WorkflowHub** (FAIR Snakemake workflow registry + DOI)

Complete these steps **in order** (Steps 1 → 4 take ~15 minutes total), then paste the assigned IDs into the `Availability of Supporting Source Code and Requirements` section of the manuscript before submitting to *GigaScience*.

---

## Step 1: Publish on GitHub & Mint Zenodo DOI (`v1.0.0`)

1. Sign in to GitHub (`https://github.com/drumair`) and create a **public** empty repository named **`ebv-splice-immune-rnaseq`** (do **not** initialize with README or License; both already exist locally).
2. Push your local repository from PowerShell:
   ```powershell
   cd "G:\My Drive\Publication\EBV_RNA_seq\ebv-splice-immune-rnaseq"
   git remote add origin https://github.com/drumair/ebv-splice-immune-rnaseq.git
   git push -u origin main
   ```
3. Verify the green **GitHub Actions CI** check (`CI — Unit Tests & Snakemake Demo`) passes under the **Actions** tab.
4. Go to **Zenodo** (`https://zenodo.org`), sign in with your GitHub account, navigate to **Account → GitHub**, flip the toggle **ON** for `drumair/ebv-splice-immune-rnaseq`.
5. Return to GitHub → **Releases → Draft a new release**:
   * **Tag:** `v1.0.0`
   * **Release title:** `v1.0.0 — GigaScience Technical Note Release (Curated 52-Junction EBV Spliceosome GTF, Snakemake Workflow, and 514-Library Benchmark)`
   * Click **Publish release**. Zenodo automatically reads `CITATION.cff` and mints a permanent DOI (e.g., `10.5281/zenodo.XXXXXXX`) within ~2 minutes.

---

## Step 2: Register on SciCrunch to Obtain an RRID (`RRID:SCR_XXXXXX`)

1. Go to the Resource Identification Portal:
   * Search first (avoid duplicates): `https://rrid.site` → select **Tools** → search `ebv-splice-immune-rnaseq`.
   * Submit new resource: `https://rrid.site/about/resource?form=Resource&rel=1&resource_suggestion` (or `https://scicrunch.org/resources` → **Add a resource**).
2. Copy-paste the fields below verbatim:
   * **Resource Name:** `ebv-splice-immune-rnaseq`
   * **Abbreviation / Synonyms:** `EBV-Splice-Immune-RNAseq; NC_007605 curated spliceosome`
   * **Resource URL:** `https://github.com/drumair/ebv-splice-immune-rnaseq`
   * **Resource Type:** `software resource` / `data analysis software` / `workflow`
   * **Description:**
     > Competitive splice-aware Snakemake/Docker workflow and curated 52-junction Epstein–Barr virus (NC_007605.1) spliceosome GTF restoring wild-type BART cassette exon 1a/II (inside the 11.8 kb B95-8 deletion) and linearized LMP2 exons 2–9 for ultra-low-abundance viral transcript detection in human immune RNA-seq. Includes exon-intron ratio (EIR) and splice-junction authentication (EIR/splice-refined Tier-1 calling), BWA-MEM mammalian expression-plasmid artifact screening, a 6-way benchmark, 5-replicate empirical spike-in titration curves, and a 514-library clinical autoimmune audit.
   * **License:** `MIT License`
   * **Keywords:** `Epstein-Barr virus, RNA-seq, viral spliceosome, BART, RPMS1, Snakemake, autoimmune B cells, bioinformatics workflow`
   * **Contact / Corresponding Author:** `Umair Ahmed Bargir (drumairbargir@gmail.com; ORCID: 0000-0001-6785-8042)`
   * **Defining Citation / Preprint DOI:** *(Paste your bioRxiv DOI once posted)*
3. Submit the form. SciCrunch curators typically issue `RRID:SCR_XXXXXX` within 2–5 business days. Once approved, click **"Cite This"** on the SciCrunch page and copy `RRID:SCR_XXXXXX` into both `Methods` and `Availability of Supporting Source Code and Requirements`.

---

## Step 3: Register on ELIXIR bio.tools (`biotools:ebv-splice-immune-rnaseq`)

1. Sign in or create an account at `https://bio.tools` (you can sign in via ORCID `0000-0001-6785-8042`) and click **Add Tool**.
2. Copy-paste the exact fields and **EDAM Ontology** terms:
   * **Name:** `ebv-splice-immune-rnaseq`
   * **bio.tools ID (`biotoolsID`):** `ebv-splice-immune-rnaseq`
   * **Homepage:** `https://github.com/drumair/ebv-splice-immune-rnaseq`
   * **Description:**
     > Curated 52-junction Epstein–Barr virus (NC_007605.1) spliceosome GTF and portable Snakemake/Docker workflow for competitive splice-aware EBV transcript detection, BART exon-intron ratio (EIR) authentication, and mammalian expression-plasmid artifact screening in human immune RNA-seq.
   * **Tool type:** `Workflow`, `Command-line tool`
   * **Version:** `1.0.0`
   * **Operating system:** `Linux`
   * **Programming language:** `Python`, `Shell`
   * **License:** `MIT`
   * **Maturity:** `Mature`
   * **Cost:** `Free of charge`
   * **Accessibility:** `Open access`
   * **EDAM Topics (select from dropdown):**
     * `RNA-Seq` (`http://edamontology.org/topic_3170`)
     * `Virology` (`http://edamontology.org/topic_0781`)
     * `Immunology` (`http://edamontology.org/topic_0804`)
     * `RNA splicing` (`http://edamontology.org/topic_3320`)
     * `Workflows` (`http://edamontology.org/topic_0769`)
   * **EDAM Function / Operations:**
     * `RNA-Seq analysis` (`http://edamontology.org/operation_3680`)
     * `Read mapping` (`http://edamontology.org/operation_3198`)
     * `Splice transcript prediction` / `Splicing model analysis` (`http://edamontology.org/operation_2499`)
     * `Sequencing quality control` (`http://edamontology.org/operation_3218`)
   * **EDAM Inputs:**
     * `Sequence reads` (`data_2975`) in `FASTQ` (`format_1930`)
     * `Sequence features` (`data_1255`) in `GTF` (`format_2306`)
     * `Nucleic acid sequence` (`data_2977`) in `FASTA` (`format_1929`)
   * **EDAM Outputs:**
     * `Sequence alignment` (`data_0863`) in `SAM` (`format_2573`)
     * `Report` (`data_2048`) in `TSV` (`format_3475`)
   * **Links:**
     * Repository: `https://github.com/drumair/ebv-splice-immune-rnaseq`
     * Issue tracker: `https://github.com/drumair/ebv-splice-immune-rnaseq/issues`
     * Documentation: `https://github.com/drumair/ebv-splice-immune-rnaseq#readme`
   * **Credits:**
     * **Umair Ahmed Bargir** — Roles: `Primary contact`, `Developer`, `Maintainer` — Email: `drumairbargir@gmail.com` — ORCID: `https://orcid.org/0000-0001-6785-8042`
     * **Manisha Madkaikar** — Roles: `Contributor` — Email: `madkaikarmanisha@gmail.com` — ORCID: `https://orcid.org/0000-0001-6380-3116`
     * **ICMR–National Institute of Immunohaematology (ICMR-NIIH)** — Type: `Institute`
   * **Publication:** *(Link bioRxiv DOI once posted)*

---

## Step 4: Register the Snakemake Workflow on WorkflowHub (`https://workflowhub.eu`)

1. Sign in to **WorkflowHub** (`https://workflowhub.eu`) using ORCID (`0000-0001-6785-8042`).
2. Click **Create → Workflow → Import a Git repository**.
3. Enter:
   * **Git Repository URL:** `https://github.com/drumair/ebv-splice-immune-rnaseq`
   * **Branch / Tag:** `v1.0.0` (or `main`)
   * **Workflow Type:** `Snakemake`
   * **Main workflow file:** `workflow/Snakefile`
   * **Configuration / Demo file:** `workflow/config_demo.yaml`
   * **License:** `MIT`
   * **Creators:** Umair Ahmed Bargir (`0000-0001-6785-8042`) & Manisha Madkaikar (`0000-0001-6380-3116`) — automatically imported if `CITATION.cff` is detected!
   * **Tags / EDAM Topics:** `RNA-Seq`, `Virology`, `Immunology`, `Epstein-Barr virus`, `Snakemake`, `BART`
4. Publish the workflow and click **Manage → Generate a DOI** to obtain a permanent **WorkflowHub DOI** (e.g., `10.48546/workflowhub.workflow.XXXX.1`).

---

## Final Step: Drop Your 4 IDs into the Manuscript
Once you have:
- `Zenodo DOI`: `10.5281/zenodo._______`
- `SciCrunch RRID`: `RRID:SCR_______`
- `bio.tools ID`: `biotools:ebv-splice-immune-rnaseq`
- `WorkflowHub DOI`: `10.48546/workflowhub.workflow._______`

Replace the corresponding placeholders in the **`Availability of Supporting Source Code and Requirements`** section of `EBV_BART_manuscript_v6_GigaScience_TechnicalNote.docx` (and `README.md`), re-export PDF if needed, and submit to *GigaScience* as a **Technical Note**.

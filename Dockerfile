FROM condaforge/mambaforge:24.3.0-0

LABEL org.opencontainers.image.title="ebv-splice-immune-rnaseq" \
      org.opencontainers.image.description="Competitive splice-aware EBV transcript detection, BART EIR/junction authentication, and plasmid-artifact screening for human immune RNA-seq" \
      org.opencontainers.image.authors="Umair Ahmed Bargir <drumairbargir@gmail.com>, Manisha Madkaikar <madkaikarmanisha@gmail.com> (ICMR-NIIH)" \
      org.opencontainers.image.source="https://github.com/drumair/ebv-splice-immune-rnaseq" \
      org.opencontainers.image.licenses="MIT"

WORKDIR /opt/ebv-splice-immune-rnaseq

COPY environment.yml .
RUN mamba env create -f environment.yml && mamba clean -afy

ENV PATH=/opt/conda/envs/ebv-splice-immune-rnaseq/bin:$PATH

COPY annotation/ annotation/
COPY workflow/ workflow/
COPY benchmark/ benchmark/
COPY pipeline/ pipeline/
COPY tests/ tests/
COPY CITATION.cff README.md LICENSE ./
COPY docs/ docs/

RUN python tests/run_unit_test.py

ENTRYPOINT ["snakemake", "--snakefile", "workflow/Snakefile"]

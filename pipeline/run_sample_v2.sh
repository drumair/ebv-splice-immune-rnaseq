#!/bin/bash
# Universal Harmonized Worker (Phase 2 Pilots + Phase 3 Cohort Expansion)
# Supports PAIRED & SINGLE layouts, optional spot cap for cell lines, zero cat waste,
# comprehensive SMART-seq TSO/Nextera/Illumina/MGI adapter trimming, STAR 2-pass against
# curated EBV spliceosome index (idx_host_ebv_v2), viral BAM extraction, and TRUST4 BCR rescue.

set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:$HOME/.local/bin:$PATH

GSE="$1"
GSM="$2"
RUNS_CSV="$3"
LAYOUT="${4:-PAIRED}"
MAX_SPOTS="${5:-0}"
THREADS="${THREADS:-8}"

WORKDIR="/home/umair/ebv"
cd "${WORKDIR}"
mkdir -p bam logs trust4

SAMPLE="${GSE}_${GSM}"
FINAL_BAI="bam/${SAMPLE}.ebv_viral.bam.bai"

if [ -s "${FINAL_BAI}" ] && [ -s "bam/${SAMPLE}.ReadsPerGene.out.tab" ]; then
    echo "[SKIP] ${SAMPLE} already completed."
    exit 0
fi

FQ_DIR="${WORKDIR}/fq_${SAMPLE}"
STAR_DIR="${WORKDIR}/star_${SAMPLE}"

cleanup() {
    rm -rf "${FQ_DIR}" "${STAR_DIR}"
}
trap cleanup EXIT

rm -rf "${FQ_DIR}" "${STAR_DIR}"
mkdir -p "${FQ_DIR}" "${STAR_DIR}"

echo "[START] $(date) | ${SAMPLE} | runs=${RUNS_CSV} | layout=${LAYOUT} | cap=${MAX_SPOTS} | threads=${THREADS}"

# 1. Download FASTQ(s) with 4-attempt retry
IFS=',' read -r -a RUN_ARR <<< "${RUNS_CSV}"
for RUN in "${RUN_ARR[@]}"; do
    OK=0
    for ATT in 1 2 3 4; do
        rm -f "${FQ_DIR}/${RUN}"*.fastq
        if [ "${MAX_SPOTS}" -gt 0 ] 2>/dev/null; then
            if fastq-dump --split-files -X "${MAX_SPOTS}" -O "${FQ_DIR}" "${RUN}" >> "logs/dump_${SAMPLE}.log" 2>&1; then
                OK=1; break
            fi
        else
            if fastq-dump --split-files -O "${FQ_DIR}" "${RUN}" >> "logs/dump_${SAMPLE}.log" 2>&1; then
                OK=1; break
            fi
        fi
        echo "Retry ${ATT} for ${RUN} after 20s..." >> "logs/dump_${SAMPLE}.log"
        sleep 20
    done
    if [ "${OK}" -ne 1 ]; then
        echo "[FAIL] fastq-dump failed for ${SAMPLE} (${RUN})"
        exit 2
    fi
done

# 2. Consolidate multi-run FASTQs WITHOUT duplicating single-run files
N_RUNS="${#RUN_ARR[@]}"
FIRST_RUN="${RUN_ARR[0]}"

if [ "${N_RUNS}" -eq 1 ]; then
    if [ -s "${FQ_DIR}/${FIRST_RUN}_1.fastq" ] && [ -s "${FQ_DIR}/${FIRST_RUN}_2.fastq" ]; then
        PE=1
        mv "${FQ_DIR}/${FIRST_RUN}_1.fastq" "${FQ_DIR}/raw_1.fastq"
        mv "${FQ_DIR}/${FIRST_RUN}_2.fastq" "${FQ_DIR}/raw_2.fastq"
    elif [ -s "${FQ_DIR}/${FIRST_RUN}_1.fastq" ]; then
        PE=0
        mv "${FQ_DIR}/${FIRST_RUN}_1.fastq" "${FQ_DIR}/raw_1.fastq"
    elif [ -s "${FQ_DIR}/${FIRST_RUN}.fastq" ]; then
        PE=0
        mv "${FQ_DIR}/${FIRST_RUN}.fastq" "${FQ_DIR}/raw_1.fastq"
    else
        echo "[FAIL] No FASTQ output found for ${SAMPLE}"
        exit 3
    fi
else
    if [ -s "${FQ_DIR}/${FIRST_RUN}_2.fastq" ]; then
        PE=1
        cat "${FQ_DIR}"/*_1.fastq > "${FQ_DIR}/raw_1.fastq"
        cat "${FQ_DIR}"/*_2.fastq > "${FQ_DIR}/raw_2.fastq"
        rm -f "${FQ_DIR}"/SRR*_*.fastq "${FQ_DIR}"/ERR*_*.fastq "${FQ_DIR}"/DRR*_*.fastq
    else
        PE=0
        cat "${FQ_DIR}"/*.fastq > "${FQ_DIR}/raw_1.fastq"
        find "${FQ_DIR}" -maxdepth 1 -name "*.fastq" ! -name "raw_1.fastq" -delete
    fi
fi

# 3. Adapter & TSO trimming via fastp
if [ "${PE}" -eq 1 ]; then
    fastp -w "${THREADS}" \
          -i "${FQ_DIR}/raw_1.fastq" -I "${FQ_DIR}/raw_2.fastq" \
          -o "${FQ_DIR}/trim_1.fastq" -O "${FQ_DIR}/trim_2.fastq" \
          --adapter_fasta "${WORKDIR}/hpc_phase2/adapters_all_v2.fa" \
          --trim_poly_g --trim_poly_x --length_required 35 \
          --json "logs/fastp_${SAMPLE}.json" --html "logs/fastp_${SAMPLE}.html" \
          >> "logs/fastp_${SAMPLE}.log" 2>&1
    rm -f "${FQ_DIR}/raw_1.fastq" "${FQ_DIR}/raw_2.fastq"
    STAR_IN=("${FQ_DIR}/trim_1.fastq" "${FQ_DIR}/trim_2.fastq")
else
    fastp -w "${THREADS}" \
          -i "${FQ_DIR}/raw_1.fastq" \
          -o "${FQ_DIR}/trim_1.fastq" \
          --adapter_fasta "${WORKDIR}/hpc_phase2/adapters_all_v2.fa" \
          --trim_poly_g --trim_poly_x --length_required 35 \
          --json "logs/fastp_${SAMPLE}.json" --html "logs/fastp_${SAMPLE}.html" \
          >> "logs/fastp_${SAMPLE}.log" 2>&1
    rm -f "${FQ_DIR}/raw_1.fastq"
    STAR_IN=("${FQ_DIR}/trim_1.fastq")
fi

# 4. Competitive Host + Virus + Decoy Alignment via STAR 2-pass
IDX_DIR="${WORKDIR}/ref/idx_host_ebv_v2"
if [ ! -f "${IDX_DIR}/SA" ]; then
    echo "WARNING: idx_host_ebv_v2 missing, falling back to idx_host_ebv"
    IDX_DIR="${WORKDIR}/ref/idx_host_ebv"
fi

STAR --runThreadN "${THREADS}" \
     --genomeDir "${IDX_DIR}" \
     --readFilesIn "${STAR_IN[@]}" \
     --twopassMode Basic \
     --alignSJDBoverhangMin 3 \
     --alignSJoverhangMin 8 \
     --outFilterMultimapNmax 20 \
     --outFilterMismatchNoverReadLmax 0.06 \
     --chimSegmentMin 15 \
     --chimJunctionOverhangMin 15 \
     --chimOutType Junctions \
     --quantMode GeneCounts \
     --outSAMtype BAM SortedByCoordinate \
     --outSAMattributes NH HI AS nM NM MD \
     --outSAMunmapped Within \
     --outFileNamePrefix "${STAR_DIR}/" \
     >> "logs/star_${SAMPLE}.log" 2>&1

# Remove trimmed FASTQs immediately to free disk
rm -rf "${FQ_DIR}"

SORTED_BAM="${STAR_DIR}/Aligned.sortedByCoord.out.bam"
samtools index "${SORTED_BAM}"

# 5. Extract Viral & Decoy Contigs BAM
VIR_CONTIGS=$(tr '\n' ' ' < "${WORKDIR}/ref/virus_contigs.txt")
samtools view -b "${SORTED_BAM}" ${VIR_CONTIGS} > "bam/${SAMPLE}.ebv_viral.bam.tmp"
mv "bam/${SAMPLE}.ebv_viral.bam.tmp" "bam/${SAMPLE}.ebv_viral.bam"
samtools index "bam/${SAMPLE}.ebv_viral.bam"

# Copy permanent lightweight STAR tables
cp "${STAR_DIR}/Log.final.out" "bam/${SAMPLE}.Log.final.out"
cp "${STAR_DIR}/ReadsPerGene.out.tab" "bam/${SAMPLE}.ReadsPerGene.out.tab"
cp "${STAR_DIR}/SJ.out.tab" "bam/${SAMPLE}.SJ.out.tab"
if [ -f "${STAR_DIR}/Chimeric.out.junction" ]; then
    cp "${STAR_DIR}/Chimeric.out.junction" "bam/${SAMPLE}.Chimeric.out.junction"
fi

# 6. Run TRUST4 BCR/TCR Repertoire Assembly (if compiled and B/T-cell sample)
if [ -x "${WORKDIR}/tools/TRUST4/run-trust4" ] && [ -f "${WORKDIR}/tools/TRUST4/hg38_bcrtcr.fa" ]; then
    if [ ! -s "trust4/${SAMPLE}_report.tsv" ]; then
        "${WORKDIR}/tools/TRUST4/run-trust4" \
            -b "${SORTED_BAM}" \
            -f "${WORKDIR}/tools/TRUST4/hg38_bcrtcr.fa" \
            --ref "${WORKDIR}/tools/TRUST4/human_IMGT+C.fa" \
            -t "${THREADS}" \
            -o "trust4/${SAMPLE}" >> "logs/trust4_${SAMPLE}.log" 2>&1 || true
        # Keep compact report/cdr3/airr tables, remove bulky intermediate fastq/fa
        rm -f "trust4/${SAMPLE}_toassemble"* "trust4/${SAMPLE}_assembled_reads.fa" "trust4/${SAMPLE}_raw.out" 2>/dev/null || true
    fi
fi

# Cleanup STAR temp dir (including multi-GB host BAM) via EXIT trap
echo "SUCCESS $(date +%Y-%m-%dT%H:%M:%S) ${SAMPLE}" >> "logs/phase2_3_progress.log"
echo "[DONE] $(date) | ${SAMPLE}"

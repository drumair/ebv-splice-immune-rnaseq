#!/bin/bash
# Phase 6B (NARGAB / GigaScience Upgrade): Replicated In Silico Spike-In Titration Curves
# Runs n = 5 independent non-overlapping real-read subsampling replicates per dilution
# across Sav I (Lat I), Mutu III (Mod Lat III), and GM12878 (Lat III) spiked into 10M-pair
# EBV-negative CA46/ST486 backgrounds, aligned competitively with STAR + Curated 52-Junction GTF.
# Uses --outStd SAM streaming directly into EBV-contig filtering (compatible with LoadAndKeep,
# zero large BAM disk I/O, zero BAM-sort RAM overhead).
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:/opt/apps/bwa-0.7.17:$HOME/.local/bin:$PATH

cd /home/umair/ebv
THREADS="${THREADS:-16}"
TMP="/home/umair/ebv/tmp_phase6b"
mkdir -p phase6_results logs "${TMP}/fq" "${TMP}/out"

SHM_LOADED=0
cleanup() {
    if [ "${SHM_LOADED}" -eq 1 ]; then
        STAR --genomeLoad Remove --genomeDir ref/idx_host_ebv_v2 --outFileNamePrefix "${TMP}/shm_rm_" >/dev/null 2>&1 || true
    fi
    rm -rf "${TMP}"
}
trap cleanup EXIT

RES_TSV="phase6_results/06b_replicated_titration_curves.tsv"
if [ ! -f "${RES_TSV}" ]; then
    python hpc_phase6_nargab/06_score_nargab_benchmark.py --header > "${RES_TSV}"
fi

already_done() {
    awk -F'\t' -v l="$1" 'NR>1 && $1==l {found=1} END{exit !found}' "${RES_TSV}"
}

fetch_srr() {
    local SRR="$1"
    local CAP="$2"
    local OUTDIR="$3"
    local ATTEMPT=1
    while [ "${ATTEMPT}" -le 3 ]; do
        rm -f "${OUTDIR}/${SRR}"*.fastq
        if fastq-dump --split-files -X "${CAP}" -O "${OUTDIR}" "${SRR}" >> logs/phase6b_dump.log 2>&1; then
            return 0
        fi
        echo "  [WARN] fastq-dump retry ${ATTEMPT} for ${SRR}..."
        sleep 15
        ATTEMPT=$((ATTEMPT + 1))
    done
    return 1
}

# Check /dev/shm capacity to safely decide LoadAndKeep vs NoSharedMemory
SHM_GB=$(df -BG /dev/shm | awk 'NR==2 {gsub("G",""); print $4}')
echo "Available /dev/shm: ${SHM_GB} GB"
if [ "${SHM_GB}" -ge 45 ]; then
    if STAR --genomeLoad LoadAndExit --genomeDir ref/idx_host_ebv_v2 --outFileNamePrefix "${TMP}/shm_load_" >> logs/phase6b_star.log 2>&1; then
        GENOME_LOAD="LoadAndKeep"
        SHM_LOADED=1
        echo "STAR index pre-loaded into /dev/shm (LoadAndKeep)."
    else
        GENOME_LOAD="NoSharedMemory"
        echo "LoadAndExit declined by OS; falling back cleanly to NoSharedMemory."
    fi
else
    GENOME_LOAD="NoSharedMemory"
    echo "Using NoSharedMemory (/dev/shm < 45 GB)."
fi

echo "=== [6B.1] Fetching Donor Pools (2M PE each) & Negative Backgrounds (10M PE each) ==="
date
for SPEC in "CA46:SRR8616193:10000000" "ST486:SRR8615373:10000000" \
            "SavI:SRR7474082:2000000" "MutuIII:SRR7474083:2000000" "GM12878:SRR22950336:2000000"; do
    NAME="${SPEC%%:*}"; REST="${SPEC#*:}"
    SRR="${REST%%:*}"; MAXN="${REST##*:}"
    echo "  Fetching ${NAME} (${SRR}, ${MAXN} pairs)..."
    fetch_srr "${SRR}" "${MAXN}" "${TMP}/fq"
    fastp -w 16 -i "${TMP}/fq/${SRR}_1.fastq" -I "${TMP}/fq/${SRR}_2.fastq" \
          -o "${TMP}/fq/${NAME}_1.fq" -O "${TMP}/fq/${NAME}_2.fq" \
          --trim_poly_g --trim_poly_x --length_required 35 \
          --json /dev/null --html /dev/null >> logs/phase6b_fastp.log 2>&1
    rm -f "${TMP}/fq/${SRR}"*.fastq
done

# Non-overlapping deterministic slice helper (5 independent slices of up to 100k pairs inside 2M pool)
make_rep_mix() {
    local BG="$1"
    local SPK="$2"
    local N_SPK="$3"
    local REP="$4"
    local OUT_P="$5"
    local N_BG=$((10000000 - N_SPK))
    local L_BG=$((N_BG * 4))
    local START_PAIR=$(( (REP - 1) * 200000 ))
    local START_LINE=$(( START_PAIR * 4 + 1 ))
    local END_LINE=$(( (START_PAIR + N_SPK) * 4 ))
    cat <(head -n "${L_BG}" "${TMP}/fq/${BG}_1.fq") <(sed -n "${START_LINE},${END_LINE}p" "${TMP}/fq/${SPK}_1.fq") > "${OUT_P}_1.fq"
    cat <(head -n "${L_BG}" "${TMP}/fq/${BG}_2.fq") <(sed -n "${START_LINE},${END_LINE}p" "${TMP}/fq/${SPK}_2.fq") > "${OUT_P}_2.fq"
}

run_one_star() {
    local LBL="$1"
    local FQ1="$2"
    local FQ2="$3"
    if already_done "${LBL}"; then
        echo "  [SKIP] ${LBL} already done."
        return 0
    fi
    local OD="${TMP}/out/${LBL}"
    mkdir -p "${OD}"
    local T0=$(date +%s)
    STAR --runThreadN "${THREADS}" --genomeLoad "${GENOME_LOAD}" --genomeDir ref/idx_host_ebv_v2 \
         --readFilesIn "${FQ1}" "${FQ2}" \
         --twopassMode None --alignSJDBoverhangMin 3 --alignSJoverhangMin 8 \
         --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.06 \
         --outSAMtype SAM --outStd SAM \
         --outSAMattributes NH HI AS nM NM MD \
         --outFileNamePrefix "${OD}/" 2>> logs/phase6b_star.log | \
         awk '$1 ~ /^@/ || $3 == "NC_007605.1"' > "${OD}/ebv.sam"
    local T1=$(date +%s)
    local WALL=$((T1 - T0))
    python hpc_phase6_nargab/06_score_nargab_benchmark.py "${LBL}" "STAR_CuratedGTF" "PAIRED" "${WALL}" \
           "${OD}/ebv.sam" "${OD}/SJ.out.tab" >> "${RES_TSV}"
    rm -rf "${OD}"
}

echo "=== [6B.2] Running 5 Non-Overlapping Replicates x 14 Dilutions (70 Mixtures + 2 f=0 Controls) ==="
run_one_star "Neg_CA46_f0_rep1" "${TMP}/fq/CA46_1.fq" "${TMP}/fq/CA46_2.fq"
run_one_star "Neg_ST486_f0_rep1" "${TMP}/fq/ST486_1.fq" "${TMP}/fq/ST486_2.fq"

MIXES=(
    "SavI_f5e-4:CA46:SavI:5000"
    "SavI_f1e-3:CA46:SavI:10000"
    "SavI_f2.5e-3:CA46:SavI:25000"
    "SavI_f5e-3:CA46:SavI:50000"
    "SavI_f1e-2:CA46:SavI:100000"
    "MutuIII_f1e-3:CA46:MutuIII:10000"
    "MutuIII_f2.5e-3:CA46:MutuIII:25000"
    "MutuIII_f5e-3:CA46:MutuIII:50000"
    "MutuIII_f1e-2:CA46:MutuIII:100000"
    "GM12878_f2e-5:ST486:GM12878:200"
    "GM12878_f5e-5:ST486:GM12878:500"
    "GM12878_f1e-4:ST486:GM12878:1000"
    "GM12878_f5e-4:ST486:GM12878:5000"
    "GM12878_f1e-3:ST486:GM12878:10000"
)

for MIX in "${MIXES[@]}"; do
    IFS=':' read -r BASE BG SPK NSPK <<< "${MIX}"
    for REP in 1 2 3 4 5; do
        LBL="${BASE}_rep${REP}"
        if already_done "${LBL}"; then
            echo "  [SKIP] ${LBL}"
            continue
        fi
        echo ">>> Running ${LBL} (${BG} + ${NSPK} ${SPK} pairs)..."
        make_rep_mix "${BG}" "${SPK}" "${NSPK}" "${REP}" "${TMP}/fq/mix"
        run_one_star "${LBL}" "${TMP}/fq/mix_1.fq" "${TMP}/fq/mix_2.fq"
        rm -f "${TMP}/fq/mix_1.fq" "${TMP}/fq/mix_2.fq"
    done
done

echo "=== MODULE 6B COMPLETE ==="
date
wc -l "${RES_TSV}"

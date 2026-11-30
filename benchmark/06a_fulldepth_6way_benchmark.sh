#!/bin/bash
# Phase 6A (NARGAB / GigaScience Upgrade): Full-Depth 6-Way Head-to-Head Benchmark
# Compares 6 pipelines head-to-head on 10 full-depth libraries (3 WT EBV cell lines,
# 5 clinical Tier-1+ libraries, and 2 EBV-negative controls):
#   1) STAR_CuratedGTF    : Competitive 1-pass STAR + Curated 52-junction EBV GTF (existing ref/idx_host_ebv_v2)
#   2) STAR_RefSeqGFF     : Competitive 1-pass STAR + standard linear NCBI NC_007605.1 RefSeq GFF3
#   3) STAR_FlemingtonGTF : Competitive 1-pass STAR + Flemington lab chrEBV_B95_8_Raji GTF (56 junctions; O'Grady et al. NAR 2016)
#   4) STAR_NoEBVGTF      : Competitive 1-pass STAR + GENCODE v50 only (no EBV GTF)
#   5) VIRTUS_SeqSTAR     : 2-step sequential host-subtraction STAR (human GRCh38 -> unmapped reads -> viral STAR; Yasumizu et al. 2021)
#   6) BWA_MEM            : Unspliced competitive BWA-MEM against host_virus.fa (MAPQ >= 20)
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:/opt/apps/bwa-0.7.17:$HOME/.local/bin:$PATH

cd /home/umair/ebv
THREADS="${THREADS:-16}"
TMP="/home/umair/ebv/tmp_phase6a"
mkdir -p phase6_results logs "${TMP}/fq" "${TMP}/out" "${TMP}/idx_refseq" "${TMP}/idx_flem" "${TMP}/idx_nogtf" "${TMP}/idx_human" "${TMP}/idx_virus"

cleanup() {
    rm -rf "${TMP}"
}
trap cleanup EXIT

RES_TSV="phase6_results/06a_fulldepth_6way_benchmark.tsv"
if [ ! -f "${RES_TSV}" ]; then
    python hpc_phase6_nargab/06_score_nargab_benchmark.py --header > "${RES_TSV}"
fi

already_done() {
    awk -F'\t' -v l="$1" -v m="$2" 'NR>1 && $1==l && $2==m {found=1} END{exit !found}' "${RES_TSV}"
}

fetch_srr() {
    local SRR="$1"
    local CAP="$2"
    local OUTDIR="$3"
    local ATTEMPT=1
    while [ "${ATTEMPT}" -le 3 ]; do
        rm -f "${OUTDIR}/${SRR}"*.fastq
        if [ "${CAP}" -gt 0 ]; then
            if fastq-dump --split-files -X "${CAP}" -O "${OUTDIR}" "${SRR}" >> logs/phase6a_dump.log 2>&1; then
                return 0
            fi
        else
            if fastq-dump --split-files -O "${OUTDIR}" "${SRR}" >> logs/phase6a_dump.log 2>&1; then
                return 0
            fi
        fi
        echo "  [WARN] fastq-dump attempt ${ATTEMPT} failed for ${SRR}; retrying in 15s..."
        sleep 15
        ATTEMPT=$((ATTEMPT + 1))
    done
    echo "  [ERROR] Failed to download ${SRR} after 3 attempts" >&2
    return 1
}

echo "=== [6A.1] Preparing Comparison GTFs & Temporary STAR Indexes ==="
date

# Split host_virus.fa into human-only and virus-only FASTAs for VIRTUS sequential host-subtraction
python -c '
viral = {"NC_007605.1","NC_001806.2","NC_001798.2","NC_001348.1","NC_006273.2","NC_001664.4","NC_000898.1","NC_001716.2","NC_009333.1","NC_001422.1"}
fh_h = open("tmp_phase6a/human_only.fa", "w")
fh_v = open("tmp_phase6a/virus_only.fa", "w")
cur = fh_h
nv = 0
nh = 0
with open("ref/host_virus.fa") as f:
    for line in f:
        if line.startswith(">"):
            cid = line[1:].strip().split()[0]
            if cid in viral:
                cur = fh_v; nv += 1
            else:
                cur = fh_h; nh += 1
        cur.write(line)
fh_h.close(); fh_v.close()
print("Split host_virus.fa -> human contigs:", nh, "| viral contigs:", nv)
'

# Build linear NCBI RefSeq GTF (excluding circular wrap-around >150kb)
python -c '
import re
out, tx_exons = [], {}
with open("ref/NC_007605.gff3") as f:
    for l in f:
        if l.startswith("#") or not l.strip(): continue
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] not in ("exon", "CDS"): continue
        s, e, st, attr = int(p[3]), int(p[4]), p[6], p[8]
        if s > e: continue
        m = re.search(r"Parent=([^;]+)", attr)
        tid = m.group(1) if m else ("feat_%d_%d" % (s, e))
        tx_exons.setdefault((tid, st), []).append((s, e))
for (tid, st), exs in tx_exons.items():
    exs = sorted(set(exs))
    if exs[-1][1] - exs[0][0] > 150000: continue
    clean = []
    for s, e in exs:
        if not clean or s > clean[-1][1]: clean.append((s, e))
    for s, e in clean:
        out.append("NC_007605.1\tRefSeq\texon\t%d\t%d\t.\t%s\t.\tgene_id \"%s\"; transcript_id \"%s\";" % (s, e, st, tid, tid))
with open("tmp_phase6a/ebv_refseq_std.gtf", "w") as w:
    w.write("\n".join(out) + "\n")
print("Linear RefSeq EBV exon lines:", len(out))
'

cat ref/gencode.v50.primary_assembly.annotation.gtf tmp_phase6a/ebv_refseq_std.gtf > tmp_phase6a/gencode_plus_refseq.gtf
cat ref/gencode.v50.primary_assembly.annotation.gtf hpc_phase6_nargab/refs/flemington_NC_007605.gtf > tmp_phase6a/gencode_plus_flem.gtf

echo "Building STAR index: RefSeq GFF3..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate --genomeDir "${TMP}/idx_refseq" \
     --genomeFastaFiles ref/host_virus.fa --sjdbGTFfile tmp_phase6a/gencode_plus_refseq.gtf \
     --sjdbOverhang 149 >> logs/phase6a_idx.log 2>&1

echo "Building STAR index: Flemington B95-8/Raji GTF..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate --genomeDir "${TMP}/idx_flem" \
     --genomeFastaFiles ref/host_virus.fa --sjdbGTFfile tmp_phase6a/gencode_plus_flem.gtf \
     --sjdbOverhang 149 >> logs/phase6a_idx.log 2>&1

echo "Building STAR index: No EBV GTF (GENCODE v50 only)..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate --genomeDir "${TMP}/idx_nogtf" \
     --genomeFastaFiles ref/host_virus.fa --sjdbGTFfile ref/gencode.v50.primary_assembly.annotation.gtf \
     --sjdbOverhang 149 >> logs/phase6a_idx.log 2>&1

echo "Building STAR index: Human-only (VIRTUS Step 1)..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate --genomeDir "${TMP}/idx_human" \
     --genomeFastaFiles tmp_phase6a/human_only.fa --sjdbGTFfile ref/gencode.v50.primary_assembly.annotation.gtf \
     --sjdbOverhang 149 >> logs/phase6a_idx.log 2>&1

echo "Building STAR index: Virus-only (VIRTUS Step 2)..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate --genomeDir "${TMP}/idx_virus" \
     --genomeFastaFiles tmp_phase6a/virus_only.fa --genomeSAindexNbases 7 >> logs/phase6a_idx.log 2>&1

if [ ! -f ref/host_virus.fa.bwt ]; then
    echo "Building BWA index on ref/host_virus.fa..."
    bwa index ref/host_virus.fa >> logs/phase6a_idx.log 2>&1
fi

echo "All 6 benchmark indexes ready!"
date

run_six_methods() {
    local LBL="$1"
    local LAYOUT="$2"
    local FQ1="$3"
    local FQ2="$4"
    local READS_ARG=("${FQ1}")
    if [ "${LAYOUT}" = "PAIRED" ]; then
        READS_ARG=("${FQ1}" "${FQ2}")
    fi

    echo ">>> Benchmarking ${LBL} (${LAYOUT}) across 6 methods..."

    # Methods 1-4: Competitive 1-pass STAR variants
    for MPAIR in "STAR_CuratedGTF:ref/idx_host_ebv_v2" \
                 "STAR_RefSeqGFF:${TMP}/idx_refseq" \
                 "STAR_FlemingtonGTF:${TMP}/idx_flem" \
                 "STAR_NoEBVGTF:${TMP}/idx_nogtf"; do
        MNAME="${MPAIR%%:*}"
        IDIR="${MPAIR##*:}"
        if already_done "${LBL}" "${MNAME}"; then
            echo "  [SKIP] ${LBL} ${MNAME} already done."
            continue
        fi
        OD="${TMP}/out/${LBL}_${MNAME}"
        mkdir -p "${OD}"
        T0=$(date +%s)
        STAR --runThreadN "${THREADS}" --genomeDir "${IDIR}" --readFilesIn "${READS_ARG[@]}" \
             --twopassMode None --alignSJDBoverhangMin 3 --alignSJoverhangMin 8 \
             --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.06 \
             --outSAMtype SAM --outStd SAM \
             --outSAMattributes NH HI AS nM NM MD \
             --outFileNamePrefix "${OD}/" 2>> logs/phase6a_star.log | \
             awk '$1 ~ /^@/ || $3 == "NC_007605.1"' > "${OD}/ebv.sam"
        T1=$(date +%s)
        WALL=$((T1 - T0))
        python hpc_phase6_nargab/06_score_nargab_benchmark.py "${LBL}" "${MNAME}" "${LAYOUT}" "${WALL}" \
               "${OD}/ebv.sam" "${OD}/SJ.out.tab" >> "${RES_TSV}"
        rm -rf "${OD}"
    done

    # Method 5: VIRTUS-style 2-step sequential host-subtraction STAR
    if ! already_done "${LBL}" "VIRTUS_SeqSTAR"; then
        ODH="${TMP}/out/${LBL}_virtus_h"
        ODV="${TMP}/out/${LBL}_virtus_v"
        mkdir -p "${ODH}" "${ODV}"
        T0=$(date +%s)
        STAR --runThreadN "${THREADS}" --genomeDir "${TMP}/idx_human" --readFilesIn "${READS_ARG[@]}" \
             --twopassMode None --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.06 \
             --outSAMtype None --outReadsUnmapped Fastx \
             --outFileNamePrefix "${ODH}/" >> logs/phase6a_virtus.log 2>&1
        if [ "${LAYOUT}" = "PAIRED" ]; then
            UNM_ARGS=("${ODH}/Unmapped.out.mate1" "${ODH}/Unmapped.out.mate2")
        else
            UNM_ARGS=("${ODH}/Unmapped.out.mate1")
        fi
        STAR --runThreadN "${THREADS}" --genomeDir "${TMP}/idx_virus" --readFilesIn "${UNM_ARGS[@]}" \
             --twopassMode None --alignSJoverhangMin 8 \
             --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.06 \
             --outSAMtype SAM --outStd SAM \
             --outSAMattributes NH HI AS nM NM MD \
             --outFileNamePrefix "${ODV}/" 2>> logs/phase6a_virtus.log | \
             awk '$1 ~ /^@/ || $3 == "NC_007605.1"' > "${ODV}/ebv.sam"
        T1=$(date +%s)
        WALL=$((T1 - T0))
        python hpc_phase6_nargab/06_score_nargab_benchmark.py "${LBL}" "VIRTUS_SeqSTAR" "${LAYOUT}" "${WALL}" \
               "${ODV}/ebv.sam" "${ODV}/SJ.out.tab" >> "${RES_TSV}"
        rm -rf "${ODH}" "${ODV}"
    fi

    # Method 6: Unspliced competitive BWA-MEM
    if ! already_done "${LBL}" "BWA_MEM"; then
        BWA_SAM="${TMP}/out/${LBL}_bwa_ebv.sam"
        T0=$(date +%s)
        bwa mem -t "${THREADS}" ref/host_virus.fa "${READS_ARG[@]}" 2>> logs/phase6a_bwa.log | \
            awk '$1 ~ /^@/ || $3 == "NC_007605.1"' > "${BWA_SAM}"
        T1=$(date +%s)
        WALL=$((T1 - T0))
        python hpc_phase6_nargab/06_score_nargab_benchmark.py "${LBL}" "BWA_MEM" "${LAYOUT}" "${WALL}" \
               "${BWA_SAM}" "NONE" >> "${RES_TSV}"
        rm -f "${BWA_SAM}"
    fi
}

echo "=== [6A.2] Running 10 Full-Depth Libraries (3 WT Cell Lines + 5 Clinical Tier-1+ + 2 Neg Controls) ==="
# Format: LABEL:SRR:LAYOUT:MAX_SPOTS (0 = uncapped full depth)
SAMPLES=(
    "SavI_25M:SRR7474082:PAIRED:25000000"
    "MutuI_25M:SRR7474080:SINGLE:25000000"
    "sLCL_GSM6891921:SRR22870349:SINGLE:0"
    "Real_SLE1_Full:SRR6761418:PAIRED:0"
    "Real_SLE2_Full:SRR6761422:PAIRED:0"
    "Real_MS019_Full:SRR40292335:PAIRED:0"
    "Real_MS032_Full:SRR40292301:PAIRED:0"
    "Real_HCDN_GSM5351083:SRR14701408:SINGLE:0"
    "Neg_CA46_10M:SRR8616193:PAIRED:10000000"
    "Neg_ST486_10M:SRR8615373:PAIRED:10000000"
)

for SPEC in "${SAMPLES[@]}"; do
    IFS=':' read -r LBL SRR LAYOUT CAP <<< "${SPEC}"
    # Skip download if all 6 methods already done for this sample
    DONE_CNT=$(awk -F'\t' -v l="${LBL}" 'NR>1 && $1==l {c++} END{print c+0}' "${RES_TSV}")
    if [ "${DONE_CNT}" -ge 6 ]; then
        echo "[SKIP] ${LBL} already completed across all 6 methods."
        continue
    fi
    echo "=== Fetching & trimming ${LBL} (${SRR}, ${LAYOUT}, cap=${CAP}) ==="
    if ! fetch_srr "${SRR}" "${CAP}" "${TMP}/fq"; then
        echo "[WARN] Skipping ${LBL} due to download error."
        continue
    fi
    if [ "${LAYOUT}" = "PAIRED" ]; then
        fastp -w 16 -i "${TMP}/fq/${SRR}_1.fastq" -I "${TMP}/fq/${SRR}_2.fastq" \
              -o "${TMP}/fq/cur_1.fq" -O "${TMP}/fq/cur_2.fq" \
              --trim_poly_g --trim_poly_x --length_required 35 \
              --json /dev/null --html /dev/null >> logs/phase6a_fastp.log 2>&1
        rm -f "${TMP}/fq/${SRR}"*.fastq
        run_six_methods "${LBL}" "PAIRED" "${TMP}/fq/cur_1.fq" "${TMP}/fq/cur_2.fq"
        rm -f "${TMP}/fq/cur_1.fq" "${TMP}/fq/cur_2.fq"
    else
        fastp -w 16 -i "${TMP}/fq/${SRR}_1.fastq" -o "${TMP}/fq/cur_1.fq" \
              --trim_poly_g --trim_poly_x --length_required 35 \
              --json /dev/null --html /dev/null >> logs/phase6a_fastp.log 2>&1
        rm -f "${TMP}/fq/${SRR}"*.fastq
        run_six_methods "${LBL}" "SINGLE" "${TMP}/fq/cur_1.fq" "NONE"
        rm -f "${TMP}/fq/cur_1.fq"
    fi
done

echo "=== MODULE 6A COMPLETE ==="
date
column -t "${RES_TSV}"

#!/bin/bash
# Phase 4 Module 4: In Silico Spike-In Titration & 4-Way Pipeline/GTF Benchmark
# Compares:
#   1) STAR + Curated 52-Junction EBV GTF (idx_host_ebv_v2)
#   2) STAR + Standard RefSeq NC_007605.1 GFF3 (temp idx_host_refseq_gff)
#   3) STAR + No EBV GTF (GENCODE v50 only + viral FASTA; temp idx_host_nogtf_ebv)
#   4) BWA-MEM (non-splice-aware competitive mapper on host_virus.fa)
# Across:
#   - 12 Ground-Truth 10M-pair real-read spike-ins (Sav I Lat I, Mutu III Lat III, GM12878 B95-8
#     mixed into EBV-negative CA46 & ST486 backgrounds from f=0 to f=1e-2)
#   - 5 Real Primary Clinical Samples (SLE-1 at 30M AND full 68M to decouple depth vs GTF,
#     SLE-2, MS019, MS032, RA4 CCP+)
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:/opt/apps/bwa-0.7.17:$HOME/.local/bin:$PATH

cd /home/umair/ebv
THREADS="${THREADS:-24}"
TMP="/home/umair/ebv/tmp_phase4_bench"
mkdir -p phase4_results "${TMP}" "${TMP}/fq" "${TMP}/out"

cleanup() {
    rm -rf "${TMP}" /home/umair/ebv/ref/idx_host_refseq_gff /home/umair/ebv/ref/idx_host_nogtf_ebv
}
trap cleanup EXIT

echo "=== [4A] Building Temporary Comparison Indexes (RefSeq GFF3, No-EBV-GTF, and BWA) ==="
date

# Convert standard NCBI NC_007605.gff3 to linear GTF (excluding wrap-around circular LMP2 exons)
python -c '
import re
ebv_hdr = "NC_007605.1"
out = []
tx_exons = {}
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
    # Skip circular wrap-around spanning >150kb
    if exs[-1][1] - exs[0][0] > 150000: continue
    clean = []
    for s, e in exs:
        if not clean or s > clean[-1][1]:
            clean.append((s, e))
    for s, e in clean:
        out.append("%s\tRefSeq\texon\t%d\t%d\t.\t%s\t.\tgene_id \"%s\"; transcript_id \"%s\";" % (ebv_hdr, s, e, st, tid, tid))
with open("tmp_phase4_bench/ebv_refseq_std.gtf", "w") as w:
    w.write("\n".join(out) + "\n")
print("Standard RefSeq EBV exon lines:", len(out))
'
cat ref/gencode.v50.primary_assembly.annotation.gtf tmp_phase4_bench/ebv_refseq_std.gtf > tmp_phase4_bench/gencode_plus_refseq.gtf

# Start BWA index of host_virus.fa in background (if not already present)
BWA_PID=""
if [ ! -f ref/host_virus.fa.bwt ]; then
    echo "Launching bwa index ref/host_virus.fa in background..."
    bwa index ref/host_virus.fa > "${TMP}/bwa_index.log" 2>&1 &
    BWA_PID=$!
fi

mkdir -p ref/idx_host_refseq_gff ref/idx_host_nogtf_ebv
echo "Building STAR RefSeq-GFF index on ${THREADS} threads..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate \
     --genomeDir ref/idx_host_refseq_gff \
     --genomeFastaFiles ref/host_virus.fa \
     --sjdbGTFfile tmp_phase4_bench/gencode_plus_refseq.gtf \
     --sjdbOverhang 149 >> "${TMP}/star_idx_refseq.log" 2>&1

echo "Building STAR No-EBV-GTF index on ${THREADS} threads..."
STAR --runThreadN "${THREADS}" --runMode genomeGenerate \
     --genomeDir ref/idx_host_nogtf_ebv \
     --genomeFastaFiles ref/host_virus.fa \
     --sjdbGTFfile ref/gencode.v50.primary_assembly.annotation.gtf \
     --sjdbOverhang 149 >> "${TMP}/star_idx_nogtf.log" 2>&1

if [ -n "${BWA_PID}" ]; then
    echo "Waiting for background bwa index to finish..."
    wait "${BWA_PID}"
fi
echo "All 4 indexes ready!"
date

echo "=== [4B] Downloading Source FASTQs for Ground-Truth Spike-Ins ==="
# Backgrounds: CA46 (10M PE), ST486 (10M PE) | Spike-in donors: SavI (2M PE), MutuIII (2M PE), GM12878 (2M PE)
for SPEC in "CA46:SRR8616193:10000000" "ST486:SRR8615373:10000000" "SavI:SRR7474082:2000000" "MutuIII:SRR7474083:2000000" "GM12878:SRR22950336:2000000"; do
    NAME="${SPEC%%:*}"; REST="${SPEC#*:}"
    SRR="${REST%%:*}"; MAXN="${REST##*:}"
    echo "  Fetching ${NAME} (${SRR}, ${MAXN} pairs)..."
    fastq-dump --split-files -X "${MAXN}" -O "${TMP}/fq" "${SRR}" >> "${TMP}/dump.log" 2>&1
    fastp -w 16 -i "${TMP}/fq/${SRR}_1.fastq" -I "${TMP}/fq/${SRR}_2.fastq" \
          -o "${TMP}/fq/${NAME}_1.fq" -O "${TMP}/fq/${NAME}_2.fq" \
          --trim_poly_g --trim_poly_x --length_required 35 \
          --json /dev/null --html /dev/null >> "${TMP}/fastp.log" 2>&1
    rm -f "${TMP}/fq/${SRR}"*.fastq
done

RES_TSV="phase4_results/04_benchmark_titration_and_4way.tsv"
echo -e "label\tmethod\ttot_ebv_frags\tbart_exonic_frags\twt_b958_del_frags\tspliced_frags\tcanon_juncs\tcanon_junc_reads\twt_ex1a_junc_reads\tlmp2_junc_reads\ttier1_pos" > "${RES_TSV}"

run_four_methods() {
    local LBL="$1"
    local FQ1="$2"
    local FQ2="$3"
    echo ">>> Benchmarking ${LBL} across all 4 methods..."
    for MPAIR in "STAR_CuratedGTF:ref/idx_host_ebv_v2" "STAR_RefSeqGFF:ref/idx_host_refseq_gff" "STAR_NoEBVGTF:ref/idx_host_nogtf_ebv"; do
        MNAME="${MPAIR%%:*}"
        IDIR="${MPAIR##*:}"
        OD="${TMP}/out/${LBL}_${MNAME}"
        mkdir -p "${OD}"
        STAR --runThreadN "${THREADS}" --genomeDir "${IDIR}" --readFilesIn "${FQ1}" "${FQ2}" \
             --twopassMode None --alignSJDBoverhangMin 3 --alignSJoverhangMin 8 \
             --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.06 \
             --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 25000000000 \
             --outSAMattributes NH HI AS nM NM MD \
             --outFileNamePrefix "${OD}/" >> "${TMP}/bench_star.log" 2>&1
        samtools index "${OD}/Aligned.sortedByCoord.out.bam"
        python hpc_phase4_benchmark/04_score_benchmark.py "${LBL}" "${MNAME}" "${OD}/Aligned.sortedByCoord.out.bam" "${OD}/SJ.out.tab" >> "${RES_TSV}"
        rm -rf "${OD}"
    done
    # Method 4: BWA-MEM (non-splice-aware)
    local BWA_BAM="${TMP}/out/${LBL}_bwa.bam"
    bwa mem -t "${THREADS}" ref/host_virus.fa "${FQ1}" "${FQ2}" 2>> "${TMP}/bench_bwa.log" | \
        awk '$1 ~ /^@/ || $3 == "NC_007605.1"' | \
        samtools view -bS - | samtools sort -o "${BWA_BAM}" -
    samtools index "${BWA_BAM}"
    python hpc_phase4_benchmark/04_score_benchmark.py "${LBL}" "BWA_MEM" "${BWA_BAM}" "NONE" >> "${RES_TSV}"
    rm -f "${BWA_BAM}" "${BWA_BAM}.bai"
}

# Helper to build exact 10M-pair mixture of BG + N_SPIKE donor pairs
make_mix() {
    local BG="$1"
    local SPK="$2"
    local N_SPK="$3"
    local OUT_P="$4"
    local N_BG=$((10000000 - N_SPK))
    local L_BG=$((N_BG * 4))
    local L_SPK=$((N_SPK * 4))
    if [ "${N_SPK}" -eq 0 ]; then
        head -n "${L_BG}" "${TMP}/fq/${BG}_1.fq" > "${OUT_P}_1.fq"
        head -n "${L_BG}" "${TMP}/fq/${BG}_2.fq" > "${OUT_P}_2.fq"
    else
        cat <(head -n "${L_BG}" "${TMP}/fq/${BG}_1.fq") <(head -n "${L_SPK}" "${TMP}/fq/${SPK}_1.fq") > "${OUT_P}_1.fq"
        cat <(head -n "${L_BG}" "${TMP}/fq/${BG}_2.fq") <(head -n "${L_SPK}" "${TMP}/fq/${SPK}_2.fq") > "${OUT_P}_2.fq"
    fi
}

echo "=== [4C] Running 12 Ground-Truth Spike-In Mixtures (SavI, MutuIII, GM12878 into CA46/ST486) ==="
# Pure negative controls (f=0)
run_four_methods "Neg_CA46_f0" "${TMP}/fq/CA46_1.fq" "${TMP}/fq/CA46_2.fq"
run_four_methods "Neg_ST486_f0" "${TMP}/fq/ST486_1.fq" "${TMP}/fq/ST486_2.fq"

# Sav I (Latency I WT) titration into CA46: f = 1e-4, 5e-4, 1e-3, 5e-3, 1e-2
for MIX in "SavI_f1e-4:CA46:SavI:1000" "SavI_f5e-4:CA46:SavI:5000" "SavI_f1e-3:CA46:SavI:10000" "SavI_f5e-3:CA46:SavI:50000" "SavI_f1e-2:CA46:SavI:100000" \
           "MutuIII_f1e-4:CA46:MutuIII:1000" "MutuIII_f1e-3:CA46:MutuIII:10000" "MutuIII_f1e-2:CA46:MutuIII:100000" \
           "GM12878_f1e-5:ST486:GM12878:100" "GM12878_f1e-4:ST486:GM12878:1000" "GM12878_f1e-3:ST486:GM12878:10000"; do
    IFS=':' read -r LBL BG SPK NSPK <<< "${MIX}"
    make_mix "${BG}" "${SPK}" "${NSPK}" "${TMP}/fq/mix"
    run_four_methods "${LBL}" "${TMP}/fq/mix_1.fq" "${TMP}/fq/mix_2.fq"
    rm -f "${TMP}/fq/mix_1.fq" "${TMP}/fq/mix_2.fq"
done
rm -f "${TMP}/fq/"*.fq

echo "=== [4D] Running 5 Real Primary Clinical Samples Head-to-Head (incl. SLE-1 at 30M vs Full 68M) ==="
for REAL in "Real_SLE1_30M:SRR6761418:30000000" "Real_SLE1_Full68M:SRR6761418:0" "Real_SLE2:SRR6761422:0" "Real_MS019:SRR40292335:0" "Real_MS032:SRR40292301:0" "Real_RA4_CCPpos:SRR5572599:0"; do
    IFS=':' read -r LBL SRR CAP <<< "${REAL}"
    echo "  Downloading real clinical sample ${LBL} (${SRR}, cap=${CAP})..."
    if [ "${CAP}" -gt 0 ]; then
        fastq-dump --split-files -X "${CAP}" -O "${TMP}/fq" "${SRR}" >> "${TMP}/dump.log" 2>&1
    else
        fastq-dump --split-files -O "${TMP}/fq" "${SRR}" >> "${TMP}/dump.log" 2>&1
    fi
    fastp -w 16 -i "${TMP}/fq/${SRR}_1.fastq" -I "${TMP}/fq/${SRR}_2.fastq" \
          -o "${TMP}/fq/r_1.fq" -O "${TMP}/fq/r_2.fq" \
          --trim_poly_g --trim_poly_x --length_required 35 \
          --json /dev/null --html /dev/null >> "${TMP}/fastp.log" 2>&1
    rm -f "${TMP}/fq/${SRR}"*.fastq
    run_four_methods "${LBL}" "${TMP}/fq/r_1.fq" "${TMP}/fq/r_2.fq"
    rm -f "${TMP}/fq/r_1.fq" "${TMP}/fq/r_2.fq"
done

echo "=== MODULE 4 COMPLETE ==="
column -t "${RES_TSV}"

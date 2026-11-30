#!/bin/bash
# Phase 4 Module 3: Empirical Vector Backbone Test for GSE118254 HCMV Reads
# Aligns 2M read pairs from top 2 HCMV+ GSE118254 samples (GSM3323667, GSM3323680)
# plus negative control GSM3019888 against plasmid vector backbones (pUC19/AmpR/ColE1,
# pEGFP-C1/N1 [splitting CMV enhancer vs EGFP/KanR/SV40], SV40) + HCMV NC_006273.2.
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:/opt/apps/bwa-0.7.17:$HOME/.local/bin:$PATH

cd /home/umair/ebv
mkdir -p phase4_results tmp_phase4_vec
trap 'rm -rf /home/umair/ebv/tmp_phase4_vec' EXIT

# Build combined HCMV + vector backbone FASTA
samtools faidx ref/host_virus.fa NC_006273.2 > tmp_phase4_vec/hcmv.fa 2>/dev/null || true
cat hpc_phase4_benchmark/refs/common_vector_backbones.fa tmp_phase4_vec/hcmv.fa > tmp_phase4_vec/vec_plus_hcmv.fa
bwa index tmp_phase4_vec/vec_plus_hcmv.fa >> tmp_phase4_vec/bwa.log 2>&1

OUT="phase4_results/03_hcmv_vector_backbone_test.tsv"
echo -e "sample\tsrr\ttested_pairs\tHCMV_MIEP_174k_176k\tHCMV_IE1_IE2_CDS_170k_174k\tHCMV_Other\tpUC19_AmpR_ColE1\tpEGFP_CMV_0_700bp\tpEGFP_Backbone_gt700bp\tSV40" > "${OUT}"

for PAIR in "GSE118254_GSM3323667:SRR14530676" "GSE118254_GSM3323680:SRR14530689" "GSE110999_GSM3019888:SRR6761423"; do
    SAMP="${PAIR%%:*}"
    SRR="${PAIR##*:}"
    echo "Testing vector backbones in ${SAMP} (${SRR}, 2M pairs)..."
    fastq-dump --split-files -X 2000000 -O tmp_phase4_vec "${SRR}" >> tmp_phase4_vec/dump.log 2>&1
    bwa mem -t 16 tmp_phase4_vec/vec_plus_hcmv.fa "tmp_phase4_vec/${SRR}_1.fastq" "tmp_phase4_vec/${SRR}_2.fastq" 2>> tmp_phase4_vec/bwa.log | \
    python -c '
import sys, collections
c = collections.Counter()
for line in sys.stdin:
    if line.startswith("@"): continue
    f = line.split("\t")
    flg = int(f[1])
    if flg & 2308: continue
    rname, pos, mapq = f[2], int(f[3]), int(f[4])
    nm = 0
    for t in f[11:]:
        if t.startswith("NM:i:"): nm = int(t[5:]); break
    if nm > 4: continue
    if rname == "NC_006273.2":
        if 174100 <= pos <= 176500: c["miep"] += 1
        elif 170500 <= pos < 174100: c["ie_cds"] += 1
        else: c["hcmv_oth"] += 1
    elif "pUC19" in rname: c["puc19"] += 1
    elif "pEGFP" in rname:
        if pos <= 700: c["pegfp_cmv"] += 1
        else: c["pegfp_back"] += 1
    elif "SV40" in rname: c["sv40"] += 1
print("%d\t%d\t%d\t%d\t%d\t%d\t%d" % (c["miep"], c["ie_cds"], c["hcmv_oth"], c["puc19"], c["pegfp_cmv"], c["pegfp_back"], c["sv40"]))
' | awk -v s="${SAMP}" -v r="${SRR}" '{print s"\t"r"\t2000000\t"$0}' >> "${OUT}"
    rm -f "tmp_phase4_vec/${SRR}"*.fastq
done

echo "=== MODULE 3 RESULTS ==="
column -t "${OUT}"

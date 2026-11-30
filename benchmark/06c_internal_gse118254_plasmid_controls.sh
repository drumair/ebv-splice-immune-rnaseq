#!/bin/bash
# Phase 6C (NARGAB / GigaScience Upgrade): Expanded Internal GSE118254 Plasmid Backbone Controls
# Tests 8 libraries (2M read pairs each) against HCMV NC_006273.2 + pUC19/pEGFP/SV40 backbones:
#   - 4 HCMV+ GSE118254 libraries spanning 178 to 15,055 HCMV fragments (GSM3323667, GSM3323680, GSM3323697, GSM3323630)
#   - 3 INTERNAL HCMV-negative (0 HCMV fragments) GSE118254 libraries (GSM3323633, GSM3323649, GSM3323692)
#   - 1 external negative control from GSE110999 (GSM3019888)
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:/opt/apps/bwa-0.7.17:$HOME/.local/bin:$PATH

cd /home/umair/ebv
THREADS="${THREADS:-16}"
TMP="/home/umair/ebv/tmp_phase6c"
mkdir -p phase6_results logs "${TMP}"
trap 'rm -rf "${TMP}"' EXIT

samtools faidx ref/host_virus.fa NC_006273.2 > "${TMP}/hcmv.fa"
cat hpc_phase4_benchmark/refs/common_vector_backbones.fa "${TMP}/hcmv.fa" > "${TMP}/vec_plus_hcmv.fa"
bwa index "${TMP}/vec_plus_hcmv.fa" >> logs/phase6c_bwa.log 2>&1

OUT="phase6_results/06c_expanded_gse118254_plasmid_controls.tsv"
echo -e "sample\tgroup\tsrr\tstar_hcmv_dedup\ttested_pairs\tHCMV_MIEP_174k_176k\tHCMV_IE1_IE2_CDS_170k_174k\tHCMV_Other\tpUC19_AmpR_ColE1\tpEGFP_CMV_0_700bp\tpEGFP_Backbone_gt700bp\tSV40\ttotal_nonCMV_backbone" > "${OUT}"

PANEL=(
    "GSE118254_GSM3323667:GSE118254_HCMVpos_High:SRR14530676:15055"
    "GSE118254_GSM3323680:GSE118254_HCMVpos_High:SRR14530689:3179"
    "GSE118254_GSM3323697:GSE118254_HCMVpos_High:SRR14530706:2940"
    "GSE118254_GSM3323630:GSE118254_HCMVpos_Mod:SRR14530639:178"
    "GSE118254_GSM3323633:GSE118254_Internal_Neg:SRR14530642:0"
    "GSE118254_GSM3323649:GSE118254_Internal_Neg:SRR14530658:0"
    "GSE118254_GSM3323692:GSE118254_Internal_Neg:SRR14530701:0"
    "GSE110999_GSM3019888:GSE110999_External_Neg:SRR6761423:0"
)

for SPEC in "${PANEL[@]}"; do
    IFS=':' read -r SAMP GRP SRR HC <<< "${SPEC}"
    echo "Testing ${SAMP} (${GRP}, ${SRR}, STAR_HCMV=${HC})..."
    ATTEMPT=1
    while [ "${ATTEMPT}" -le 3 ]; do
        rm -f "${TMP}/${SRR}"*.fastq
        if fastq-dump --split-files -X 2000000 -O "${TMP}" "${SRR}" >> logs/phase6c_dump.log 2>&1; then
            break
        fi
        sleep 15
        ATTEMPT=$((ATTEMPT + 1))
    done
    bwa mem -t "${THREADS}" "${TMP}/vec_plus_hcmv.fa" "${TMP}/${SRR}_1.fastq" "${TMP}/${SRR}_2.fastq" 2>> logs/phase6c_bwa.log | \
    python -c '
import sys, collections
c = collections.Counter()
for line in sys.stdin:
    if line.startswith("@"): continue
    f = line.split("\t")
    if int(f[1]) & 2308: continue
    rname, pos = f[2], int(f[3])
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
tot_bb = c["puc19"] + c["pegfp_back"] + c["sv40"]
print("%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d" % (c["miep"], c["ie_cds"], c["hcmv_oth"], c["puc19"], c["pegfp_cmv"], c["pegfp_back"], c["sv40"], tot_bb))
' | awk -v s="${SAMP}" -v g="${GRP}" -v r="${SRR}" -v h="${HC}" '{print s"\t"g"\t"r"\t"h"\t2000000\t"$0}' >> "${OUT}"
    rm -f "${TMP}/${SRR}"*.fastq
done

echo "=== MODULE 6C COMPLETE ==="
column -t "${OUT}"

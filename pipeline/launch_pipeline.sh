#!/bin/bash
# One-command launcher for Phase 2 (curated EBV index + uncapped 30-pilot realignment)
# and Phase 3 (150-sample strategic expansion across SLE, MS CSF/Blood, RA CCP+, sLCL, & Latency panel)

set -euo pipefail
cd /home/umair/ebv
mkdir -p logs backup_old_pilots bam trust4

chmod +x hpc_phase2/*.sh hpc_phase2/*.pbs

echo "=== [1/3] Archiving Old Untrimmed/Capped Pilot Outputs to backup_old_pilots/ ==="
while IFS=$'\t' read -r GSE GSM RUNS SPOTS LAYOUT CAP; do
    [ "${GSE}" = "gse" ] && continue
    SAMP="${GSE}_${GSM}"
    if [ -f "bam/${SAMP}.ebv_viral.bam" ] && [ ! -f "backup_old_pilots/${SAMP}.ebv_viral.bam" ]; then
        mv "bam/${SAMP}".* backup_old_pilots/ 2>/dev/null || true
        echo "  Moved old pilot ${SAMP} -> backup_old_pilots/"
    fi
done < hpc_phase2/phase2_realign_30pilots.tsv

# Also remove any old bulky pilot host Aligned.sortedByCoord.out.bam to reclaim ~90 GB disk
find /home/umair/ebv -maxdepth 2 -name "Aligned.sortedByCoord.out.bam*" -exec rm -f {} + 2>/dev/null || true
echo "Free disk after pilot cleanup:"
df -h /home/umair/ebv | tail -n 1

echo "=== [2/3] Submitting Step 1 (Curated EBV STAR Index + TRUST4 Setup) ==="
if [ -f ref/idx_host_ebv_v2/SA ]; then
    echo "ref/idx_host_ebv_v2/SA already exists! Submitting Phase 2 & Phase 3 arrays directly..."
    JID_P2=$(qsub hpc_phase2/submit_phase2_pilots.pbs)
    echo "Submitted Phase 2 (30 pilots): ${JID_P2}"
    JID_P3=$(qsub -W depend=afterany:${JID_P2} hpc_phase2/submit_phase3_expansion.pbs 2>/dev/null || qsub hpc_phase2/submit_phase3_expansion.pbs)
    echo "Submitted Phase 3 (150 expansion): ${JID_P3}"
else
    JID_IDX=$(qsub hpc_phase2/step1_index_and_tools.pbs)
    echo "Submitted Step 1 Index Job: ${JID_IDX}"
    if JID_P2=$(qsub -W depend=afterok:${JID_IDX} hpc_phase2/submit_phase2_pilots.pbs 2>/dev/null); then
        echo "Submitted Phase 2 (30 pilots, starts automatically after ${JID_IDX}): ${JID_P2}"
        JID_P3=$(qsub -W depend=afterok:${JID_IDX} hpc_phase2/submit_phase3_expansion.pbs 2>/dev/null || true)
        echo "Submitted Phase 3 (150 expansion, starts automatically after ${JID_IDX}): ${JID_P3}"
    else
        echo "NOTE: PBS depend flag differed on this server. Wait ~25 min for ${JID_IDX} to finish, then run:"
        echo "  qsub hpc_phase2/submit_phase2_pilots.pbs && qsub hpc_phase2/submit_phase3_expansion.pbs"
    fi
fi

echo "=== [3/3] Current PBS Queue Status ==="
qstat -u "$USER" || true
echo ""
echo "Monitor progress anytime with:"
echo "  qstat -u \$USER"
echo "  wc -l logs/phase2_3_progress.log   # climbs from 0 to 180"
echo "  ls bam/*.ebv_viral.bam.bai | wc -l # climbs from 334 to 514"

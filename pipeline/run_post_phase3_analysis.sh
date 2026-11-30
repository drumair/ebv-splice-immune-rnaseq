#!/bin/bash
# Run after Phase 2 (30 pilots) and Phase 3 (150 expansion) finish!
set -euo pipefail
export PATH=/usr/local/bin:/home/apps/jan19/sratoolkit.2.10.9-centos_linux64/bin:/opt/apps/anaconda/bin:$HOME/.local/bin:$PATH

cd /home/umair/ebv
echo "=== Checking Completed Viral BAMs (Target: 514) ==="
echo "Total .ebv_viral.bam.bai files: $(ls bam/*.ebv_viral.bam.bai 2>/dev/null | wc -l)"

# Check for any missing samples in Phase 2 or Phase 3
MISSING=0
for MAN in hpc_phase2/phase2_realign_30pilots.tsv hpc_phase2/phase3_expansion_150.tsv; do
    while IFS=$'\t' read -r GSE GSM REST; do
        [ "${GSE}" = "gse" ] && continue
        if [ ! -s "bam/${GSE}_${GSM}.ebv_viral.bam.bai" ]; then
            echo "  MISSING: ${GSE}_${GSM}"
            MISSING=$((MISSING + 1))
        fi
    done < "${MAN}"
done
echo "Missing Phase 2/3 samples: ${MISSING}"

echo "=== Running Unified 514-Sample Viral, Host-Coupling & BCR Audit ==="
python hpc_phase2/audit_all_514.py

# Copy compact TRUST4 summaries if generated
mkdir -p phase2_3_results/trust4_reports
cp trust4/*_report.tsv phase2_3_results/trust4_reports/ 2>/dev/null || true

tar -czf phase2_3_results.tar.gz phase2_3_results/
echo "=== DONE! Download /home/umair/ebv/phase2_3_results.tar.gz via MobaXterm ==="
ls -lh phase2_3_results.tar.gz

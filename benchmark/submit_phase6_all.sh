#!/bin/bash
# Submit all 3 Phase 6 NARGAB/GigaScience upgrade jobs cleanly (6C fast -> 6B replicates -> 6A 6-way)
set -euo pipefail
cd /home/umair/ebv
mkdir -p logs phase6_results
# Normalize LF line endings just in case
sed -i 's/\r$//' hpc_phase6_nargab/*.sh hpc_phase6_nargab/*.pbs hpc_phase6_nargab/*.py
chmod +x hpc_phase6_nargab/*.sh hpc_phase6_nargab/*.pbs hpc_phase6_nargab/*.py

J_C=$(qsub hpc_phase6_nargab/run_phase6_c_fast.pbs)
echo "Submitted Module 6C (Internal GSE118254 Plasmid Controls, ~4 min): ${J_C}"

J_B=$(qsub hpc_phase6_nargab/run_phase6_b_replicates.pbs)
echo "Submitted Module 6B (5-Replicate Spike-In Titration Curves, ~30-60 min): ${J_B}"

J_A=$(qsub hpc_phase6_nargab/run_phase6_a_6way.pbs)
echo "Submitted Module 6A (Full-Depth 6-Way Benchmark, ~2-2.5 hr): ${J_A}"

qstat -u "$USER"
echo ""
echo "Once all 3 jobs finish, run:"
echo "  tar -czf phase6_results.tar.gz phase6_results/ logs/phase6*.log"
echo "  ls -lh phase6_results.tar.gz"

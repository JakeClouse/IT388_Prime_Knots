#!/bin/bash
# Submits every job. Usage: bash scripts/run_all.sh ACCOUNT
if [ -z "$1" ]; then
    echo "Usage: bash scripts/run_all.sh ACCOUNT"
    exit 1
fi
mkdir -p results
final=$(sbatch --parsable --account=$1 scripts/census14.sb)
sbatch --account=$1 --dependency=afterok:$final --export=ALL,N=14 scripts/compare.sb
sbatch --account=$1 scripts/scaling_1node.sb
for n in 1 2 4; do
    sbatch --account=$1 --nodes=$n scripts/scaling_nodes.sb
done
squeue -u $USER

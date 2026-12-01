#!/bin/bash
# Loads the modules and paths that census needs. Use: source scripts/env.sh
PREFIX=$HOME/knots
if command -v module > /dev/null 2>&1; then
    module purge
    module load slurm
    module load cpu/0.17.3b
    module load gcc/10.2.0/npcyll4
    module load openmpi/4.1.3/oq3qvsv
    module load cmake/3.21.4/teqow32
fi
export PATH=$PREFIX/regina/bin:$PREFIX/bin:$PATH
export LD_LIBRARY_PATH=$PREFIX/regina/lib64:$PREFIX/regina/lib:$PREFIX/env/lib:$LD_LIBRARY_PATH
export OMP_PLACES=cores
export OMP_PROC_BIND=close

# Slurm 22.05+ does not pass --cpus-per-task to srun, so set it here.
if [ -n "$SLURM_CPUS_PER_TASK" ]; then
    export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK
    export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
fi

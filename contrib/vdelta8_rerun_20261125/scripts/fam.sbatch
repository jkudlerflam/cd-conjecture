#!/bin/bash
#SBATCH -p typhon
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o logs/%x_%j.out
# One open-chain run of the V/Delta family (run_fam.py, C190 solver), resumable from out/ckpt.  usage: sbatch -J <tag> fam.sbatch <tag>
cd "$SLURM_SUBMIT_DIR"
module load anaconda3 2>/dev/null || true
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
python3 run_fam.py cfg/$1.json out
(cd meas && python3 anom4.py ../out/$1.json ../out/ckpt/$1.npz m/$1_anom.json && python3 meas_real.py run ../out/$1.json ../out/ckpt/$1.npz m/$1_meas.json --numpy)
echo "rc=$? $(date)"

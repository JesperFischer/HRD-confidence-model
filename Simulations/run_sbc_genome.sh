#!/usr/bin/env bash
# GenomeDK: SBC of stanmodels/disc_conf_linear.stan (run_sbc.R: 1000 datasets of 20 subjects x 60 trials, 2000 / 2000
# iterations). 160 cores = 40 datasets at the same time x 4 chains (n_workers x n_chains in run_sbc.R; change both
# together). The results are only saved at the end, so the job must finish within --time.
#
# Before the first run:
#   - copy the project to a folder of your own on genome: HRD-confidence-model.Rproj, Simulations/ and
#     stanmodels/disc_conf_linear.stan (no data needed)
#   - set --account below to a project you are a member of
#   - set the conda lines below to an R environment with tidyverse, here, future, future.apply, cmdstanr (with CmdStan
#     installed: cmdstanr::install_cmdstan()) and SBC (remotes::install_github("hyunjimoon/SBC"))
# Submit from the Simulations folder (the log paths are relative to it):
#   cd <project>/Simulations && mkdir -p logs && sbatch run_sbc_genome.sh
# Results: <project>/results/sbc/ (an earlier run there is overwritten)
#SBATCH --job-name=hrd_sbc
#SBATCH --account=psychophys_autonomic_additivemodels
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=160
#SBATCH --mem=200G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate r_env

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1        # one thread per process: the chains already use all cores
export TMPDIR="${TMPDIR:-/tmp}/hrd_sbc_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"

cd "$SLURM_SUBMIT_DIR/.."
Rscript Simulations/run_sbc.R

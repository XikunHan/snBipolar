#!/bin/bash

###############################################################################
# snBD — Submit cell-type COLOC jobs
#
# Purpose:
#   Submit one colocalization job per selected cell type.
#
# Inputs:
#   Prepared eQTL and GWAS inputs listed in run_sc_coloc_each.R.
#   data/cell_types_25.txt lists the cell types to analyze.
#
# Outputs:
#   out/sceQTL430/coloc_abf/ and its logs directory.
#
# Dependencies:
#   Bash, SLURM sbatch, Rscript and packages listed in the companion R script.
#
# Usage:
#   From repository root: bash colocalization/run_sc_coloc.sh
#
# Before running:
#   Activate the R environment and edit the cell-type selection and resources.
#
###############################################################################

#SBATCH --job-name coloc_abf
#SBATCH -c 1
#SBATCH -p test
#SBATCH -t 4:00:00
#SBATCH --mem=200M
#SBATCH -o ./logs/run_%x_%N_%j.out
#SBATCH -e ./logs/run_%x_%N_%j.err

# 1. Repository root and local environment -----------------------------
export SNBD_ROOT="${SNBD_ROOT:-$PWD}"
set -eu

# module purge
# module load Anaconda3
# source activate ./software/renv
# module load gcc

# 2. Resources and job parameters --------------------------------------
partition=shared
threads=4
mem=60000
walltime=12:00:00

dir_main="${SNBD_ROOT}/out/sceQTL430"

# 3. Submit jobs for the selected cell types ----------------------------
# for cell_type in Ex-L23
# for cell_type in Ast Ex-L2
for cell_type in $(awk 'NR > 4 {print $1}' "${SNBD_ROOT}/data/cell_types_25.txt")
# for cell_type in $(awk 'NF {print $1}' "${SNBD_ROOT}/data/cell_types_25.txt")
do

  echo "${cell_type}"

  sub_outpath="${dir_main}/coloc_abf"
  log_path="${sub_outpath}/logs"

  mkdir -p "${sub_outpath}/result/${cell_type}"
  mkdir -p "${log_path}"

  sbatch --job-name "${cell_type}" --export=ALL,cell_type=${cell_type},sub_outpath=${sub_outpath},dir_main=${dir_main} \
    -e "${log_path}/${cell_type}.err" -o "${log_path}/${cell_type}.out" \
    --cpus-per-task=${threads} --time=${walltime} --mem=${mem} --partition=${partition} \
    "${SNBD_ROOT}/colocalization/run_sc_coloc_each.R" --cell_type "${cell_type}" --sub_outpath "${sub_outpath}"

  sleep 1
  echo

done

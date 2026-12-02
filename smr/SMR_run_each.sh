#!/bin/bash

###############################################################################
# snBD — SMR analysis of cell-type eQTLs and BD/SZ GWAS
#
# Purpose:
#   Run the --smr-multi analysis from existing BESD files.
#
# Inputs:
#   Environment variables cell_type, sub_outpath and threads from the launcher.
#   Existing SMR_format/mybesd_<cell_type>.besd/.esi/.epi; LD reference;
#   BD/SZ GWAS files in SMR-compatible summary-statistic format.
#
# Outputs:
#   SMR_out/smr_<trait>_<cell_type>_multi.* under the worker output directory.
#
# Method overview:
#   Input preparation and BESD conversion are disabled. Run --smr-multi
#   separately for BD and SZ using the prepared BESD files.
#
# Dependencies:
#   Bash, SMR executable, PLINK-format LD reference; optional preparation uses R/data.table.
#
# Usage:
#   From repository root: bash smr/SMR_run_submit.sh
#
###############################################################################

# Pass the repository root to the analysis jobs.
# 1. Repository root and local environment -----------------------------
export SNBD_ROOT="${SNBD_ROOT:-$PWD}"

set -eu 

# module load R/4.2.0


echo ${cell_type}

mkdir -p  "${sub_outpath}/data"
mkdir -p  "${sub_outpath}/SMR_format"
mkdir -p  "${sub_outpath}/SMR_out"


cd "${sub_outpath}"

SMR="${SNBD_ROOT}/software/smr-1.3.1-linux-x86_64/smr-1.3.1"
bfile="${SNBD_ROOT}/data/1kg_LD_ref/g1000_eur"



# BESD conversion requires MatrixEQTL-format statistics

if [[ 0 -gt 1  ]]
then

mateQTL="${sub_outpath}/data/df_matrixeqtl__${cell_type}.txt"

"${SMR}" --eqtl-summary "${mateQTL}" --matrix-eqtl-format --make-besd --out "${sub_outpath}/SMR_format/mybesd_${cell_type}"


# update 
"${SMR}" --beqtl-summary "${sub_outpath}/SMR_format/mybesd_${cell_type}" --update-esi "${sub_outpath}/data/df_matrixeqtl__${cell_type}.esi"
"${SMR}" --beqtl-summary "${sub_outpath}/SMR_format/mybesd_${cell_type}" --update-epi "${sub_outpath}/data/df_matrixeqtl__${cell_type}.epi"


fi




if [[ 2 -gt 1  ]]
then


# trait=BD
for trait in BD SZ
do

if [[ $trait == "BD" ]]
then
gwas_summary="${SNBD_ROOT}/out/scMR/gwas/pgc_bip2021_all.txt"

elif [[ $trait == "SZ" ]]
then

gwas_summary="${SNBD_ROOT}/out/scMR/gwas/PGC3_SCZ_wave3.primary.autosome.public.v3.txt"
fi 


"${SMR}" --bfile "${bfile}" \
--gwas-summary "${gwas_summary}" \
--smr-multi \
--beqtl-summary "${sub_outpath}/SMR_format/mybesd_${cell_type}" \
--out "${sub_outpath}/SMR_out/smr_${trait}_${cell_type}_multi" \
--thread-num ${threads}

done


fi

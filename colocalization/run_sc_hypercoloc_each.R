#!/usr/bin/env Rscript

###############################################################################
# snBD — Multi-trait colocalization of cell-type cis-eQTLs, BD and SZ
#
# Purpose:
#   Use HyPrColoc to identify clusters of traits with a shared association
#   signal in the cis region of each selected gene in one cell type.
#
# Inputs:
#   --cell_type; --sub_outpath, normally out/sceQTL430/hypercoloc.
#   out/sceQTL430/result/out__<cell_type>__cis_eqtls.txt.gz:
#     snps, CHR, BP, REF, ALT, beta, statistic (or SE/se), pvalue, FDR, gene.
#   out/scMR/gwas/pgc_bip2021_all.txt and
#   out/scMR/gwas/PGC3_SCZ_wave3.primary.autosome.public.v3.txt:
#     SNP, CHR, BP, A1, A2, BETA (log OR), SE, P.
#   All datasets must use the same genome build and allele strand.
#
# Outputs:
#   data/<cell_type>/<cell_type>__<gene>.txt: cis-eQTL statistics.
#   result/<cell_type>/<cell_type>__<gene>.txt: HyPrColoc clusters.
#   result/<cell_type>_merge.txt, _QC.txt and _sessionInfo.txt.
#
# Method overview:
#   Select genes with eQTL FDR < 0.05 and test all shared cis variants
#   passing coordinate, allele and effect/SE checks. Treat expression as
#   quantitative and BD/SZ as binary outcomes. Use HyPrColoc defaults
#   for priors, thresholds, LD and cross-trait correlation/overlap inputs.
#
# Dependencies:
#   data.table, hyprcoloc, optparse, R.utils (for compressed input).
#
# Usage:
#   From repository root: bash colocalization/run_sc_hypercoloc.sh
#
###############################################################################

# 1. Packages and repository root --------------------------------------
project_root <- normalizePath(Sys.getenv("SNBD_ROOT", unset = "."), mustWork = TRUE)

library(data.table)
library(hyprcoloc)
library(optparse)

setDTthreads(1L)

# 2. Arguments and analysis parameters ---------------------------------
option_list <- list(
  make_option(c("--cell_type"), type="character", default=NULL, help="cell_type"),
  make_option(c("--sub_outpath"), type="character", default=NULL, help="sub_outpath")
)

opt <- parse_args(OptionParser(option_list=option_list))
print(opt)

cell_type <- opt$cell_type
sub_outpath <- opt$sub_outpath

# REF and ALT in the eQTL file denote BIM columns 5 and 6.
# The eQTL regression counts BIM column 5 (REF).
eqtl_effect_allele <- "REF"
eqtl_fdr_cutoff <- 0.05

if (is.null(cell_type) || is.null(sub_outpath)) stop("Supply both arguments.")
if (!grepl("^[A-Za-z0-9_.-]+$", cell_type)) stop("Invalid cell-type label.")
if (!eqtl_effect_allele %in% c("REF", "ALT")) stop("Specify REF or ALT.")

dir.create(sub_outpath, recursive = TRUE, showWarnings = FALSE)
sub_outpath <- normalizePath(sub_outpath)
out_dir <- file.path(sub_outpath, "result", cell_type)
data_dir <- file.path(sub_outpath, "data", cell_type)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

capture.output(sessionInfo(), file = file.path(sub_outpath, "result", paste0(cell_type, "_sessionInfo.txt")))

# 3. Read and align BD and SZ GWAS statistics ---------------------------
cols <- c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P")
df_BD <- fread(file.path(project_root, "out/scMR/gwas/pgc_bip2021_all.txt"),
               select = cols, colClasses = list(character = c("SNP", "CHR", "A1", "A2")))
df_SZ <- fread(file.path(project_root, "out/scMR/gwas/PGC3_SCZ_wave3.primary.autosome.public.v3.txt"),
               select = cols, colClasses = list(character = c("SNP", "CHR", "A1", "A2")))

df_BD[, `:=`(CHR = sub("^chr", "", CHR), A1 = toupper(A1), A2 = toupper(A2))]
df_SZ[, `:=`(CHR = sub("^chr", "", CHR), A1 = toupper(A1), A2 = toupper(A2))]
for (dd in list(df_BD, df_SZ)) {
  if (anyNA(dd$SNP) || any(!nzchar(dd$SNP)) || anyDuplicated(dd$SNP))
    stop("Resolve missing/duplicate SNP IDs in GWAS.")
}

df_m <- merge(df_BD, df_SZ, by = "SNP", suffixes = c("_BD", "_SZ"))
df_m <- df_m[CHR_BD == CHR_SZ & BP_BD == BP_SZ & CHR_BD %in% as.character(1:22) &
               is.finite(BP_BD) & BP_BD > 0 &
               is.finite(BETA_BD) & is.finite(SE_BD) & SE_BD > 0 &
               is.finite(BETA_SZ) & is.finite(SE_SZ) & SE_SZ > 0]

# Align SZ effects to BD A1; exclude incompatible allele pairs.
df_m <- df_m[((A1_BD == A1_SZ & A2_BD == A2_SZ) |
                (A1_BD == A2_SZ & A2_BD == A1_SZ)) &
               !is.na(A1_BD) & !is.na(A2_BD) & A1_BD != A2_BD &
               nzchar(A1_BD) & nzchar(A2_BD) &
               !A1_BD %in% c("0", ".", "N") & !A2_BD %in% c("0", ".", "N")]
df_m[, BETA_SZ := ifelse(A1_BD == A1_SZ, BETA_SZ, -BETA_SZ)]
df_m <- df_m[, list(SNP, CHR_BD, BP_BD, A1_BD, A2_BD, BETA_BD, SE_BD, P_BD,
                    BETA_SZ, SE_SZ, P_SZ)]
setkey(df_m, SNP)
rm(df_BD, df_SZ, dd); gc()

# 4. Read cis-eQTL statistics and select genes -------------------------
eqtl_file <- file.path(project_root, "out/sceQTL430/result",
                       paste0("out__", cell_type, "__cis_eqtls.txt.gz"))
df <- fread(eqtl_file, colClasses = list(character = c("snps", "CHR", "REF", "ALT", "gene")))
if (!"SE" %in% names(df)) {
  if ("se" %in% names(df)) {
    setnames(df, "se", "SE")
  } else {
    df[, SE := beta / statistic]
  }
}
if (any(is.finite(df$FDR) & (df$FDR < 0 | df$FDR > 1))) stop("Invalid eQTL FDR values.")
if (any(is.finite(df$SE) & df$SE < 0)) stop("Negative SE; verify signed beta/SE statistic.")

# A1 is the allele counted by the eQTL regression.
if (eqtl_effect_allele == "REF") {
  df <- df[, list(SNP = snps, CHR, BP, A1 = REF, A2 = ALT,
                  BETA = beta, SE, P = pvalue, FDR, gene)]
} else {
  df <- df[, list(SNP = snps, CHR, BP, A1 = ALT, A2 = REF,
                  BETA = beta, SE, P = pvalue, FDR, gene)]
}
df[, `:=`(CHR = sub("^chr", "", CHR), A1 = toupper(A1), A2 = toupper(A2))]
setindex(df, gene)

df_sig <- df[is.finite(FDR) & FDR < eqtl_fdr_cutoff & !is.na(gene) & nzchar(gene)]
df_sig <- df_sig[order(FDR)][!duplicated(gene)]
genes <- df_sig$gene
if (any(!grepl("^[A-Za-z0-9_.-]+$", genes))) stop("Invalid gene identifier for output filename.")
print(length(genes))

# 5. Run HyPrColoc for each gene ---------------------------------------
all_results <- vector("list", length(genes))
all_qc <- vector("list", length(genes))

for (i in seq_along(genes)) {
  gene_i <- genes[i]
  print(paste0(i, "_", gene_i))
  df_s <- df[gene == gene_i]
  fwrite(df_s, file.path(data_dir, paste0(cell_type, "__", gene_i, ".txt")), sep = "\t")

  n_common <- n_after_qc <- NA_integer_
  status <- "ok"
  detail <- ""
  df_res <- tryCatch({
    if (anyNA(df_s$SNP) || any(!nzchar(df_s$SNP)) || anyDuplicated(df_s$SNP))
      stop("Missing/duplicate SNP IDs within gene.")

    df_merge_3 <- merge(df_s, df_m[.(df_s$SNP), nomatch = 0L], by = "SNP")
    n_common <- nrow(df_merge_3)
    df_merge_3 <- df_merge_3[CHR == CHR_BD & BP == BP_BD &
                               is.finite(BETA) & is.finite(SE) & SE > 0 &
                               ((A1 == A1_BD & A2 == A2_BD) |
                                  (A1 == A2_BD & A2 == A1_BD))]
    n_after_qc <- nrow(df_merge_3)

    if (n_after_qc < 2L) {
      status <- "skipped_too_few_SNPs"
      NULL
    } else {
      if (uniqueN(df_merge_3$CHR) != 1L) stop("Gene variants span multiple chromosomes.")

      # All matched effects are aligned to BD A1. Palindromic SNPs are
      # included assuming a common strand; do not infer direction from them.
      df_merge_3[, BETA_gene := ifelse(A1 == A1_BD, BETA, -BETA)]
      df_betas <- as.matrix(df_merge_3[, list(gene = BETA_gene, BD = BETA_BD, SZ = BETA_SZ)])
      df_ses <- as.matrix(df_merge_3[, list(gene = SE, BD = SE_BD, SZ = SE_SZ)])
      rsid <- df_merge_3$SNP

      # No empirical cross-trait error correlation/overlap inputs are supplied.
      df_res <- as.data.table(hyprcoloc(df_betas, df_ses,
                                       trait.names = c(gene_i, "BD", "SZ"),
                                       snp.id = rsid,
                                       snpscores = TRUE,
                                       binary.outcomes = c(0, 1, 1))$results)
      df_res[, gene := gene_i]
      df_res
    }
  }, error = function(e) {
    status <<- "error"
    detail <<- conditionMessage(e)
    message(gene_i, ": ", detail)
    NULL
  })

  file <- file.path(out_dir, paste0(cell_type, "__", gene_i, ".txt"))
  if (!is.null(df_res)) {
    fwrite(df_res, file, sep = "\t", na = "NA")
    all_results[[i]] <- df_res
  } else if (file.exists(file)) {
    # Remove a result for this gene if the current analysis failed or was skipped.
    unlink(file)
  }
  all_qc[[i]] <- data.table(gene = gene_i, cell_type = cell_type, status = status,
                            n_eqtl_input = nrow(df_s), n_common = n_common,
                            n_after_QC = n_after_qc, detail = detail)
}

# 6. Merge gene-level results ------------------------------------------
# Use the results from this run, not existing files in the output directory.
df_res <- rbindlist(all_results, fill = TRUE)
if (is.null(df_res) || !ncol(df_res)) df_res <- data.table(gene = character())
fwrite(df_res, file.path(sub_outpath, "result", paste0(cell_type, "_merge.txt")), sep = "\t", na = "NA")

qc <- rbindlist(c(list(data.table(gene = character(), cell_type = character(), status = character(),
                                n_eqtl_input = integer(), n_common = integer(),
                                n_after_QC = integer(), detail = character())), all_qc), fill = TRUE)
fwrite(qc, file.path(sub_outpath, "result", paste0(cell_type, "_QC.txt")), sep = "\t", na = "NA")
if (any(qc$status == "error")) stop("Some genes failed; see the QC file.")

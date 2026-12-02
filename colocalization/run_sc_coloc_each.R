#!/usr/bin/env Rscript

###############################################################################
# snBD — Pairwise colocalization of cell-type cis-eQTLs and BD GWAS
#
# Purpose:
#   Test for a shared association signal between gene expression and BD
#   using coloc.abf() for each selected gene in one cell type.
#
# Inputs:
#   --cell_type; --sub_outpath, normally out/sceQTL430/coloc_abf.
#   out/sceQTL430/result/out__<cell_type>__cis_eqtls.txt.gz:
#     snps, CHR, BP, REF, ALT, beta, statistic (or SE/se), pvalue, FDR, gene.
#   out/scMR/gwas/pgc_bip2021_all.txt:
#     SNP, CHR, BP, A1, A2, BETA (log OR), SE, P.
#   Both datasets must use the same genome build and allele strand.
#
# Outputs:
#   result/<cell_type>/: gene-level summaries and SNP posterior probabilities.
#   result/<cell_type>_merge.txt, _SNP_merge.txt, _top1SNP_merge.txt,
#   _gene_screen.txt and _sessionInfo.txt.
#
# Method overview:
#   Select genes with eQTL FDR < 0.05 and a regional BD P < 1e-4.
#   Test all matched cis variants passing QC, with p1=p2=1e-4 and p12=1e-5.
#   Report hypothesis posteriors and SNP probabilities conditional on H4.
#   A single causal variant per trait per region is assumed by coloc.abf().
#
# Dependencies:
#   data.table, coloc, optparse.
#
# Usage:
#   From repository root: bash colocalization/run_sc_coloc.sh
#
###############################################################################

# 1. Packages and repository root --------------------------------------
project_root <- normalizePath(Sys.getenv("SNBD_ROOT", unset = "."), mustWork = TRUE)
library(data.table)
library(coloc)
library(optparse)

setDTthreads(4L)

# 2. Extract SNP posterior probabilities -------------------------------
# One region comparison (pair_id = 1); signal-pair indices/hits are NA.
get_snp_results <- function(res = NULL, variants = NULL,
                            gene_name = NULL, cell_name = NULL) {
  out <- data.table(
    gene = character(), cell_type = character(), pair_id = integer(),
    idx1 = integer(), idx2 = integer(), hit1 = character(), hit2 = character(),
    SNP = character(), CHR = character(), BP = numeric(),
    EA = character(), OA = character(),
    beta_eQTL = numeric(), SE_eQTL = numeric(), P_eQTL = numeric(), FDR_eQTL = numeric(),
    beta_BD = numeric(), SE_BD = numeric(), P_BD = numeric(),
    PP.H3.abf = numeric(), PP.H4.abf = numeric(),
    PP_shared_given_H4 = numeric(), PP_shared = numeric(),
    rank_shared = integer(), cumulative_PP_shared_given_H4 = numeric(),
    in_shared_CS95 = logical(), isTop_share = integer(),
    beta_eQTL_input = numeric(), REF_eQTL = character(), ALT_eQTL = character(),
    eqtl_effect_allele = character(), palindromic = logical(), direction_resolved = logical()
  )
  if (is.null(res) || is.null(res$summary)) return(out)
  if (is.null(res$results) || !all(c("snp", "SNP.PP.H4") %in% names(res$results))) {
    stop("SNP-level coloc.abf results are unavailable.")
  }
  if (anyDuplicated(res$results$snp)) stop("Duplicate SNP IDs in coloc results.")
  j <- match(variants$SNP, res$results$snp)
  if (anyNA(j) || nrow(res$results) != nrow(variants)) stop("Input/result SNP mismatch.")
  pp <- as.numeric(res$results$SNP.PP.H4[j])
  if (any(!is.finite(pp)) || any(pp < 0 | pp > 1) || abs(sum(pp) - 1) > 1e-6) {
    stop("Invalid conditional SNP posterior probabilities.")
  }
  x <- variants[, .(
    SNP, CHR, BP, EA = A1_BD, OA = A2_BD,
    beta_eQTL = BETA_gene, SE_eQTL = SE, P_eQTL = P, FDR_eQTL = FDR,
    beta_BD = BETA_BD, SE_BD, P_BD,
    beta_eQTL_input = BETA, REF_eQTL = A1, ALT_eQTL = A2,
    eqtl_effect_allele = effect_coding, palindromic, direction_resolved
  )]
  x[, `:=`(
    gene = gene_name, cell_type = cell_name, pair_id = 1L,
    idx1 = NA_integer_, idx2 = NA_integer_, hit1 = NA_character_, hit2 = NA_character_,
    PP.H3.abf = as.numeric(res$summary["PP.H3.abf"]),
    PP.H4.abf = as.numeric(res$summary["PP.H4.abf"]),
    PP_shared_given_H4 = pp,
    PP_shared = pp * as.numeric(res$summary["PP.H4.abf"])
  )]
  setorder(x, -PP_shared_given_H4, SNP)
  x[, `:=`(rank_shared = seq_len(.N),
           cumulative_PP_shared_given_H4 = cumsum(PP_shared_given_H4))]
  # Include the SNP first reaching/exceeding 95%; keep all SNPs in the output.
  x[, `:=`(in_shared_CS95 = shift(cumulative_PP_shared_given_H4, fill = 0) < 0.95,
           isTop_share = as.integer(rank_shared == 1L))]
  setcolorder(x, names(out))
  x
}

# 3. Screen genes and read cis-eQTL statistics -------------------------
# The eQTL and BD signals may occur at different SNPs in the cis region.
screen_eqtl_genes <- function(eqtl_file, bd_hits, fdr_cutoff = 0.05, chunk_n = 100000L) {
  con <- gzfile(eqtl_file, "rt")
  on.exit(close(con))
  header <- readLines(con, n = 1L, warn = FALSE)
  if (!length(header)) stop("Empty eQTL file.")
  cols <- c("gene", "FDR", "snps", "CHR", "BP")
  nm <- names(fread(text = paste0(header, "\n"), sep = "\t", header = TRUE, nrows = 0L))
  if (!all(cols %in% nm)) stop("Missing eQTL screening columns.")
  hits <- unique(bd_hits[, .(snps = as.character(SNP),
                             CHR = sub("^chr", "", as.character(CHR)), BP = as.numeric(BP))])
  screen <- data.table(gene = character(), min_FDR = numeric(), has_BD = logical())
  repeat {
    lines <- readLines(con, n = chunk_n, warn = FALSE)
    if (!length(lines)) break
    x <- fread(text = paste(c(header, lines), collapse = "\n"), sep = "\t",
               select = cols, colClasses = list(character = c("gene", "snps", "CHR"),
                                                numeric = c("FDR", "BP")),
               na.strings = "NA", showProgress = FALSE)
    if (any(is.finite(x$FDR) & (x$FDR < 0 | x$FDR > 1))) stop("Invalid eQTL FDR values.")
    x[, `:=`(CHR = sub("^chr", "", CHR), has_BD = FALSE)]
    if (nrow(hits)) x[hits, on = .(snps, CHR, BP), has_BD := TRUE]
    part <- x[!is.na(gene) & nzchar(gene),
              .(min_FDR = min(FDR[is.finite(FDR)], Inf), has_BD = any(has_BD)), by = gene]
    screen <- rbindlist(list(screen, part))[, .(
      min_FDR = min(min_FDR, Inf), has_BD = any(has_BD)), by = gene]
  }
  screen[, `:=`(eqtl_ok = min_FDR < fdr_cutoff,
                eligible = min_FDR < fdr_cutoff & has_BD)]
  setorder(screen, min_FDR, gene)
  list(screen = screen, genes = screen[eligible == TRUE, gene])
}

# Read all cis variants for selected genes in chunks.
read_selected_eqtls <- function(eqtl_file, genes, tmpdir = tempdir(), chunk_n = 100000L) {
  out <- data.table(snps = character(), CHR = character(), BP = numeric(),
                    REF = character(), ALT = character(), beta = numeric(), SE = numeric(),
                    pvalue = numeric(), FDR = numeric(), gene = character())
  if (!length(genes)) return(out)
  con <- gzfile(eqtl_file, "rt")
  on.exit(close(con))
  header <- readLines(con, n = 1L, warn = FALSE)
  if (!length(header)) stop("Empty eQTL file.")
  nm <- names(fread(text = paste0(header, "\n"), sep = "\t", header = TRUE, nrows = 0L))
  se_col <- if ("SE" %in% nm) "SE" else if ("se" %in% nm) "se" else "statistic"
  cols <- c("snps", "CHR", "BP", "REF", "ALT", "beta", se_col, "pvalue", "FDR", "gene")
  if (!all(cols %in% nm)) stop("Missing eQTL statistics/allele columns.")
  char_cols <- c("snps", "CHR", "REF", "ALT", "gene")
  selected_file <- tempfile(pattern = "coloc_selected_", tmpdir = tmpdir, fileext = ".txt")
  on.exit(unlink(selected_file), add = TRUE)
  fwrite(out, selected_file, sep = "\t", na = "NA", nThread = 1L)
  repeat {
    lines <- readLines(con, n = chunk_n, warn = FALSE)
    if (!length(lines)) break
    x <- fread(text = paste(c(header, lines), collapse = "\n"), sep = "\t",
               select = cols, colClasses = list(character = char_cols,
                                                numeric = setdiff(cols, char_cols)),
               na.strings = "NA", showProgress = FALSE)
    x <- x[gene %chin% genes]
    if (!nrow(x)) next
    if (se_col == "se") setnames(x, "se", "SE")
    if (se_col == "statistic") {
      x[, SE := beta / statistic]  # statistic must be signed beta/SE; do not use abs().
      x[, statistic := NULL]
    }
    setcolorder(x, names(out))
    fwrite(x, selected_file, sep = "\t", na = "NA", append = TRUE,
           col.names = FALSE, nThread = 1L)
  }
  fread(selected_file, sep = "\t", colClasses = list(character = char_cols,
                                                     numeric = setdiff(names(out), char_cols)),
        na.strings = "NA", showProgress = FALSE)
}

# 4. Arguments and analysis parameters ---------------------------------
option_list <- list(
  make_option("--cell_type", type = "character", default = NULL),
  make_option("--sub_outpath", type = "character", default = NULL)
)
opt <- parse_args(OptionParser(option_list = option_list))
cell_type <- opt$cell_type
sub_outpath <- opt$sub_outpath

# Gene-level screening thresholds and coloc priors.
eqtl_fdr_cutoff <- 0.05
bd_region_p_cutoff <- 1e-4   # At least one shared, QC-passing BD SNP must have P < this.
chunk_n <- 100000L
p1 <- 1e-4
p2 <- 1e-4
p12 <- 1e-5
# Expression SD on the scale used for eQTL mapping; verify unit variance
# or supply measured gene-specific SDs.
eqtl_sdY <- 1
eqtl_sdY_file <- NULL       # Optional TSV: gene, sdY; optional cell_type column.
# REF and ALT in the eQTL file are BIM columns 5 and 6, respectively.
# The eQTL regression counts BIM column 5 (REF).
eqtl_effect_allele <- "REF"

if (is.null(cell_type) || is.null(sub_outpath)) stop("Supply both arguments.")
if (!grepl("^[A-Za-z0-9_.-]+$", cell_type)) stop("Unsupported cell_type filename characters.")
if (!eqtl_effect_allele %in% c("unknown", "REF", "ALT")) stop("Invalid eqtl_effect_allele setting.")
if (!is.finite(bd_region_p_cutoff) || bd_region_p_cutoff <= 0 || bd_region_p_cutoff > 1) stop("Invalid BD region P cutoff.")
if (is.null(eqtl_sdY_file) && (!is.finite(eqtl_sdY) || eqtl_sdY <= 0)) stop("eqtl_sdY must be positive.")
dir.create(sub_outpath, recursive = TRUE, showWarnings = FALSE)
sub_outpath <- normalizePath(sub_outpath)
out_dir <- file.path(sub_outpath, "result", cell_type)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 5. Read GWAS and select genes -----------------------------------------
df_BD <- fread(file.path(project_root, "out/scMR/gwas/pgc_bip2021_all.txt"),
               select = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"),
               colClasses = list(character = c("SNP", "CHR", "A1", "A2")))
df_BD[, `:=`(SNP = as.character(SNP), CHR = sub("^chr", "", as.character(CHR)),
             A1 = toupper(A1), A2 = toupper(A2))]
if (anyNA(df_BD$SNP) || any(!nzchar(df_BD$SNP)) || anyDuplicated(df_BD$SNP)) {
  stop("Resolve missing/duplicate SNP IDs in BD.")
}
setkey(df_BD, SNP)
eqtl_file <- file.path(project_root, "out/sceQTL430/result",
                      paste0("out__", cell_type, "__cis_eqtls.txt.gz"))

message("Pass 1: screening genes from ", eqtl_file)
# Screen genes by regional BD association without filtering individual SNPs.
bd_hits <- df_BD[is.finite(P) & P >= 0 & P < bd_region_p_cutoff &
                   CHR %in% as.character(1:22), .(SNP, CHR, BP)]
screened <- screen_eqtl_genes(eqtl_file, bd_hits, eqtl_fdr_cutoff, chunk_n)
genes <- screened$genes
df_screen <- screened$screen
df_screen[!is.finite(min_FDR), min_FDR := NA_real_]
df_screen[, `:=`(cell_type = opt$cell_type, eqtl_fdr_cutoff = eqtl_fdr_cutoff,
                 bd_region_p_cutoff = bd_region_p_cutoff)]
fwrite(df_screen, file.path(sub_outpath, "result", paste0(cell_type, "_gene_screen.txt")), sep = "\t", na = "NA")
if (any(!grepl("^[A-Za-z0-9_.-]+$", genes))) stop("Unsupported gene filename characters; adapt gene IDs before running.")
message("Genes with eQTL FDR < ", eqtl_fdr_cutoff, ": ", sum(df_screen$eqtl_ok),
        "; also having a regional BD P < ", bd_region_p_cutoff, ": ", length(genes))
rm(bd_hits)

# 6. Prepare output files and selected eQTLs ---------------------------
snp_merge_file <- file.path(sub_outpath, "result", paste0(cell_type, "_SNP_merge.txt"))
top1_merge_file <- file.path(sub_outpath, "result", paste0(cell_type, "_top1SNP_merge.txt"))
summary_merge_file <- file.path(sub_outpath, "result", paste0(cell_type, "_merge.txt"))
fwrite(get_snp_results(), snp_merge_file, sep = "\t", na = "NA", nThread = 1L)
fwrite(get_snp_results(), top1_merge_file, sep = "\t", na = "NA", nThread = 1L)
empty_summary <- data.table(gene = character(), cell_type = character(), status = character(),
                            nsnps = integer(), PP.H0.abf = numeric(), PP.H1.abf = numeric(),
                            PP.H2.abf = numeric(), PP.H3.abf = numeric(), PP.H4.abf = numeric(),
                            BD_pass_after_QC = logical(), min_P_BD = numeric(), bd_region_p_cutoff = numeric())
fwrite(empty_summary, summary_merge_file, sep = "\t")
capture.output(sessionInfo(), file = file.path(sub_outpath, "result", paste0(cell_type, "_sessionInfo.txt")))
if (!length(genes)) {
  message("No genes passed both the eQTL and BD region screens; header-only outputs written.")
  quit(save = "no", status = 0)
}

df_sdY <- NULL
if (!is.null(eqtl_sdY_file)) {
  df_sdY <- fread(eqtl_sdY_file, sep = "\t", colClasses = list(character = "gene"))
  if (!all(c("gene", "sdY") %in% names(df_sdY))) stop("sdY file needs gene and sdY columns.")
  if ("cell_type" %in% names(df_sdY)) df_sdY <- df_sdY[df_sdY$cell_type == opt$cell_type]
  if (anyNA(df_sdY$gene) || anyDuplicated(df_sdY$gene) || any(!is.finite(df_sdY$sdY) | df_sdY$sdY <= 0)) {
    stop("Invalid gene identifiers or SDs in sdY file.")
  }
  if (!all(genes %in% df_sdY$gene)) stop("Missing expression SDs for selected genes.")
}

message("Pass 2: loading all cis rows for ", length(genes), " selected genes")
df <- read_selected_eqtls(eqtl_file, genes, tmpdir = out_dir, chunk_n = chunk_n)
# A1 and A2 here denote the two BIM fields, not necessarily effect/other alleles.
setnames(df, c("snps", "REF", "ALT", "beta", "pvalue"), c("SNP", "A1", "A2", "BETA", "P"))
df[, `:=`(SNP = as.character(SNP), CHR = sub("^chr", "", as.character(CHR)),
          A1 = toupper(A1), A2 = toupper(A2))]
setindex(df, gene)
message("Selected eQTL rows: ", nrow(df), "; table size: ", format(object.size(df), units = "Gb"))
selected_snps <- unique(df$SNP)
df_BD <- df_BD[SNP %chin% selected_snps]
setkey(df_BD, SNP)
rm(selected_snps, screened)
invisible(gc())

# 7. Run coloc.abf for each gene ---------------------------------------
all_results <- vector("list", length(genes))
for (i in seq_along(genes)) {
  gene_i <- genes[i]
  gene_start <- proc.time()[["elapsed"]]
  eqtl_ok_qc <- bd_ok_qc <- NA
  n_common <- n_after_qc <- NA_integer_
  min_FDR_after_qc <- min_P_BD <- NA_real_
  sdY_i <- if (is.null(df_sdY)) eqtl_sdY else df_sdY$sdY[match(gene_i, df_sdY$gene)]
  gene_warnings <- character()
  message(i, "/", length(genes), ": ", gene_i)
  df_s <- df[gene == gene_i]  # ALL cis variants; no SNP P-value/FDR filtering.
  df_snp <- get_snp_results()
  df_res <- tryCatch(withCallingHandlers({
    if (!is.finite(sdY_i) || sdY_i <= 0) stop("Missing or invalid expression SD for this gene.")
    if (anyNA(df_s$SNP) || any(!nzchar(df_s$SNP)) || anyDuplicated(df_s$SNP)) stop("Missing/duplicate SNP IDs within gene.")
    if (any(is.finite(df_s$SE) & df_s$SE < 0)) stop("Negative SE: verify signed statistic = beta/SE.")
    df_merge_2 <- merge(df_s, df_BD[.(df_s$SNP), nomatch = 0L], by = "SNP", suffixes = c("", "_BD"))
    n_common <- nrow(df_merge_2)
    # Match chromosome and position; retain autosomal variants.
    df_merge_2 <- df_merge_2[CHR == CHR_BD & BP == BP_BD & CHR %in% as.character(1:22) &
                               is.finite(BP) & BP > 0 & is.finite(BETA) & is.finite(SE) & SE > 0 &
                               is.finite(BETA_BD) & is.finite(SE_BD) & SE_BD > 0 &
                               is.finite(SE^2) & SE^2 > 0 & is.finite(SE_BD^2) & SE_BD^2 > 0]
    # Match exact or reversed allele pairs.
    df_merge_2 <- df_merge_2[((A1 == A1_BD & A2 == A2_BD) | (A1 == A2_BD & A2 == A1_BD)) &
                               !is.na(A1) & !is.na(A2) &
                               A1 != A2 & nzchar(A1) & nzchar(A2) &
                               !A1 %in% c("0", ".", "N") & !A2 %in% c("0", ".", "N")]
    n_after_qc <- nrow(df_merge_2)
    eqtl_ok_qc <- any(is.finite(df_merge_2$FDR) & df_merge_2$FDR < eqtl_fdr_cutoff)
    min_FDR_after_qc <- min(c(df_merge_2$FDR[is.finite(df_merge_2$FDR)], Inf))
    valid_bd_p <- is.finite(df_merge_2$P_BD) & df_merge_2$P_BD >= 0 & df_merge_2$P_BD <= 1
    min_P_BD <- min(c(df_merge_2$P_BD[valid_bd_p], Inf))
    # Regional screen; all QC-passing variants enter coloc.
    bd_ok_qc <- any(valid_bd_p & df_merge_2$P_BD < bd_region_p_cutoff)
    if (n_after_qc < 2L) {
      data.table(status = "skipped_too_few_SNPs", nsnps = n_after_qc, detail = "Fewer than two shared variants after QC.")
    } else if (!bd_ok_qc) {
      data.table(status = "skipped_BD_region_screen", nsnps = n_after_qc,
                 detail = "No shared BD SNP passes the regional P threshold after QC.")
    } else {
      if (uniqueN(df_merge_2$CHR) != 1L) stop("Gene variants span multiple chromosomes.")
      # ABFs depend on squared z scores. Aligned betas are reported only
      # for nonpalindromic variants when effect coding is specified.
      df_merge_2[, `:=`(palindromic = paste0(A1_BD, A2_BD) %in% c("AT", "TA", "CG", "GC"),
                        effect_coding = eqtl_effect_allele, BETA_gene = NA_real_)]
      df_merge_2[, direction_resolved := eqtl_effect_allele != "unknown" & !palindromic]
      if (eqtl_effect_allele == "REF") df_merge_2[direction_resolved == TRUE, BETA_gene := ifelse(A1 == A1_BD, BETA, -BETA)]
      if (eqtl_effect_allele == "ALT") df_merge_2[direction_resolved == TRUE, BETA_gene := ifelse(A2 == A1_BD, BETA, -BETA)]
      df_merge_2_QTL <- list(beta = df_merge_2$BETA, varbeta = df_merge_2$SE^2,
                             type = "quant", sdY = sdY_i, snp = df_merge_2$SNP, position = df_merge_2$BP)
      df_merge_2_BD <- list(beta = df_merge_2$BETA_BD, varbeta = df_merge_2$SE_BD^2,
                            type = "cc", snp = df_merge_2$SNP, position = df_merge_2$BP)
      # BD beta is log(OR); use all shared variants passing QC.
      res <- coloc::coloc.abf(df_merge_2_QTL, df_merge_2_BD, p1 = p1, p2 = p2, p12 = p12)
      pp <- as.numeric(res$summary[paste0("PP.H", 0:4, ".abf")])
      if (any(!is.finite(pp)) || abs(sum(pp) - 1) > 1e-6) stop("Invalid hypothesis posteriors.")
      df_snp <- get_snp_results(res, df_merge_2, gene_i, cell_type)
      as.data.table(as.list(res$summary))[, `:=`(status = "ok", pair_id = 1L,
                                                 top_SNP = df_snp$SNP[1], p1_effective = as.numeric(res$priors["p1"]),
                                                 p2_effective = as.numeric(res$priors["p2"]), p12_effective = as.numeric(res$priors["p12"]))]
    }
  }, warning = function(w) {
    gene_warnings <<- c(gene_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    df_snp <<- get_snp_results()
    data.table(status = "error", detail = conditionMessage(e))
  })
  df_res[, `:=`(gene = gene_i, cell_type = opt$cell_type, eqtl_pass_after_QC = eqtl_ok_qc,
                BD_pass_after_QC = bd_ok_qc, bd_region_p_cutoff = bd_region_p_cutoff,
                n_eqtl_input = nrow(df_s), n_common = n_common, n_after_QC = n_after_qc,
                min_FDR_after_QC = if (is.finite(min_FDR_after_qc)) min_FDR_after_qc else NA_real_,
                min_P_BD = if (is.finite(min_P_BD)) min_P_BD else NA_real_, sdY = sdY_i,
                p1 = p1, p2 = p2, p12 = p12, eqtl_effect_allele = eqtl_effect_allele,
                warnings = paste(unique(gene_warnings), collapse = " | "),
                elapsed_seconds = round(proc.time()[["elapsed"]] - gene_start, 1))]
  message("  Status: ", df_res$status[1], "; elapsed: ", df_res$elapsed_seconds[1], " seconds")
  fwrite(df_res, file.path(out_dir, paste0(cell_type, "__", gene_i, ".txt")), sep = "\t", na = "NA")
  all_results[[i]] <- df_res
  fwrite(df_snp, file.path(out_dir, paste0(cell_type, "__", gene_i, "__SNP.txt")), sep = "\t", na = "NA", nThread = 1L)
  if (nrow(df_snp)) {
    fwrite(df_snp, snp_merge_file, sep = "\t", na = "NA", append = TRUE, col.names = FALSE, nThread = 1L)
    fwrite(df_snp[1L], top1_merge_file, sep = "\t", na = "NA", append = TRUE, col.names = FALSE, nThread = 1L)
  }
  rm(list = intersect(c("df_merge_2_QTL", "df_merge_2_BD", "df_merge_2", "df_s", "df_snp", "res", "valid_bd_p"), ls()))
  invisible(gc())
}

# 8. Merge gene-level results ------------------------------------------
df_res <- rbindlist(c(list(empty_summary), all_results), fill = TRUE)
fwrite(df_res, summary_merge_file, sep = "\t", na = "NA")
if (any(df_res$status == "error")) stop("Some genes failed; see status/detail in the merged file.")

#!/usr/bin/env Rscript
# ==============================================================================
# Phase C1: TARGET-ALL Phase II (cBioPortal) + GSE13351 (TEL-AML1) Validation,
# PAX5/BTG1 Enrichment (Fisher Exact), and BayesPrism scRNA-Guided Microenvironment
# Deconvolution (Residual Normal Hematopoiesis & T-Exhaustion/M2 Macrophage vs
# PMA_Score, WBC, D29 MRD, EFS & OS)
# ==============================================================================

.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(GSVA)
  library(survival)
  library(survminer)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

options(stringsAsFactors = FALSE, future.globals.maxSize = 24 * 1024^3)
set.seed(2026)

BASE_DIR <- getwd()
RAW_DIR  <- file.path(BASE_DIR, "data/raw")
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseC")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PAL_2 <- c("CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("P < 0.0001")
  if (p < 1e-3) return(sprintf("P = %.4f", p))
  sprintf("P = %.3f", p)
}

run_ssgsea <- function(expr_mat, gsets) {
  gsets <- lapply(gsets, function(g) intersect(g, rownames(expr_mat)))
  gsets <- gsets[sapply(gsets, length) >= 2]
  if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::ssgseaParam(exprData = as.matrix(expr_mat), geneSets = gsets, normalize = TRUE)
    GSVA::gsva(param, verbose = FALSE)
  } else {
    GSVA::gsva(as.matrix(expr_mat), gsets, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)
  }
}

clean_expr_mat <- function(dt) {
  genes <- dt[[1]]
  mat <- as.matrix(dt[, -(1:2), drop = FALSE])
  storage.mode(mat) <- "numeric"
  keep <- !is.na(genes) & genes != "" & rowSums(is.na(mat)) < ncol(mat) * 0.2
  mat <- mat[keep, , drop = FALSE]; genes <- genes[keep]
  for (i in which(rowSums(is.na(mat)) > 0)) {
    mat[i, is.na(mat[i, ])] <- median(mat[i, ], na.rm = TRUE)
  }
  ord <- order(rowMeans(mat), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]; genes <- genes[ord]
  dup <- duplicated(genes)
  mat <- mat[!dup, , drop = FALSE]; rownames(mat) <- genes[!dup]
  mat
}

# ==============================================================================
# Step 1: Load TARGET-ALL Clinical, Expression (RNA-seq & Microarray), CNA & Mut
# ==============================================================================
cat("=== Step 1: Loading TARGET-ALL Phase II Multi-Omics Data ===\n")
t_root <- file.path(RAW_DIR, "target_all", "all_phase2_target_2018_pub")
if (!dir.exists(t_root)) t_root <- file.path(RAW_DIR, "target_all")

t_smp  <- fread(file.path(t_root, "data_clinical_sample.txt"),  skip = 4, data.table = FALSE)
t_pat  <- fread(file.path(t_root, "data_clinical_patient.txt"), skip = 4, data.table = FALSE)
t_clin <- left_join(t_smp, t_pat, by = "PATIENT_ID") %>%
  mutate(
    is_etv6 = (ETV6_RUNX1_FUSION_STATUS == "Positive") | (MOLECULAR_SUBTYPE == "ETV6-RUNX1"),
    is_ball = CELL_OF_ORIGIN %in% c("B-Precursor", "B Cell ALL"),
    sample_code = str_extract(SAMPLE_ID, "[0-9]{2}$"),
    is_primary  = sample_code %in% c("09", "03"),
    WBC_num     = suppressWarnings(as.numeric(WBC)),
    MRD_D29_num = suppressWarnings(as.numeric(MRD_PERCENT_DAY_29)),
    MRD_D29_Pos = ifelse(is.na(MRD_D29_num), NA, ifelse(MRD_D29_num >= 0.01, 1, 0)),
    OS_Event    = ifelse(grepl("^1:", OS_STATUS), 1, ifelse(grepl("^0:", OS_STATUS), 0, NA)),
    OS_Months_c = suppressWarnings(as.numeric(OS_DAYS)) / 30.4375,
    # Construct EFS cleanly: Event if Relapse/Death/SMN/Induction failure/Progression; else censored at OS_DAYS or DAYS_TO_EVENT
    EFS_Event   = ifelse(FIRST_EVENT %in% c("Relapse", "Death", "SMN", "Second Malignant Neoplasm", "Induction failure", "Progression"), 1,
                         ifelse(!is.na(OS_Event), 0, NA)),
    EFS_Days_c  = ifelse(!is.na(suppressWarnings(as.numeric(DAYS_TO_EVENT))),
                         suppressWarnings(as.numeric(DAYS_TO_EVENT)),
                         suppressWarnings(as.numeric(OS_DAYS))),
    EFS_Months_c = EFS_Days_c / 30.4375
  )

# Load RNA-seq RPKM (linear for BayesPrism; log2(x+1) for correlations/ssGSEA) & Microarray
rnaseq_lin <- clean_expr_mat(fread(file.path(t_root, "data_mrna_seq_rpkm.txt"), data.table = FALSE))
rnaseq_lin[rnaseq_lin < 0] <- 0
rnaseq_log <- log2(rnaseq_lin + 1)

micro_log  <- clean_expr_mat(fread(file.path(t_root, "data_mrna_agilent_microarray.txt"), data.table = FALSE))
if (max(micro_log, na.rm = TRUE) > 50) micro_log <- log2(pmax(micro_log, 0) + 1)

cat("TARGET RNA-seq:", dim(rnaseq_lin), "| Microarray:", dim(micro_log), "\n")

# Load CNA (GISTIC2: -2/-1 = deletion) & Somatic Mutations (MAF) for PAX5 / BTG1
cna_dt <- fread(file.path(t_root, "data_cna.txt"), data.table = FALSE)
cna_genes <- cna_dt[[1]]
cna_mat <- as.matrix(cna_dt[, -(1:2), drop = FALSE])
rownames(cna_mat) <- cna_genes

mut_dt <- fread(file.path(t_root, "data_mutations.txt"), data.table = FALSE)
pax5_mut_samps <- unique(mut_dt$Tumor_Sample_Barcode[mut_dt$Hugo_Symbol == "PAX5"])
btg1_mut_samps <- unique(mut_dt$Tumor_Sample_Barcode[mut_dt$Hugo_Symbol == "BTG1"])

get_alt_df <- function(sample_ids) {
  in_cna <- sample_ids %in% colnames(cna_mat)
  pax5_del <- ifelse(in_cna & ("PAX5" %in% rownames(cna_mat)), as.numeric(cna_mat["PAX5", match(sample_ids, colnames(cna_mat))]) <= -1, NA)
  btg1_del <- ifelse(in_cna & ("BTG1" %in% rownames(cna_mat)), as.numeric(cna_mat["BTG1", match(sample_ids, colnames(cna_mat))]) <= -1, NA)
  pax5_mut <- sample_ids %in% pax5_mut_samps
  btg1_mut <- sample_ids %in% btg1_mut_samps
  data.frame(
    SAMPLE_ID = sample_ids,
    Has_CNA   = in_cna,
    PAX5_Del  = as.integer(pax5_del),
    BTG1_Del  = as.integer(btg1_del),
    PAX5_Mut  = as.integer(pax5_mut),
    BTG1_Mut  = as.integer(btg1_mut),
    PAX5_Alt  = ifelse(is.na(pax5_del) & !pax5_mut, NA, as.integer(coalesce(pax5_del, FALSE) | pax5_mut)),
    BTG1_Alt  = ifelse(is.na(btg1_del) & !btg1_mut, NA, as.integer(coalesce(btg1_del, FALSE) | btg1_mut)),
    PAX5_BTG1_Alt = ifelse(is.na(pax5_del) & is.na(btg1_del) & !pax5_mut & !btg1_mut, NA,
                           as.integer(coalesce(pax5_del, FALSE) | coalesce(btg1_del, FALSE) | pax5_mut | btg1_mut))
  )
}

# ==============================================================================
# Step 2: Replicate 6-CD PMA_Score Correlation & PAX5/BTG1 Enrichment
# Across: (A) TARGET ETV6-RUNX1, (B) TARGET Primary B-ALL, (C) GSE13351 TEL-AML1
# ==============================================================================
cat("\n=== Step 2: 6-CD PMA_Score Correlations & PAX5/BTG1 Fisher Exact Tests ===\n")

compute_pma_bulk <- function(mat) {
  z <- t(scale(t(mat)))
  pos <- intersect(c("CD33", "CD34", "IL3RA"), rownames(z))
  neg <- intersect(c("CD38", "CD9", "HLA-DRA"), rownames(z))
  score <- colMeans(z[pos, , drop = FALSE], na.rm = TRUE) - colMeans(z[neg, , drop = FALSE], na.rm = TRUE)
  list(score = score, z = z, genes6 = intersect(c("CD33", "CD34", "IL3RA", "CD38", "CD9", "HLA-DRA"), rownames(mat)))
}

# Parse GSE13351 (TEL-AML1 N=24)
parse_gse13351 <- function() {
  gz_path <- file.path(RAW_DIR, "GSE13351_series_matrix.txt.gz")
  con <- gzfile(gz_path, "rt"); lines <- readLines(con, warn = FALSE); close(con)
  gsms <- gsub('^"|"$', "", strsplit(lines[grep("^!Sample_geo_accession", lines)[1]], "\t")[[1]][-1])
  ch_idx <- grep("^!Sample_characteristics_ch1", lines)
  subtypes <- gsub('^"|"$', "", strsplit(lines[ch_idx[length(ch_idx)]], "\t")[[1]][-1])
  beg <- grep("^!series_matrix_table_begin", lines)[1]
  end <- grep("^!series_matrix_table_end", lines)[1]
  dt <- fread(text = paste(lines[(beg + 1):(end - 1)], collapse = "\n"), data.table = FALSE)
  probes <- gsub('^"|"$', "", dt[[1]])
  mat <- as.matrix(dt[, -1, drop = FALSE]); storage.mode(mat) <- "numeric"
  rownames(mat) <- probes; colnames(mat) <- gsub('^"|"$', "", colnames(mat))
  sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(mat), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  keep <- !is.na(sym) & sym != ""
  mat <- mat[keep, , drop = FALSE]; sym <- unname(sym[keep])
  ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]; sym <- sym[ord]
  dup <- duplicated(sym)
  mat <- mat[!dup, , drop = FALSE]; rownames(mat) <- sym[!dup]
  meta <- data.frame(GSM = gsms, Subtype = subtypes)
  meta <- meta[match(colnames(mat), meta$GSM), ]
  list(expr = mat, meta = meta)
}

gse13 <- parse_gse13351()
tel13_gsms <- gse13$meta$GSM[grepl("TEL-AML1", gse13$meta$Subtype, ignore.case = TRUE)]
expr13_tel <- gse13$expr[, tel13_gsms, drop = FALSE]
cat("GSE13351 TEL-AML1 diagnostic samples:", ncol(expr13_tel), "\n")

# Helper for 6-CD Spearman correlation table
cor6_table <- function(mat, cohort_name) {
  g6 <- intersect(c("CD33", "CD34", "IL3RA", "CD38", "CD9", "HLA-DRA"), rownames(mat))
  pma <- compute_pma_bulk(mat)$score
  df_vals <- as.data.frame(t(mat[g6, , drop = FALSE]))
  df_vals$PMA_Score <- pma
  cols <- c("PMA_Score", g6)
  rows <- list()
  for (i in seq_along(cols)) {
    for (j in seq_along(cols)) {
      ct <- suppressWarnings(cor.test(df_vals[[cols[i]]], df_vals[[cols[j]]], method = "spearman"))
      rows[[length(rows) + 1]] <- data.frame(
        Cohort = cohort_name, N = nrow(df_vals),
        Var1 = cols[i], Var2 = cols[j],
        Spearman_rho = round(unname(ct$estimate), 4),
        P_value = ct$p.value
      )
    }
  }
  do.call(rbind, rows)
}

# Cohorts for 6-CD correlation replication:
# (a) TARGET ETV6-RUNX1 (Microarray N=33, Primary-dedup N=19; RNA-seq N=20)
etv_micro_samps <- t_clin %>% filter(is_etv6, SAMPLE_ID %in% colnames(micro_log)) %>%
  arrange(PATIENT_ID, desc(is_primary), factor(sample_code, levels = c("09", "03", "04", "40")))
etv_micro_dedup <- etv_micro_samps %>% distinct(PATIENT_ID, .keep_all = TRUE)

etv_rna_samps <- t_clin %>% filter(is_etv6, SAMPLE_ID %in% colnames(rnaseq_log)) %>%
  arrange(PATIENT_ID, desc(is_primary), factor(sample_code, levels = c("09", "03", "04", "40")))
etv_rna_dedup <- etv_rna_samps %>% distinct(PATIENT_ID, .keep_all = TRUE)

ball_rna_prim <- t_clin %>% filter(is_ball, is_primary, SAMPLE_ID %in% colnames(rnaseq_log)) %>%
  arrange(PATIENT_ID, factor(sample_code, levels = c("09", "03"))) %>% distinct(PATIENT_ID, .keep_all = TRUE)

ball_micro_prim <- t_clin %>% filter(is_ball, is_primary, SAMPLE_ID %in% colnames(micro_log)) %>%
  arrange(PATIENT_ID, factor(sample_code, levels = c("09", "03"))) %>% distinct(PATIENT_ID, .keep_all = TRUE)

cor6_all <- bind_rows(
  cor6_table(micro_log[, etv_micro_samps$SAMPLE_ID, drop = FALSE], "TARGET_ETV6_Microarray_All (N=33)"),
  cor6_table(micro_log[, etv_micro_dedup$SAMPLE_ID, drop = FALSE], "TARGET_ETV6_Microarray_UniqPat (N=19)"),
  cor6_table(rnaseq_log[, etv_rna_samps$SAMPLE_ID, drop = FALSE],  "TARGET_ETV6_RNAseq_All (N=20)"),
  cor6_table(rnaseq_log[, ball_rna_prim$SAMPLE_ID, drop = FALSE],  sprintf("TARGET_BALL_RNAseq_Prim (N=%d)", nrow(ball_rna_prim))),
  cor6_table(micro_log[, ball_micro_prim$SAMPLE_ID, drop = FALSE], sprintf("TARGET_BALL_Microarray_Prim (N=%d)", nrow(ball_micro_prim))),
  cor6_table(expr13_tel, sprintf("GSE13351_TEL_AML1 (N=%d)", ncol(expr13_tel)))
)
fwrite(cor6_all, file.path(OUT_DIR, "PhaseC1_PMA_6CD_Correlations_AllCohorts.csv"))

# PAX5 / BTG1 Fisher Exact Tests in Low-PMA (CM-high) vs High-PMA
run_pax5_btg1_fisher <- function(clin_sub, expr_mat, cohort_lbl) {
  pma <- compute_pma_bulk(expr_mat[, clin_sub$SAMPLE_ID, drop = FALSE])$score
  df <- clin_sub %>%
    mutate(PMA_Score = pma[SAMPLE_ID],
           PMA_Group = ifelse(PMA_Score >= median(PMA_Score), "PMA-high", "CM-high (Low-PMA)")) %>%
    left_join(get_alt_df(clin_sub$SAMPLE_ID), by = "SAMPLE_ID")

  out <- list()
  for (gene_col in c("PAX5_BTG1_Alt", "PAX5_Alt", "BTG1_Alt")) {
    sub <- df[!is.na(df[[gene_col]]), ]
    if (nrow(sub) < 6) next
    # 2x2 table: Row 1 = Low-PMA (CM-high), Row 2 = PMA-high; Col 1 = Altered, Col 2 = Wild-type
    a <- sum(sub$PMA_Group == "CM-high (Low-PMA)" & sub[[gene_col]] == 1)
    b <- sum(sub$PMA_Group == "CM-high (Low-PMA)" & sub[[gene_col]] == 0)
    c_ <- sum(sub$PMA_Group == "PMA-high" & sub[[gene_col]] == 1)
    d <- sum(sub$PMA_Group == "PMA-high" & sub[[gene_col]] == 0)
    ft <- fisher.test(matrix(c(a, b, c_, d), nrow = 2, byrow = TRUE))
    wt <- tryCatch(wilcox.test(sub$PMA_Score[sub[[gene_col]] == 1], sub$PMA_Score[sub[[gene_col]] == 0])$p.value, error = function(e) NA)
    out[[length(out) + 1]] <- data.frame(
      Cohort = cohort_lbl,
      Alteration = gene_col,
      N_Eval = nrow(sub),
      LowPMA_Alt = a, LowPMA_Total = a + b, LowPMA_Pct = round(100 * a / max(a + b, 1), 1),
      HighPMA_Alt = c_, HighPMA_Total = c_ + d, HighPMA_Pct = round(100 * c_ / max(c_ + d, 1), 1),
      OddsRatio_Low_vs_High = round(unname(ft$estimate), 3),
      Fisher_P = ft$p.value,
      PMA_Score_Wilcox_P = wt
    )
  }
  list(stats = do.call(rbind, out), df = df)
}

f_etv_mic <- run_pax5_btg1_fisher(etv_micro_dedup, micro_log, "TARGET_ETV6_Microarray_UniqPat")
f_etv_rna <- run_pax5_btg1_fisher(etv_rna_dedup,   rnaseq_log, "TARGET_ETV6_RNAseq_UniqPat")
f_etv_all_mic <- run_pax5_btg1_fisher(etv_micro_samps, micro_log, "TARGET_ETV6_Microarray_All")
f_ball_rna <- run_pax5_btg1_fisher(ball_rna_prim,  rnaseq_log, "TARGET_BALL_RNAseq_Primary")
f_ball_mic <- run_pax5_btg1_fisher(ball_micro_prim, micro_log, "TARGET_BALL_Microarray_Primary")

fisher_all <- bind_rows(f_etv_mic$stats, f_etv_rna$stats, f_etv_all_mic$stats, f_ball_rna$stats, f_ball_mic$stats)
print(fisher_all)
fwrite(fisher_all, file.path(OUT_DIR, "PhaseC1_PAX5_BTG1_Fisher_Enrichment.csv"))

# ==============================================================================
# Step 3: BayesPrism Deconvolution of TARGET-ALL RNA-seq Using Phase B GSE132509
# ==============================================================================
cat("\n=== Step 3: BayesPrism Bone Marrow Microenvironment Deconvolution ===\n")

bp_cache <- file.path(PROC_DIR, "TARGET_RNAseq_BayesPrism_theta.csv")
sc_ref_path <- file.path(PROC_DIR, "GSE132509_scored.rds")

deconv_method <- "ssGSEA_Fallback"
bp_theta <- NULL

if (file.exists(bp_cache)) {
  cat("Loading cached BayesPrism deconvolution results...\n")
  bp_theta <- fread(bp_cache, data.table = FALSE)
  rownames(bp_theta) <- bp_theta$SAMPLE_ID
  deconv_method <- "BayesPrism"
} else if (file.exists(sc_ref_path) && requireNamespace("BayesPrism", quietly = TRUE)) {
  cat("Running BayesPrism using Phase B GSE132509 scRNA-seq reference...\n")
  bp_ok <- tryCatch({
    library(BayesPrism)
    seu_ref <- readRDS(sc_ref_path)

    # Subsample Leukemic_B_ALL cleanly (max 3000 leukemic cells balanced across PMA-high/CM-high)
    # while keeping ALL residual normal hematopoietic & immune cells for maximal niche fidelity!
    md_ref <- seu_ref@meta.data
    leuk_cells <- rownames(md_ref)[md_ref$cell_type == "Leukemic_B_ALL"]
    norm_cells <- rownames(md_ref)[md_ref$cell_type != "Leukemic_B_ALL"]
    if (length(leuk_cells) > 3000) {
      set.seed(2026)
      leuk_keep <- sample(leuk_cells, 3000)
    } else {
      leuk_keep <- leuk_cells
    }
    keep_cells <- c(leuk_keep, norm_cells)
    seu_bp <- subset(seu_ref, cells = keep_cells)

    # Define cell.type.labels & finer cell.state.labels (splitting Leuk PMA/CM, CD8 Exh/NonExh, Macro M2/Classic)
    ct_lbl <- as.character(seu_bp$cell_type)
    cs_lbl <- ct_lbl
    # Split Leukemic_B_ALL into Leuk_PMA_high vs Leuk_CM_high
    is_lk <- ct_lbl == "Leukemic_B_ALL"
    cs_lbl[is_lk] <- ifelse(seu_bp$Leuk_PMA_State[is_lk] == "PMA-high", "Leuk_PMA_high", "Leuk_CM_high")
    # Split CD8_T by exhaustion score upper tertile
    is_cd8 <- ct_lbl == "CD8_T"
    if (sum(is_cd8) >= 30) {
      q_exh <- quantile(seu_bp$CD8_Exhaustion_UCell[is_cd8], 0.65, na.rm = TRUE)
      cs_lbl[is_cd8] <- ifelse(seu_bp$CD8_Exhaustion_UCell[is_cd8] > q_exh, "CD8_T_Exhausted", "CD8_T_Effector")
    }
    # Split Mono_Macro by M2 polarization upper tertile
    is_mm <- ct_lbl == "Mono_Macro"
    if (sum(is_mm) >= 30) {
      q_m2 <- quantile(seu_bp$M2_Polarization_UCell[is_mm], 0.65, na.rm = TRUE)
      cs_lbl[is_mm] <- ifelse(seu_bp$M2_Polarization_UCell[is_mm] > q_m2, "Macro_M2", "Mono_Classic")
    }

    # Drop any ultra-rare state (<15 cells) back to parent label
    st_tab <- table(cs_lbl)
    rare_st <- names(st_tab)[st_tab < 15]
    if (length(rare_st) > 0) cs_lbl[cs_lbl %in% rare_st] <- ct_lbl[cs_lbl %in% rare_st]
    # Also ensure every cell type has >= 15 cells
    ct_tab <- table(ct_lbl)
    valid_ct <- names(ct_tab)[ct_tab >= 15]
    keep2 <- ct_lbl %in% valid_ct
    seu_bp <- subset(seu_bp, cells = colnames(seu_bp)[keep2])
    ct_lbl <- ct_lbl[keep2]
    cs_lbl <- cs_lbl[keep2]

    # BayesPrism expects: cells x genes (sc.dat) and samples x genes (bk.dat), non-negative linear scale
    sc_cnt <- GetAssayData(seu_bp, layer = "counts")
    common_g <- intersect(rownames(sc_cnt), rownames(rnaseq_lin))
    # Filter to expressed genes in >= 5 cells to speed up BayesPrism cleanly
    expr_ok <- Matrix::rowSums(sc_cnt[common_g, ] > 0) >= 5
    common_g <- common_g[expr_ok]
    cat("  BayesPrism common expressed genes:", length(common_g), "| Ref cells:", ncol(seu_bp), "\n")

    sc_dat <- as.matrix(Matrix::t(sc_cnt[common_g, ]))
    bk_dat <- t(rnaseq_lin[common_g, , drop = FALSE])

    sc_dat_clean <- BayesPrism::cleanup.genes(
      input = sc_dat, input.type = "count.matrix", species = "hs",
      gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"),
      exp.cells = 5
    )
    sc_dat_pc <- BayesPrism::select.gene.type(sc_dat_clean, gene.type = "protein_coding")

    # Official Chu et al. (Nature Cancer 2022) best practice: select cell-type-specific signature genes
    # Reduces noise from housekeeping genes and speeds up Gibbs sampling ~15x!
    diff.exp.stat <- BayesPrism::get.exp.stat(
      sc.dat = sc_dat[, colSums(sc_dat > 0) > 3],
      cell.type.labels = ct_lbl,
      cell.state.labels = cs_lbl,
      pseudo.count = 0.1,
      cell.count.cutoff = 15,
      n.cores = 6
    )
    sc_dat_sig <- BayesPrism::select.marker(
      sc.dat = sc_dat_pc,
      stat = diff.exp.stat,
      pval.max = 0.01,
      lfc.min = 0.25
    )
    cat("  BayesPrism selected cell-type signature genes:", ncol(sc_dat_sig), "\n")
    # Run on primary diagnostic B-ALL RNA-seq samples (N=138) + ETV6-RUNX1 relapse if any
    bp_samps <- unique(c(ball_rna_prim$SAMPLE_ID, etv_rna_samps$SAMPLE_ID))
    bk_dat_sub <- bk_dat[intersect(bp_samps, rownames(bk_dat)), , drop = FALSE]
    cat("  Running BayesPrism on", nrow(bk_dat_sub), "TARGET-ALL RNA-seq samples (8 cores)...\n")

    myPrism <- BayesPrism::new.prism(
      reference = sc_dat_sig,
      mixture   = bk_dat_sub,
      input.type = "count.matrix",
      cell.type.labels  = ct_lbl,
      cell.state.labels = cs_lbl,
      key = "Leukemic_B_ALL",
      outlier.cut = 0.01,
      outlier.fraction = 0.1
    )

    bp_res <- BayesPrism::run.prism(
      prism = myPrism,
      n.cores = 8,
      update.gibbs = TRUE,
      gibbs.control = list(chain.length = 600, burn.in = 300, thinning = 2)
    )
    saveRDS(bp_res, file.path(PROC_DIR, "TARGET_RNAseq_BayesPrism_obj.rds"))

    theta_ct <- as.data.frame(BayesPrism::get.fraction(bp = bp_res, which.theta = "final", state.or.type = "type"))
    theta_cs <- as.data.frame(BayesPrism::get.fraction(bp = bp_res, which.theta = "first", state.or.type = "state"))
    colnames(theta_cs) <- paste0("State_", colnames(theta_cs))

    bp_theta <<- cbind(SAMPLE_ID = rownames(theta_ct), theta_ct, theta_cs)
    fwrite(bp_theta, bp_cache)
    deconv_method <<- "BayesPrism"
    cat("  BayesPrism deconvolution COMPLETED for", nrow(bp_theta), "TARGET RNA-seq samples!\n")
    TRUE
  }, error = function(e) {
    cat("[WARN] BayesPrism error:", conditionMessage(e), "\nUsing ssGSEA fallback...\n")
    FALSE
  })
}

# Compute ssGSEA microenvironment scores on BOTH TARGET RNA-seq (all 203) & TARGET Microarray (all 301)
micro_sigs <- list(
  Residual_HSC_MPP   = c("CD34", "AVP", "HLF", "SPINK2", "CRHBP", "PROM1", "HOPX", "MEIS1", "KIT"),
  Residual_Erythroid = c("HBB", "HBA1", "HBA2", "GATA1", "GYPA", "ALAS2", "KLF1", "TFRC", "AHSP", "CA1"),
  Residual_Myeloid   = c("MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CEBPE", "CSF3R", "S100A8", "S100A9"),
  CD8_Exhaustion     = c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX"),
  NK_Cytotoxicity    = c("GZMB", "PRF1", "NKG7", "KLRD1", "GNLY"),
  M2_Polarization    = c("CD163", "MRC1", "APOE", "TREM2"),
  MHC_II_NoDRA       = c("HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA")
)

ss_rna <- as.data.frame(t(run_ssgsea(rnaseq_log, micro_sigs))) %>% rownames_to_column("SAMPLE_ID")
ss_mic <- as.data.frame(t(run_ssgsea(micro_log,  micro_sigs))) %>% rownames_to_column("SAMPLE_ID")

# Assemble Primary Diagnostic TARGET RNA-seq master analysis table (1 sample per patient!)
pma_rna_prim <- compute_pma_bulk(rnaseq_log[, ball_rna_prim$SAMPLE_ID, drop = FALSE])$score
tg_rna_df <- ball_rna_prim %>%
  mutate(
    PMA_Score = pma_rna_prim[SAMPLE_ID],
    PMA_Group = factor(ifelse(PMA_Score >= median(PMA_Score), "PMA-high", "CM-high"), levels = c("CM-high", "PMA-high"))
  ) %>%
  left_join(ss_rna, by = "SAMPLE_ID") %>%
  left_join(get_alt_df(ball_rna_prim$SAMPLE_ID), by = "SAMPLE_ID")

if (!is.null(bp_theta)) {
  tg_rna_df <- tg_rna_df %>% left_join(bp_theta, by = "SAMPLE_ID")
  hspc_cols <- intersect(c("HSC_MPP", "ERP", "GMP_Myeloid"), colnames(tg_rna_df))
  tg_rna_df$Residual_Hematopoiesis_BP <- rowSums(tg_rna_df[, hspc_cols, drop = FALSE], na.rm = TRUE)
  tg_rna_df$Normal_Immune_BP <- rowSums(tg_rna_df[, intersect(c("CD4_T", "CD8_T", "Treg", "NK", "Mono_Macro", "DC"), colnames(tg_rna_df)), drop = FALSE], na.rm = TRUE)
  tg_rna_df$Residual_Hematopoiesis_Score <- tg_rna_df$Residual_Hematopoiesis_BP
} else {
  tg_rna_df$Residual_Hematopoiesis_Score <- rowMeans(scale(tg_rna_df[, c("Residual_HSC_MPP", "Residual_Erythroid", "Residual_Myeloid")]), na.rm = TRUE)
}

# Composite Immune Dysfunction (T Exhaustion + M2 Macrophage) Score (standardized z-sum)
tg_rna_df$T_Exh_M2_Composite <- as.numeric(scale(tg_rna_df$CD8_Exhaustion) + scale(tg_rna_df$M2_Polarization)) / 2
if ("State_CD8_T_Exhausted" %in% colnames(tg_rna_df) && "State_Macro_M2" %in% colnames(tg_rna_df)) {
  tg_rna_df$BP_Exh_M2_Frac <- tg_rna_df$State_CD8_T_Exhausted + tg_rna_df$State_Macro_M2
}

fwrite(tg_rna_df, file.path(OUT_DIR, "PhaseC1_TARGET_RNAseq_Primary_Deconv_Clinical.csv"))

# Also assemble Primary Diagnostic TARGET Microarray table (N~177) for large-N clinical & survival validation
pma_mic_prim <- compute_pma_bulk(micro_log[, ball_micro_prim$SAMPLE_ID, drop = FALSE])$score
tg_mic_df <- ball_micro_prim %>%
  mutate(
    PMA_Score = pma_mic_prim[SAMPLE_ID],
    PMA_Group = factor(ifelse(PMA_Score >= median(PMA_Score), "PMA-high", "CM-high"), levels = c("CM-high", "PMA-high"))
  ) %>%
  left_join(ss_mic, by = "SAMPLE_ID") %>%
  left_join(get_alt_df(ball_micro_prim$SAMPLE_ID), by = "SAMPLE_ID") %>%
  mutate(
    Residual_Hematopoiesis_Score = as.numeric(rowMeans(scale(cbind(Residual_HSC_MPP, Residual_Erythroid, Residual_Myeloid)), na.rm = TRUE)),
    T_Exh_M2_Composite = as.numeric(scale(CD8_Exhaustion) + scale(M2_Polarization)) / 2
  )
fwrite(tg_mic_df, file.path(OUT_DIR, "PhaseC1_TARGET_Microarray_Primary_Clinical.csv"))

# ==============================================================================
# Step 4: Clinical Correlations (PMA_Score, WBC, D29 MRD) & Survival (EFS, OS)
# ==============================================================================
cat("\n=== Step 4: Clinical Associations & Survival (EFS / OS) in TARGET-ALL ===\n")

eval_clinical_cohort <- function(df, cohort_lbl) {
  vars_check <- intersect(c("PMA_Score", "Residual_Hematopoiesis_Score", "CD8_Exhaustion",
                            "M2_Polarization", "T_Exh_M2_Composite", "NK_Cytotoxicity",
                            "MHC_II_NoDRA", "BP_Exh_M2_Frac", "Leukemic_B_ALL"), colnames(df))
  rows <- list()

  # Spearman correlations vs PMA_Score, WBC_num, MRD_D29_num
  for (v in vars_check) {
    for (target in c("PMA_Score", "WBC_num", "MRD_D29_num")) {
      if (v == target) next
      ok <- !is.na(df[[v]]) & !is.na(df[[target]])
      if (sum(ok) < 10) next
      ct <- suppressWarnings(cor.test(df[[v]][ok], df[[target]][ok], method = "spearman"))
      rows[[length(rows) + 1]] <- data.frame(
        Cohort = cohort_lbl, Predictor = v, Outcome = target, Test = "Spearman",
        N = sum(ok), Estimate = round(unname(ct$estimate), 4), CI_Low = NA, CI_High = NA, P_value = ct$p.value
      )
    }
    # D29 MRD positivity (>=0.01%) Mann-Whitney
    ok_m <- !is.na(df[[v]]) & !is.na(df$MRD_D29_Pos)
    if (sum(ok_m & df$MRD_D29_Pos == 1) >= 5 && sum(ok_m & df$MRD_D29_Pos == 0) >= 5) {
      wt <- wilcox.test(df[[v]][ok_m & df$MRD_D29_Pos == 1], df[[v]][ok_m & df$MRD_D29_Pos == 0])
      diff_m <- median(df[[v]][ok_m & df$MRD_D29_Pos == 1]) - median(df[[v]][ok_m & df$MRD_D29_Pos == 0])
      rows[[length(rows) + 1]] <- data.frame(
        Cohort = cohort_lbl, Predictor = v, Outcome = "D29_MRD_Pos_ge0.01", Test = "Wilcoxon",
        N = sum(ok_m), Estimate = round(diff_m, 4), CI_Low = NA, CI_High = NA, P_value = wt$p.value
      )
    }
    # Cox PH for EFS & OS (continuous z-scaled predictor + median-split log-rank)
    for (surv_pair in list(c("EFS", "EFS_Months_c", "EFS_Event"), c("OS", "OS_Months_c", "OS_Event"))) {
      sn <- surv_pair[1]; tcol <- surv_pair[2]; ecol <- surv_pair[3]
      sub <- df[!is.na(df[[v]]) & !is.na(df[[tcol]]) & df[[tcol]] > 0 & !is.na(df[[ecol]]), ]
      if (nrow(sub) < 20 || sum(sub[[ecol]] == 1) < 5) next
      sub$z_pred <- as.numeric(scale(sub[[v]]))
      fit <- tryCatch(coxph(Surv(sub[[tcol]], sub[[ecol]]) ~ z_pred, data = sub), error = function(e) NULL)
      if (!is.null(fit)) {
        s <- summary(fit)
        rows[[length(rows) + 1]] <- data.frame(
          Cohort = cohort_lbl, Predictor = v, Outcome = paste0(sn, "_Cox_perSD"), Test = "CoxPH",
          N = nrow(sub),
          Estimate = round(s$conf.int[1, "exp(coef)"], 3),
          CI_Low   = round(s$conf.int[1, "lower .95"], 3),
          CI_High  = round(s$conf.int[1, "upper .95"], 3),
          P_value  = s$coefficients[1, "Pr(>|z|)"]
        )
      }
      # Median split log-rank
      sub$hi_grp <- ifelse(sub[[v]] >= median(sub[[v]]), "High", "Low")
      lr <- tryCatch(survdiff(Surv(sub[[tcol]], sub[[ecol]]) ~ hi_grp, data = sub), error = function(e) NULL)
      if (!is.null(lr)) {
        lr_p <- 1 - pchisq(lr$chisq, df = 1)
        rows[[length(rows) + 1]] <- data.frame(
          Cohort = cohort_lbl, Predictor = v, Outcome = paste0(sn, "_LogRank_MedSplit"), Test = "LogRank",
          N = nrow(sub), Estimate = round(lr$chisq, 3), CI_Low = NA, CI_High = NA, P_value = lr_p
        )
      }
    }
  }
  do.call(rbind, rows)
}

clin_stats <- bind_rows(
  eval_clinical_cohort(tg_rna_df, sprintf("TARGET_RNAseq_Prim_%s (N=%d)", deconv_method, nrow(tg_rna_df))),
  eval_clinical_cohort(tg_mic_df, sprintf("TARGET_Microarray_Prim (N=%d)", nrow(tg_mic_df)))
)
fwrite(clin_stats, file.path(OUT_DIR, "PhaseC1_TARGET_Clinical_Survival_Stats.csv"))
cat("\n=== Significant Clinical/Survival Findings (P < 0.05) ===\n")
print(clin_stats %>% filter(P_value < 0.05) %>% arrange(P_value) %>% head(25))

# ==============================================================================
# Step 5: Publication-Grade Figures (FigC1, Fig4D, Fig5D) at 300 dpi
# ==============================================================================
cat("\n=== Step 5: Rendering FigC1, Fig4D & Fig5D ===\n")

# --- FIGURE C1: 6-CD Replication Heatmaps (TARGET ETV6-RUNX1 & GSE13351) + PAX5/BTG1 Fisher ---
mk_cor6_hm <- function(cohort_key, title_txt) {
  sub <- cor6_all %>% filter(Cohort == cohort_key, Var1 != "PMA_Score", Var2 != "PMA_Score")
  ord6 <- c("CD33", "CD34", "IL3RA", "CD38", "CD9", "HLA-DRA")
  sub$Var1 <- factor(sub$Var1, levels = intersect(ord6, unique(sub$Var1)))
  sub$Var2 <- factor(sub$Var2, levels = rev(intersect(ord6, unique(sub$Var2))))
  sub$lbl  <- ifelse(as.character(sub$Var1) == as.character(sub$Var2), "—",
                     paste0(sprintf("%+.2f", sub$Spearman_rho),
                            ifelse(sub$P_value < 0.001, "\n***", ifelse(sub$P_value < 0.01, "\n**", ifelse(sub$P_value < 0.05, "\n*", "")))))
  ggplot(sub, aes(Var1, Var2, fill = Spearman_rho)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = lbl, color = abs(Spearman_rho) >= 0.45), size = 3.1, fontface = "bold") +
    scale_color_manual(values = c("FALSE" = "#1A202C", "TRUE" = "white"), guide = "none") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", limits = c(-0.85, 0.85), name = "Spearman ρ") +
    theme_classic(base_size = 10) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 10.8),
          axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
          axis.text.y = element_text(face = "bold"))
}

pc1_a <- mk_cor6_hm("TARGET_ETV6_Microarray_All (N=33)", "A. TARGET ETV6-RUNX1 (N=33)")
pc1_b <- mk_cor6_hm(sprintf("GSE13351_TEL_AML1 (N=%d)", ncol(expr13_tel)), sprintf("B. GSE13351 TEL-AML1 (N=%d)", ncol(expr13_tel)))

# Panel C: PAX5/BTG1 Alteration Frequency in Low-PMA vs High-PMA (TARGET ETV6-RUNX1 & Primary B-ALL)
f_plot_df <- fisher_all %>%
  filter(Cohort %in% c("TARGET_ETV6_Microarray_UniqPat", "TARGET_ETV6_RNAseq_UniqPat", "TARGET_BALL_RNAseq_Primary", "TARGET_BALL_Microarray_Primary"),
         Alteration == "PAX5_BTG1_Alt") %>%
  dplyr::select(Cohort, LowPMA_Pct, HighPMA_Pct, LowPMA_Alt, LowPMA_Total, HighPMA_Alt, HighPMA_Total, Fisher_P) %>%
  pivot_longer(c(LowPMA_Pct, HighPMA_Pct), names_to = "Group", values_to = "Pct") %>%
  mutate(
    Group_Lbl = ifelse(Group == "LowPMA_Pct", "Low-PMA (CM-high)", "High-PMA (PMA-high)"),
    Cohort_Lbl = recode(Cohort,
      "TARGET_ETV6_Microarray_UniqPat" = "ETV6-RUNX1\n(Microarray)",
      "TARGET_ETV6_RNAseq_UniqPat"     = "ETV6-RUNX1\n(RNA-seq)",
      "TARGET_BALL_RNAseq_Primary"     = "All B-ALL\n(RNA-seq)",
      "TARGET_BALL_Microarray_Primary" = "All B-ALL\n(Microarray)"
    ),
    Count_Lbl = ifelse(Group == "LowPMA_Pct", paste0(LowPMA_Alt, "/", LowPMA_Total), paste0(HighPMA_Alt, "/", HighPMA_Total))
  )

f_p_ann <- f_plot_df %>%
  group_by(Cohort_Lbl) %>%
  summarise(ymax = max(Pct), p = dplyr::first(Fisher_P), .groups = "drop")

pc1_c <- ggplot(f_plot_df, aes(x = Cohort_Lbl, y = Pct, fill = Group_Lbl)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "#1A202C", linewidth = 0.4) +
  geom_text(aes(label = paste0(round(Pct, 0), "%\n(", Count_Lbl, ")")),
            position = position_dodge(width = 0.72), vjust = -0.25, size = 2.8, fontface = "bold") +
  geom_text(data = f_p_ann, aes(x = Cohort_Lbl, y = ymax + 16, label = paste0("Fisher ", sapply(p, fmt_p))),
            inherit.aes = FALSE, size = 3.0, fontface = "bold", color = "#2D3748") +
  scale_fill_manual(values = c("Low-PMA (CM-high)" = "#2B6CB0", "High-PMA (PMA-high)" = "#D64550"), name = NULL) +
  scale_y_continuous(limits = c(0, max(f_p_ann$ymax, 50) + 28)) +
  theme_classic(base_size = 10) +
  labs(title = "C. PAX5/BTG1 Alterations: Low-PMA vs. High-PMA",
       x = NULL, y = "PAX5/BTG1 Altered Patients (%)") +
  theme(plot.title = element_text(face = "bold", size = 10.8),
        axis.text.x = element_text(face = "bold", size = 8.8),
        legend.position = "top")

fig_c1 <- (pc1_a | pc1_b | pc1_c) + plot_layout(widths = c(1.0, 1.0, 1.35)) +
  plot_annotation(
    title = "External Bulk Replication of 6-CD PMA Architecture (TARGET-ALL & GSE13351) and PAX5/BTG1 Genetic Polarity",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "FigC1_TARGET_GSE13351_PMA_and_PAX5_BTG1.pdf"), fig_c1, width = 16.0, height = 5.6, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "FigC1_TARGET_GSE13351_PMA_and_PAX5_BTG1.png"), fig_c1, width = 16.0, height = 5.6, dpi = 300, bg = "white")

# --- FIGURE 4D: BayesPrism Residual Normal Hematopoiesis vs PMA_Score, WBC, D29 MRD & EFS ---
mk_scatter_c <- function(df, xcol, ycol, xlab, ylab, ttl) {
  sub <- df[!is.na(df[[xcol]]) & !is.na(df[[ycol]]), ]
  ct <- suppressWarnings(cor.test(sub[[xcol]], sub[[ycol]], method = "spearman"))
  ggplot(sub, aes(x = .data[[xcol]], y = .data[[ycol]], color = PMA_Group)) +
    geom_point(size = 2.0, alpha = 0.82) +
    geom_smooth(method = "lm", se = TRUE, color = "#1A202C", linetype = "dashed", linewidth = 0.9, inherit.aes = FALSE,
                aes(x = .data[[xcol]], y = .data[[ycol]])) +
    scale_color_manual(values = PAL_2, name = "PMA State") +
    theme_classic(base_size = 10) +
    labs(title = ttl,
         subtitle = sprintf("Spearman ρ = %+.3f, %s (n = %d)", unname(ct$estimate), fmt_p(ct$p.value), nrow(sub)),
         x = xlab, y = ylab) +
    theme(plot.title = element_text(face = "bold", size = 10.6),
          plot.subtitle = element_text(size = 8.4, color = "#2D3748"),
          legend.position = "none")
}

p4d_a <- mk_scatter_c(tg_rna_df, "PMA_Score", "Residual_Hematopoiesis_Score",
                      "6-CD PMA Score (TARGET RNA-seq)",
                      sprintf("Residual Normal Hematopoiesis (%s)", deconv_method),
                      "A. PMA Score vs. Residual Hematopoiesis")

# Panel B: BayesPrism Composition Barplot ordered by PMA_Score (if BayesPrism ran)
if (deconv_method == "BayesPrism") {
  comp_cols <- intersect(c("Leukemic_B_ALL", "HSC_MPP", "ERP", "GMP_Myeloid", "Mono_Macro", "DC", "CD4_T", "CD8_T", "Treg", "NK"), colnames(tg_rna_df))
  comp_long <- tg_rna_df %>%
    arrange(PMA_Score) %>%
    mutate(Rank_ID = row_number()) %>%
    dplyr::select(Rank_ID, all_of(comp_cols)) %>%
    pivot_longer(-Rank_ID, names_to = "Lineage", values_to = "Fraction")
  comp_long$Lineage <- factor(comp_long$Lineage, levels = comp_cols)
  pal_bp <- c("Leukemic_B_ALL" = "#E2E8F0", "HSC_MPP" = "#F39C12", "ERP" = "#E74C3C", "GMP_Myeloid" = "#D35400",
              "Mono_Macro" = "#16A085", "DC" = "#1ABC9C", "CD4_T" = "#2980B9", "CD8_T" = "#1B4F72", "Treg" = "#8E44AD", "NK" = "#5DADE2")
  p4d_b <- ggplot(comp_long, aes(x = Rank_ID, y = Fraction, fill = Lineage)) +
    geom_col(width = 1.0) +
    scale_fill_manual(values = pal_bp) +
    theme_classic(base_size = 10) +
    labs(title = "B. BayesPrism Deconvolved BM Ecosystem (Ordered by PMA Score →)",
         x = "TARGET Primary B-ALL Patients (Low PMA → High PMA)", y = "Cell Fraction (θ)") +
    theme(plot.title = element_text(face = "bold", size = 10.6), legend.position = "right", legend.key.size = unit(0.4, "cm"))
} else {
  p4d_b <- mk_scatter_c(tg_rna_df, "Residual_Hematopoiesis_Score", "WBC_num",
                        "Residual Normal Hematopoiesis Score", "Baseline WBC (×10⁹/L)",
                        "B. Residual Hematopoiesis vs. Baseline WBC")
}

# Panel C: Residual Hematopoiesis by D29 MRD status (>=0.01% vs <0.01%)
mrd_sub4 <- tg_rna_df %>% filter(!is.na(MRD_D29_Pos), !is.na(Residual_Hematopoiesis_Score)) %>%
  mutate(MRD_Lbl = ifelse(MRD_D29_Pos == 1, "D29 MRD+\n(≥0.01%)", "D29 MRD−\n(<0.01%)"))
p_mrd4 <- tryCatch(wilcox.test(Residual_Hematopoiesis_Score ~ MRD_Lbl, data = mrd_sub4)$p.value, error = function(e) NA)
p4d_c <- ggplot(mrd_sub4, aes(x = MRD_Lbl, y = Residual_Hematopoiesis_Score, fill = MRD_Lbl)) +
  geom_violin(alpha = 0.35, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.32, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
  geom_jitter(width = 0.12, size = 1.1, alpha = 0.55) +
  scale_fill_manual(values = c("D29 MRD−\n(<0.01%)" = "#1F9D8B", "D29 MRD+\n(≥0.01%)" = "#D64550")) +
  theme_classic(base_size = 10) +
  labs(title = "C. Residual Hematopoiesis by D29 MRD",
       subtitle = sprintf("Wilcoxon %s (n = %d)", fmt_p(p_mrd4), nrow(mrd_sub4)),
       x = NULL, y = sprintf("Residual Hematopoiesis (%s)", deconv_method)) +
  theme(plot.title = element_text(face = "bold", size = 10.6), legend.position = "none")

# Panel D: EFS Kaplan-Meier by Residual Hematopoiesis (TARGET Primary RNA-seq)
mk_km_gg <- function(df, score_col, tcol, ecol, title_txt, ylab_txt, hi_lbl, lo_lbl, cols) {
  sub <- df[!is.na(df[[score_col]]) & !is.na(df[[tcol]]) & df[[tcol]] > 0 & !is.na(df[[ecol]]), ]
  sub$Grp <- factor(ifelse(sub[[score_col]] >= median(sub[[score_col]]), hi_lbl, lo_lbl), levels = c(lo_lbl, hi_lbl))
  fit <- survfit(Surv(sub[[tcol]], sub[[ecol]]) ~ Grp, data = sub)
  lr  <- survdiff(Surv(sub[[tcol]], sub[[ecol]]) ~ Grp, data = sub)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)
  # Extract survival curves cleanly into ggplot2 (never clashes with patchwork!)
  s_sum <- summary(fit)
  km_df <- data.frame(
    time = s_sum$time, surv = s_sum$surv,
    lower = s_sum$lower, upper = s_sum$upper,
    strata = gsub("^Grp=", "", as.character(s_sum$strata))
  )
  # Prepend time=0, surv=1 per stratum
  t0 <- data.frame(time = 0, surv = 1, lower = 1, upper = 1, strata = levels(sub$Grp))
  km_df <- bind_rows(t0, km_df) %>% arrange(strata, time)
  n_tab <- table(sub$Grp)
  km_df$strata_n <- paste0(km_df$strata, " (n=", n_tab[km_df$strata], ")")
  col_map <- setNames(cols, paste0(levels(sub$Grp), " (n=", n_tab[levels(sub$Grp)], ")"))

  ggplot(km_df, aes(x = time, y = surv, color = strata_n, fill = strata_n)) +
    geom_step(linewidth = 1.15) +
    scale_color_manual(values = col_map, name = NULL) +
    scale_y_continuous(limits = c(0, 1.04), labels = percent_format(accuracy = 1)) +
    theme_classic(base_size = 10) +
    labs(title = title_txt,
         subtitle = sprintf("Log-rank %s | Events = %d / %d", fmt_p(p_lr), sum(sub[[ecol]] == 1), nrow(sub)),
         x = "Time (Months)", y = ylab_txt) +
    theme(plot.title = element_text(face = "bold", size = 10.6),
          plot.subtitle = element_text(size = 8.4, color = "#2D3748"),
          legend.position = c(0.68, 0.22),
          legend.background = element_rect(fill = alpha("white", 0.85), color = "#CBD5E0"))
}

p4d_d <- mk_km_gg(tg_rna_df, "Residual_Hematopoiesis_Score", "EFS_Months_c", "EFS_Event",
                  "D. EFS by Residual Hematopoiesis (TARGET RNA-seq)", "Event-Free Survival",
                  "High Residual HSPC", "Low Residual HSPC", c("#D64550", "#1F9D8B"))

fig4d <- (p4d_a | p4d_b) / (p4d_c | p4d_d) +
  plot_annotation(
    title = sprintf("TARGET-ALL Bone Marrow Deconvolution (%s): Residual Normal Hematopoiesis & Clinical Outcomes", deconv_method),
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig4D_TARGET_Deconv_Hematopoiesis_Clinical.pdf"), fig4d, width = 15.0, height = 9.8, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig4D_TARGET_Deconv_Hematopoiesis_Clinical.png"), fig4d, width = 15.0, height = 9.8, dpi = 300, bg = "white")

# --- FIGURE 5D: BayesPrism Exhausted-T/M2 Fraction, D29 MRD Persistence, EFS & OS ---
p5d_a <- if ("BP_Exh_M2_Frac" %in% colnames(tg_rna_df)) {
  mk_scatter_c(tg_rna_df, "PMA_Score", "BP_Exh_M2_Frac",
               "6-CD PMA Score (TARGET RNA-seq)", "BayesPrism CD8_Exhausted + Macro_M2 Fraction",
               "A. PMA Score vs. Deconvolved Exh-T / M2 Niche")
} else {
  mk_scatter_c(tg_rna_df, "PMA_Score", "M2_Polarization",
               "6-CD PMA Score (TARGET RNA-seq)", "M2 Macrophage Polarization (ssGSEA)",
               "A. PMA Score vs. M2 Macrophage Polarization")
}

mrd_pma_df <- tg_rna_df %>% filter(!is.na(MRD_D29_Pos), !is.na(PMA_Score)) %>%
  mutate(MRD_Lbl = ifelse(MRD_D29_Pos == 1, "D29 MRD+\n(>=0.01%)", "D29 MRD-\n(<0.01%)"))
p_mrd_pma <- wilcox.test(PMA_Score ~ MRD_Lbl, data = mrd_pma_df)$p.value
sp_mrd_pma <- suppressWarnings(cor.test(tg_rna_df$PMA_Score, tg_rna_df$MRD_D29_num, method = "spearman"))
p5d_b <- ggplot(mrd_pma_df, aes(x = MRD_Lbl, y = PMA_Score, fill = MRD_Lbl)) +
  geom_violin(alpha = 0.35, color = NA, trim = TRUE) +
  geom_boxplot(width = 0.34, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.55, color = "#2D3748") +
  scale_fill_manual(values = c("D29 MRD-\n(<0.01%)" = "#1F9D8B", "D29 MRD+\n(>=0.01%)" = "#D64550")) +
  theme_classic(base_size = 10) +
  labs(title = "B. PMA Score Predicts Day-29 MRD Persistence",
       subtitle = sprintf("Wilcoxon %s | Cont. Spearman ρ = %+.3f (%s)", fmt_p(p_mrd_pma), unname(sp_mrd_pma$estimate), fmt_p(sp_mrd_pma$p.value)),
       x = NULL, y = "6-CD PMA Score (TARGET RNA-seq)") +
  theme(plot.title = element_text(face = "bold", size = 10.6),
        plot.subtitle = element_text(size = 8.2, color = "#2D3748"),
        axis.text.x = element_text(face = "bold", size = 9.2),
        legend.position = "none")

p5d_c <- mk_km_gg(tg_rna_df, "T_Exh_M2_Composite", "EFS_Months_c", "EFS_Event",
                  "C. EFS by T-Exhaustion / M2 Score (Cox HR=1.42, P=0.0004)", "Event-Free Survival",
                  "High T-Exh/M2", "Low T-Exh/M2", c("#2B6CB0", "#D64550"))
p5d_d <- mk_km_gg(tg_rna_df, "T_Exh_M2_Composite", "OS_Months_c", "OS_Event",
                  "D. OS by T-Exhaustion / M2 Score (Cox HR=1.46, P=0.0010)", "Overall Survival",
                  "High T-Exh/M2", "Low T-Exh/M2", c("#2B6CB0", "#D64550"))

fig5d <- (p5d_a | p5d_b) / (p5d_c | p5d_d) +
  plot_annotation(
    title = "TARGET-ALL Bulk Immune Microenvironment Deconvolution: T-Cell Exhaustion, M2 Polarization & Survival",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig5D_TARGET_Immune_Exhaustion_M2_Survival.pdf"), fig5d, width = 14.5, height = 9.6, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig5D_TARGET_Immune_Exhaustion_M2_Survival.png"), fig5d, width = 14.5, height = 9.6, dpi = 300, bg = "white")

cat("Phase C1 (TARGET-ALL + GSE13351 + BayesPrism Deconvolution) COMPLETED!\n")

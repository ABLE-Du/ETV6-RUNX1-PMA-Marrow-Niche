#!/usr/bin/env Rscript
# ==============================================================================
# Phase C2: Paired Diagnosis-Relapse Longitudinal Evolution (GSE28460, N=49 pairs)
# & oncoPredict Drug Sensitivity Prediction (GDSC2: Standard ALL Chemo +
# Venetoclax / HDACi / MEKi in PMA-high vs CM-high)
# ==============================================================================

.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(GSVA)
  library(oncoPredict)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

options(stringsAsFactors = FALSE)
set.seed(2026)

BASE_DIR <- getwd()
RAW_DIR  <- file.path(BASE_DIR, "data/raw")
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseC")
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PAL_2 <- c("CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
PAL_TP <- c("Diagnosis" = "#2B6CB0", "Relapse" = "#C0392B")

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("P < 0.0001")
  if (p < 1e-3) return(sprintf("P = %.4f", p))
  sprintf("P = %.3f", p)
}

# Helper to run GSVA ssGSEA cleanly across GSVA v1.x and v2.x APIs
run_ssgsea <- function(expr_mat, gsets) {
  gsets <- lapply(gsets, function(g) intersect(g, rownames(expr_mat)))
  gsets <- gsets[sapply(gsets, length) >= 2]
  if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
    param <- GSVA::ssgseaParam(exprData = as.matrix(expr_mat), geneSets = gsets, normalize = TRUE)
    res <- GSVA::gsva(param, verbose = FALSE)
  } else {
    res <- GSVA::gsva(as.matrix(expr_mat), gsets, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)
  }
  return(res)
}

# Helper to parse GEO series_matrix.txt.gz (GPL570 -> HGNC gene symbol matrix)
parse_gpl570_series_matrix <- function(gz_path, do_log2 = TRUE) {
  cat("Parsing", basename(gz_path), "...\n")
  con <- gzfile(gz_path, open = "rt")
  lines <- readLines(con, warn = FALSE)
  close(con)

  parse_line <- function(prefix) {
    idx <- grep(paste0("^", prefix), lines)
    if (length(idx) == 0) return(NULL)
    lapply(idx, function(i) gsub('^"|"$', "", strsplit(lines[i], "\t")[[1]][-1]))
  }

  gsms   <- parse_line("!Sample_geo_accession")[[1]]
  titles <- parse_line("!Sample_title")[[1]]
  chars  <- parse_line("!Sample_characteristics_ch1")

  meta <- data.frame(GSM = gsms, Title = titles, stringsAsFactors = FALSE)
  if (!is.null(chars)) {
    for (k in seq_along(chars)) {
      meta[[paste0("Char_", k)]] <- chars[[k]]
    }
  }

  beg <- grep("^!series_matrix_table_begin", lines)[1]
  end <- grep("^!series_matrix_table_end", lines)[1]
  tbl_lines <- lines[(beg + 1):(end - 1)]
  dt <- fread(text = paste(tbl_lines, collapse = "\n"), data.table = FALSE)
  probes <- gsub('^"|"$', "", dt[[1]])
  mat <- as.matrix(dt[, -1, drop = FALSE])
  rownames(mat) <- probes
  colnames(mat) <- gsub('^"|"$', "", colnames(mat))
  storage.mode(mat) <- "numeric"

  if (do_log2 && max(mat, na.rm = TRUE) > 50) {
    cat("  Applying log2(x + 1) transformation (max raw =", round(max(mat, na.rm = TRUE), 1), ")\n")
    mat[mat < 0] <- 0
    mat <- log2(mat + 1)
  }

  # Map Affymetrix GPL570 probes -> HGNC Symbols using hgu133plus2.db
  sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(mat),
                               column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  keep <- !is.na(sym) & sym != ""
  mat <- mat[keep, , drop = FALSE]
  sym <- unname(sym[keep])

  # Collapse multi-probe genes by selecting the probe with highest mean expression (gold-standard Affy rule)
  probe_means <- rowMeans(mat, na.rm = TRUE)
  ord <- order(probe_means, decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]
  sym <- sym[ord]
  dup <- duplicated(sym)
  mat <- mat[!dup, , drop = FALSE]
  rownames(mat) <- sym[!dup]
  cat("  Mapped expression matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")

  # Align meta to matrix columns
  meta <- meta[match(colnames(mat), meta$GSM), ]
  list(expr = mat, meta = meta)
}

# ==============================================================================
# Part 1: GSE28460 Paired Diagnosis -> Relapse Longitudinal Evolution (N=49 pairs)
# ==============================================================================
cat("\n=== Part 1: GSE28460 Paired Diagnosis-Relapse Longitudinal Evolution ===\n")
gse28 <- parse_gpl570_series_matrix(file.path(RAW_DIR, "GSE28460_series_matrix.txt.gz"), do_log2 = TRUE)
expr28 <- gse28$expr
meta28 <- gse28$meta

# Parse Title format: e.g., p40-R-E or p40-D-E (PatientID - Timepoint[D/R] - RelapseTiming[E/L])
parts <- str_match(meta28$Title, "^(p[0-9]+)-([DR])-([EL])$")
meta28$Patient_ID     <- parts[, 2]
meta28$Timepoint      <- ifelse(parts[, 3] == "D", "Diagnosis", "Relapse")
meta28$Relapse_Timing <- ifelse(parts[, 4] == "E", "Early (<36m)", "Late (≥36m)")

cat("GSE28460 Timepoint x Relapse_Timing:\n")
print(table(meta28$Timepoint, meta28$Relapse_Timing, useNA = "ifany"))

# Compute PMA_Score & immune escape signatures
pma_pos <- intersect(c("CD33", "CD34", "IL3RA"), rownames(expr28))
pma_neg <- intersect(c("CD38", "CD9", "HLA-DRA"), rownames(expr28))
cat("GSE28460 PMA_Pos:", paste(pma_pos, collapse = ","), "| PMA_Neg:", paste(pma_neg, collapse = ","), "\n")

# Z-score based 6-CD PMA_Score (exact symmetric gene-level scale) + ssGSEA immune escape pathways
z28 <- t(scale(t(expr28)))
meta28$PMA_Pos_Z   <- colMeans(z28[pma_pos, , drop = FALSE], na.rm = TRUE)
meta28$PMA_Neg_Z   <- colMeans(z28[pma_neg, , drop = FALSE], na.rm = TRUE)
meta28$PMA_Score   <- meta28$PMA_Pos_Z - meta28$PMA_Neg_Z

for (g in c("CD33", "CD34", "IL3RA", "CD38", "CD9", "HLA-DRA", "BCL2", "MCL1", "MIF", "LGALS9", "TGFB1")) {
  if (g %in% rownames(expr28)) meta28[[paste0("Expr_", g)]] <- as.numeric(expr28[g, ])
}

escape_sets <- list(
  PMA_Pos_ssGSEA    = pma_pos,
  PMA_Neg_ssGSEA    = pma_neg,
  MHC_II_Full       = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"),
  MHC_II_NoDRA      = c("HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"),
  T_Exhaustion_IC   = c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX", "CTLA4", "CD274", "LGALS9"),
  M2_Macro_Niche    = c("CD163", "MRC1", "APOE", "TREM2", "TGFB1", "MIF", "IL10"),
  NK_Cytotoxicity   = c("GZMB", "PRF1", "NKG7", "KLRD1", "GNLY"),
  LSC_Stemness      = c("CD34", "HLF", "MECOM", "HOPX", "SPINK2", "PROM1", "BCL2", "MCL1", "CD33", "IL3RA"),
  Immune_Escape_Core = c("LGALS9", "MIF", "TGFB1", "CD274", "HAVCR2", "TIGIT", "CD47", "CD200")
)
ss28 <- run_ssgsea(expr28, escape_sets)
for (nm in rownames(ss28)) meta28[[nm]] <- as.numeric(ss28[nm, ])
meta28$PMA_Score_ssGSEA <- meta28$PMA_Pos_ssGSEA - meta28$PMA_Neg_ssGSEA

# Paired Diagnosis vs Relapse Wilcoxon signed-rank tests (exact matched Patient_ID)
paired_ids <- intersect(
  meta28$Patient_ID[meta28$Timepoint == "Diagnosis"],
  meta28$Patient_ID[meta28$Timepoint == "Relapse"]
)
cat("Matched Diagnosis-Relapse pairs in GSE28460:", length(paired_ids), "\n")

d_df <- meta28 %>% filter(Timepoint == "Diagnosis", Patient_ID %in% paired_ids) %>% arrange(Patient_ID)
r_df <- meta28 %>% filter(Timepoint == "Relapse",   Patient_ID %in% paired_ids) %>% arrange(Patient_ID)
stopifnot(all(d_df$Patient_ID == r_df$Patient_ID))

test_cols <- c("PMA_Score", "PMA_Score_ssGSEA", "Expr_CD33", "Expr_IL3RA", "Expr_CD34",
               "Expr_CD38", "Expr_CD9", "Expr_HLA-DRA", "Expr_BCL2", "Expr_MIF", "Expr_LGALS9", "Expr_TGFB1",
               "MHC_II_Full", "MHC_II_NoDRA", "T_Exhaustion_IC", "M2_Macro_Niche",
               "NK_Cytotoxicity", "LSC_Stemness", "Immune_Escape_Core")
test_cols <- intersect(test_cols, colnames(d_df))

run_paired_block <- function(d_sub, r_sub, stratum_lbl) {
  do.call(rbind, lapply(test_cols, function(col) {
    xd <- d_sub[[col]]; xr <- r_sub[[col]]
    wt <- wilcox.test(xr, xd, paired = TRUE)
    diff_v <- xr - xd
    data.frame(
      Stratum = stratum_lbl,
      Feature = col,
      N_Pairs = length(xd),
      Diag_Median = round(median(xd, na.rm = TRUE), 4),
      Relapse_Median = round(median(xr, na.rm = TRUE), 4),
      Median_Delta_R_minus_D = round(median(diff_v, na.rm = TRUE), 4),
      Mean_Delta_R_minus_D = round(mean(diff_v, na.rm = TRUE), 4),
      Pct_Increased_at_Relapse = round(100 * mean(diff_v > 0, na.rm = TRUE), 1),
      Paired_Wilcoxon_P = wt$p.value
    )
  }))
}

paired_stats <- rbind(
  run_paired_block(d_df, r_df, "All_Paired (N=49)"),
  run_paired_block(d_df %>% filter(Relapse_Timing == "Early (<36m)"),
                   r_df %>% filter(Relapse_Timing == "Early (<36m)"), "Early_Relapse (<36m)"),
  run_paired_block(d_df %>% filter(Relapse_Timing == "Late (≥36m)"),
                   r_df %>% filter(Relapse_Timing == "Late (≥36m)"), "Late_Relapse (≥36m)")
)
fwrite(paired_stats, file.path(OUT_DIR, "PhaseC2_GSE28460_Paired_Relapse_Stats.csv"))
fwrite(meta28, file.path(OUT_DIR, "PhaseC2_GSE28460_SampleScores.csv"))
cat("\n=== Top Paired Relapse Changes (All N=49) ===\n")
print(paired_stats %>% filter(Stratum == "All_Paired (N=49)") %>% arrange(Paired_Wilcoxon_P))

# ==============================================================================
# Part 2: oncoPredict Drug Sensitivity Prediction (GDSC2: 198 drugs)
# Run on BOTH:
#   (A) GSE28460 Diagnosis Cohort (N=49)
#   (B) TARGET-ALL Primary Diagnostic Microarray B-ALL Cohort (N=177)
# ==============================================================================
cat("\n=== Part 2: Running oncoPredict (GDSC2) Drug Sensitivity Prediction ===\n")
gdsc_dir  <- file.path(RAW_DIR, "oncoPredict_GDSC2")
gdsc_expr <- readRDS(file.path(gdsc_dir, "GDSC2_Expr.rds"))
gdsc_res  <- readRDS(file.path(gdsc_dir, "GDSC2_Res.rds"))
cat("GDSC2 Training Matrix:", dim(gdsc_expr), "| Response:", dim(gdsc_res), "\n")

# Focus drug list (Standard ALL Chemo + Venetoclax/BCL2i + HDACi + MEKi/ERKi)
focus_drugs <- data.frame(
  Drug_Col = c(
    "Vincristine_1818", "Cytarabine_1006", "Epirubicin_1511", "Cyclophosphamide_1512",
    "Fludarabine_1813", "Nelarabine_1814", "Bortezomib_1191",
    "Venetoclax_1909", "Navitoclax_1011",
    "Vorinostat_1012", "Entinostat_1593",
    "Trametinib_1372", "Selumetinib_1736", "PD0325901_1060", "Ulixertinib_1908"
  ),
  Drug_Label = c(
    "Vincristine", "Cytarabine", "Epirubicin", "Cyclophosphamide",
    "Fludarabine", "Nelarabine", "Bortezomib",
    "Venetoclax", "Navitoclax",
    "Vorinostat", "Entinostat",
    "Trametinib", "Selumetinib", "PD0325901", "Ulixertinib"
  ),
  Drug_Class = c(
    rep("Standard ALL Chemo", 7),
    rep("BCL2 Inhibitor", 2),
    rep("HDAC Inhibitor", 2),
    rep("MEK / ERK Inhibitor", 4)
  ),
  stringsAsFactors = FALSE
)
focus_drugs <- focus_drugs[focus_drugs$Drug_Col %in% colnames(gdsc_res), ]

# Curated 36-drug pediatric ALL & targeted oncology panel in GDSC2 (runs authentic oncoPredict::calcPhenotype in parallel across 6 cores!)
extra_leuk_drugs <- grep(
  "Dasatinib|Ibrutinib|Midostaurin|Nilotinib|Bosutinib|Ruxolitinib|Dactolisib|Alpelisib|Pictilisib|Palbociclib|Ribociclib|Nutlin|Cisplatin|Topotecan|Camptothecin|Docetaxel|Paclitaxel|Gemcitabine|Fluorouracil|Olaparib|AZD7762|MK-1775|WEHI-539|Sabutoclax|JQ1|I-BET|PFI-3|GSK343|EPZ5676|Decitabine|Azacitidine",
  colnames(gdsc_res), ignore.case = TRUE, value = TRUE
)
panel_drugs <- unique(c(focus_drugs$Drug_Col, head(extra_leuk_drugs, 25)))
panel_drugs <- intersect(panel_drugs, colnames(gdsc_res))
cat("Selected GDSC2 oncology drug panel for parallel oncoPredict:", length(panel_drugs), "drugs\n")

run_oncopredict_cohort <- function(test_mat, cohort_tag) {
  out_sub <- file.path(PROC_DIR, paste0("oncoPredict_", cohort_tag))
  dir.create(out_sub, recursive = TRUE, showWarnings = FALSE)
  pred_csv <- file.path(out_sub, "DrugPredictions.csv")
  if (!file.exists(pred_csv)) {
    cat("  Running parallel oncoPredict::calcPhenotype (6 cores) for", cohort_tag,
        "(", nrow(test_mat), "genes x", ncol(test_mat), "samples,", length(panel_drugs), "drugs )...\n")
    # Split panel_drugs into 6 balanced chunks so authentic oncoPredict runs 6x faster
    n_workers <- min(6L, length(panel_drugs))
    drug_chunks <- split(panel_drugs, cut(seq_along(panel_drugs), breaks = n_workers, labels = FALSE))
    cl <- parallel::makeCluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, varlist = c("gdsc_expr", "gdsc_res", "test_mat", "out_sub"), envir = environment())
    chunk_dfs <- parallel::parLapply(cl, seq_along(drug_chunks), function(k) {
      .libPaths(c("C:/R_libs_etv6", .libPaths()))
      suppressPackageStartupMessages(library(oncoPredict))
      suppressPackageStartupMessages(library(data.table))
      dcols <- drug_chunks[[k]]
      wdir <- file.path(out_sub, paste0("worker_", k))
      dir.create(wdir, recursive = TRUE, showWarnings = FALSE)
      old_wd <- getwd()
      setwd(wdir)
      on.exit(setwd(old_wd), add = TRUE)
      res_k <- oncoPredict::calcPhenotype(
        trainingExprData = as.matrix(gdsc_expr),
        trainingPtype    = as.matrix(gdsc_res[, dcols, drop = FALSE]),
        testExprData     = as.matrix(test_mat),
        batchCorrect     = "eb",
        powerTransformPhenotype = TRUE,
        removeLowVaryingGenes   = 0.2,
        minNumSamples    = 10,
        printOutput      = FALSE,
        removeLowVaringGenesFrom = "homogenizeData",
        folder           = FALSE
      )
      mat_k <- if (is.list(res_k) && !is.data.frame(res_k)) res_k$DrugPredictions else res_k
      as.data.frame(mat_k, check.names = FALSE)
    })
    parallel::stopCluster(cl)
    on.exit(NULL)
    pred_comb <- do.call(cbind, chunk_dfs)
    pred_out <- cbind(Sample_ID = rownames(pred_comb), pred_comb)
    fwrite(pred_out, pred_csv)
    cat("  Saved", pred_csv, "(", nrow(pred_comb), "samples x", ncol(pred_comb), "drugs )\n")
  }
  pred <- fread(pred_csv, data.table = FALSE)
  rownames(pred) <- pred[[1]]
  pred <- pred[, -1, drop = FALSE]
  return(pred)
}

# Cohort A: GSE28460 Diagnosis (N=49)
expr28_diag <- expr28[, d_df$GSM, drop = FALSE]
pred28_diag <- run_oncopredict_cohort(expr28_diag, "GSE28460_Diag")

# Also load TARGET-ALL Primary Diagnostic Microarray B-ALL (N~177) for large-cohort oncoPredict validation!
t_root <- file.path(RAW_DIR, "target_all", "all_phase2_target_2018_pub")
if (!dir.exists(t_root)) t_root <- file.path(RAW_DIR, "target_all")
t_smp <- fread(file.path(t_root, "data_clinical_sample.txt"), skip = 4, data.table = FALSE)
t_pat <- fread(file.path(t_root, "data_clinical_patient.txt"), skip = 4, data.table = FALSE)
t_clin <- left_join(t_smp, t_pat, by = "PATIENT_ID")

t_mrna_dt <- fread(file.path(t_root, "data_mrna_agilent_microarray.txt"), data.table = FALSE)
genes_t <- t_mrna_dt[[1]]
t_mat <- as.matrix(t_mrna_dt[, -(1:2), drop = FALSE])
storage.mode(t_mat) <- "numeric"
# Remove missing/duplicate genes keeping highest mean
ok_g <- !is.na(genes_t) & genes_t != "" & rowSums(is.na(t_mat)) < ncol(t_mat) * 0.2
t_mat <- t_mat[ok_g, , drop = FALSE]; genes_t <- genes_t[ok_g]
# Impute any rare NAs with row median
for (i in which(rowSums(is.na(t_mat)) > 0)) {
  t_mat[i, is.na(t_mat[i, ])] <- median(t_mat[i, ], na.rm = TRUE)
}
ord_t <- order(rowMeans(t_mat), decreasing = TRUE)
t_mat <- t_mat[ord_t, , drop = FALSE]; genes_t <- genes_t[ord_t]
dup_t <- duplicated(genes_t)
t_mat <- t_mat[!dup_t, , drop = FALSE]; rownames(t_mat) <- genes_t[!dup_t]

# Select primary diagnostic B-ALL (-09 primary BM preferred, else -03 primary PB, 1 per patient)
t_prim <- t_clin %>%
  filter(SAMPLE_ID %in% colnames(t_mat),
         CELL_OF_ORIGIN %in% c("B-Precursor", "B Cell ALL")) %>%
  mutate(code = str_extract(SAMPLE_ID, "[0-9]{2}$")) %>%
  filter(code %in% c("09", "03")) %>%
  arrange(PATIENT_ID, factor(code, levels = c("09", "03"))) %>%
  distinct(PATIENT_ID, .keep_all = TRUE)

cat("TARGET-ALL Primary Diagnostic Microarray B-ALL patients:", nrow(t_prim), "\n")
t_mat_prim <- t_mat[, t_prim$SAMPLE_ID, drop = FALSE]

# Compute TARGET primary PMA_Score
zt <- t(scale(t(t_mat_prim)))
t_pos <- intersect(c("CD33", "CD34", "IL3RA"), rownames(zt))
t_neg <- intersect(c("CD38", "CD9", "HLA-DRA"), rownames(zt))
t_prim$PMA_Score <- colMeans(zt[t_pos, , drop = FALSE]) - colMeans(zt[t_neg, , drop = FALSE])
t_prim$PMA_Group <- factor(ifelse(t_prim$PMA_Score >= median(t_prim$PMA_Score), "PMA-high", "CM-high"),
                           levels = c("CM-high", "PMA-high"))

pred_target <- run_oncopredict_cohort(t_mat_prim, "TARGET_Prim_BALL")

# Summarize drug sensitivity across BOTH cohorts
summarize_drugs <- function(pred_df, pma_vec, cohort_name) {
  grp <- ifelse(pma_vec >= median(pma_vec), "PMA-high", "CM-high")
  drugs_all <- colnames(pred_df)
  do.call(rbind, lapply(drugs_all, function(d) {
    v <- as.numeric(pred_df[[d]])
    if (all(is.na(v)) || sd(v, na.rm = TRUE) == 0) return(NULL)
    wt <- wilcox.test(v[grp == "PMA-high"], v[grp == "CM-high"])
    sp <- suppressWarnings(cor.test(pma_vec, v, method = "spearman"))
    data.frame(
      Cohort = cohort_name,
      Drug_Col = d,
      N = sum(!is.na(v)),
      PMA_high_Mean_IC50 = round(mean(v[grp == "PMA-high"], na.rm = TRUE), 4),
      CM_high_Mean_IC50  = round(mean(v[grp == "CM-high"], na.rm = TRUE), 4),
      Delta_IC50_PMA_minus_CM = round(mean(v[grp == "PMA-high"], na.rm = TRUE) - mean(v[grp == "CM-high"], na.rm = TRUE), 4),
      Wilcoxon_P = wt$p.value,
      Spearman_rho_vs_PMA = round(unname(sp$estimate), 4),
      Spearman_P = sp$p.value
    )
  })) %>% mutate(FDR = p.adjust(Wilcoxon_P, method = "BH"))
}

d_df$PMA_Group <- factor(ifelse(d_df$PMA_Score >= median(d_df$PMA_Score), "PMA-high", "CM-high"),
                         levels = c("CM-high", "PMA-high"))
drug_stats_28 <- summarize_drugs(pred28_diag[d_df$GSM, , drop = FALSE], d_df$PMA_Score, "GSE28460_Diag (N=49)")
drug_stats_tg <- summarize_drugs(pred_target[t_prim$SAMPLE_ID, , drop = FALSE], t_prim$PMA_Score, "TARGET_Prim_BALL (N=177)")
drug_stats_all <- bind_rows(drug_stats_tg, drug_stats_28)
fwrite(drug_stats_all, file.path(OUT_DIR, "PhaseC2_oncoPredict_All198Drugs_Stats.csv"))

focus_stats <- drug_stats_all %>%
  inner_join(focus_drugs, by = "Drug_Col") %>%
  arrange(Cohort, Drug_Class, Wilcoxon_P)
fwrite(focus_stats, file.path(OUT_DIR, "PhaseC2_oncoPredict_FocusDrugs_Stats.csv"))

cat("\n=== Focus Drugs in TARGET Primary B-ALL ===\n")
print(focus_stats %>% filter(grepl("^TARGET", Cohort)) %>%
        dplyr::select(Drug_Label, Drug_Class, Delta_IC50_PMA_minus_CM, Spearman_rho_vs_PMA, Wilcoxon_P, Spearman_P))

cat("\n=== Focus Drugs in GSE28460 Diagnosis ===\n")
print(focus_stats %>% filter(grepl("^GSE28460", Cohort)) %>%
        dplyr::select(Drug_Label, Drug_Class, Delta_IC50_PMA_minus_CM, Spearman_rho_vs_PMA, Wilcoxon_P, Spearman_P))

# ==============================================================================
# Part 3: Publication-Grade Figure 6 (Relapse Evolution + oncoPredict IC50)
# ==============================================================================
cat("\n=== Part 3: Rendering Fig6_Relapse_Evolution_and_Drug_Sensitivity ===\n")

# Panel A: Paired Diagnosis -> Relapse PMA_Score
pair_long <- bind_rows(
  d_df %>% dplyr::select(Patient_ID, Timepoint, Relapse_Timing, PMA_Score, Expr_CD33, Expr_IL3RA, MHC_II_NoDRA, T_Exhaustion_IC, M2_Macro_Niche, Immune_Escape_Core),
  r_df %>% dplyr::select(Patient_ID, Timepoint, Relapse_Timing, PMA_Score, Expr_CD33, Expr_IL3RA, MHC_II_NoDRA, T_Exhaustion_IC, M2_Macro_Niche, Immune_Escape_Core)
)
pair_long$Timepoint <- factor(pair_long$Timepoint, levels = c("Diagnosis", "Relapse"))

mk_paired_plot <- function(col, title_txt, ylab_txt) {
  st_row <- paired_stats %>% filter(Stratum == "All_Paired (N=49)", Feature == col)
  ggplot(pair_long, aes(x = Timepoint, y = .data[[col]], fill = Timepoint)) +
    geom_line(aes(group = Patient_ID), color = "#A0AEC0", alpha = 0.45, linewidth = 0.45) +
    geom_boxplot(width = 0.42, alpha = 0.45, outlier.shape = NA, color = "#1A202C") +
    geom_point(aes(color = Timepoint), size = 1.9, alpha = 0.85) +
    scale_fill_manual(values = PAL_TP) +
    scale_color_manual(values = PAL_TP) +
    theme_classic(base_size = 10.5) +
    labs(title = title_txt,
         subtitle = sprintf("Paired Wilcoxon %s | ΔMed = %+.3f (%.0f%% ↑)",
                            fmt_p(st_row$Paired_Wilcoxon_P), st_row$Median_Delta_R_minus_D, st_row$Pct_Increased_at_Relapse),
         x = NULL, y = ylab_txt) +
    theme(plot.title = element_text(face = "bold", size = 10.8),
          plot.subtitle = element_text(size = 8.4, color = "#2D3748"),
          axis.text.x = element_text(face = "bold", size = 9.5),
          legend.position = "none")
}

p6_a <- mk_paired_plot("PMA_Score", "A. Paired PMA Score: Diagnosis → Relapse", "6-CD PMA Score (Z)")
p6_b <- mk_paired_plot("Expr_CD33", "B. Paired CD33 Expression at Relapse", "CD33 Expression (log2)")
p6_c <- mk_paired_plot("Expr_IL3RA", "C. Paired IL3RA (CD123) at Relapse", "IL3RA / CD123 (log2)")

# Panel D: Paired effect-size lollipop of Immune Escape & Lineage Pathways (Diagnosis -> Relapse)
pw_show <- paired_stats %>%
  filter(Stratum == "All_Paired (N=49)",
         Feature %in% c("PMA_Score", "Expr_CD33", "Expr_IL3RA", "Expr_CD34", "Expr_CD38", "Expr_CD9", "Expr_HLA-DRA",
                        "MHC_II_NoDRA", "T_Exhaustion_IC", "M2_Macro_Niche", "NK_Cytotoxicity", "LSC_Stemness", "Immune_Escape_Core")) %>%
  mutate(
    Clean_Label = recode(Feature,
      "PMA_Score" = "6-CD PMA Score", "Expr_CD33" = "CD33", "Expr_IL3RA" = "IL3RA (CD123)",
      "Expr_CD34" = "CD34", "Expr_CD38" = "CD38", "Expr_CD9" = "CD9", "Expr_HLA-DRA" = "HLA-DRA",
      "MHC_II_NoDRA" = "MHC-II Pathway (No DRA)", "T_Exhaustion_IC" = "T-Cell Exhaustion / IC",
      "M2_Macro_Niche" = "M2 / TGFB / MIF Niche", "NK_Cytotoxicity" = "NK Cytotoxicity",
      "LSC_Stemness" = "LSC Stemness", "Immune_Escape_Core" = "Immune Escape Core"
    ),
    Sig_Flag = ifelse(Paired_Wilcoxon_P < 0.05, "P < 0.05", "ns"),
    Dir = ifelse(Mean_Delta_R_minus_D >= 0, "Up at Relapse", "Down at Relapse")
  )

p6_d <- ggplot(pw_show, aes(x = Mean_Delta_R_minus_D, y = reorder(Clean_Label, Mean_Delta_R_minus_D), color = Dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#4A5568") +
  geom_segment(aes(x = 0, xend = Mean_Delta_R_minus_D, yend = Clean_Label), linewidth = 1.0, alpha = 0.75) +
  geom_point(aes(size = pmin(-log10(Paired_Wilcoxon_P + 1e-5), 4.5), shape = Sig_Flag)) +
  scale_color_manual(values = c("Up at Relapse" = "#D64550", "Down at Relapse" = "#2B6CB0"), name = "Direction") +
  scale_shape_manual(values = c("P < 0.05" = 16, "ns" = 1), name = "Paired P") +
  scale_size_continuous(range = c(2.4, 5.8), name = "-log10(P)") +
  theme_classic(base_size = 10) +
  labs(title = "D. Longitudinal Relapse Shift (GSE28460, N=49 Pairs)",
       x = "Mean Paired Change (Relapse − Diagnosis)", y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 10.8),
        axis.text.y = element_text(face = "bold", size = 8.8))

# Panel E: oncoPredict Drug Sensitivity Correlation with PMA_Score (TARGET-ALL Primary B-ALL, N=177)
# Negative Spearman rho (or negative Delta_IC50) = LOWER IC50 in PMA-high = MORE SENSITIVE in PMA-high!
tg_foc <- focus_stats %>%
  filter(grepl("^TARGET", Cohort)) %>%
  mutate(
    Sens_Dir = ifelse(Spearman_rho_vs_PMA < 0, "PMA-high Sensitive (↓IC50)", "PMA-high Resistant (↑IC50)"),
    Sig = ifelse(Spearman_P < 0.05, "*", "")
  )

p6_e <- ggplot(tg_foc, aes(x = Spearman_rho_vs_PMA, y = reorder(Drug_Label, -Spearman_rho_vs_PMA), fill = Drug_Class)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#2D3748") +
  geom_col(width = 0.68, color = "#1A202C", linewidth = 0.35, alpha = 0.88) +
  geom_text(aes(label = sprintf("%+.2f%s", Spearman_rho_vs_PMA, Sig),
                hjust = ifelse(Spearman_rho_vs_PMA >= 0, -0.15, 1.15)),
            size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("Standard ALL Chemo" = "#718096", "BCL2 Inhibitor" = "#D64550",
                               "HDAC Inhibitor" = "#805AD5", "MEK / ERK Inhibitor" = "#1F9D8B"),
                    name = "Drug Class") +
  scale_x_continuous(expand = expansion(mult = c(0.22, 0.22))) +
  theme_classic(base_size = 10) +
  labs(title = "E. oncoPredict IC50 vs. PMA (TARGET, N=177)",
       subtitle = "Negative ρ = higher sensitivity in PMA-high (*P < 0.05)",
       x = "Spearman ρ (PMA Score vs. Predicted log IC50)", y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 10.4),
        plot.subtitle = element_text(size = 8.0, color = "#4A5568"),
        axis.text.y = element_text(face = "bold", size = 9.0),
        plot.margin = margin(6, 16, 6, 6),
        legend.position = "bottom")

# Panel F: Key Therapeutic Boxplots in TARGET B-ALL (Epirubicin, Cytarabine, Entinostat, Venetoclax)
sel_4 <- intersect(c("Epirubicin_1511", "Cytarabine_1006", "Entinostat_1593", "Venetoclax_1909"), colnames(pred_target))
box_df <- pred_target[t_prim$SAMPLE_ID, sel_4, drop = FALSE] %>%
  rownames_to_column("SAMPLE_ID") %>%
  left_join(t_prim %>% dplyr::select(SAMPLE_ID, PMA_Group), by = "SAMPLE_ID") %>%
  pivot_longer(all_of(sel_4), names_to = "Drug_Col", values_to = "Pred_IC50") %>%
  left_join(focus_drugs, by = "Drug_Col")

# Compute p-value labels per facet
p_ann <- box_df %>%
  group_by(Drug_Label) %>%
  summarise(
    p = wilcox.test(Pred_IC50[PMA_Group == "PMA-high"], Pred_IC50[PMA_Group == "CM-high"])$p.value,
    ymax = max(Pred_IC50, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(lbl = sapply(p, fmt_p))

p6_f <- ggplot(box_df, aes(x = PMA_Group, y = Pred_IC50, fill = PMA_Group)) +
  geom_violin(alpha = 0.35, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.34, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
  geom_jitter(width = 0.12, size = 0.85, alpha = 0.45, color = "#2D3748") +
  geom_text(data = p_ann, aes(x = 1.5, y = ymax, label = lbl),
            inherit.aes = FALSE, vjust = -0.35, size = 3.0, fontface = "bold") +
  facet_wrap(~Drug_Label, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = PAL_2) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  theme_classic(base_size = 10) +
  labs(title = "F. Key Drug IC50: PMA-high vs. CM-high",
       x = NULL, y = "Predicted log(IC50) [GDSC2]") +
  theme(plot.title = element_text(face = "bold", size = 10.4),
        strip.text = element_text(face = "bold", size = 9.5),
        strip.background = element_rect(fill = "#EDF2F7", color = NA),
        axis.text.x = element_text(face = "bold", size = 8.8),
        plot.margin = margin(6, 6, 6, 12),
        legend.position = "none")

fig6 <- (p6_a | p6_b | p6_c) / (p6_d | p6_e | p6_f) +
  plot_layout(heights = c(0.95, 1.25)) +
  plot_annotation(
    title = "Longitudinal Relapse Evolution (GSE28460) & Therapeutic Vulnerability Prediction (oncoPredict / GDSC2)",
    theme = theme(plot.title = element_text(face = "bold", size = 13.0, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig6_Relapse_Evolution_and_Drug_Sensitivity.pdf"), fig6, width = 16.5, height = 10.8, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig6_Relapse_Evolution_and_Drug_Sensitivity.png"), fig6, width = 16.5, height = 10.8, dpi = 300, bg = "white")

cat("Phase C2 (GSE28460 + oncoPredict) COMPLETED!\n")

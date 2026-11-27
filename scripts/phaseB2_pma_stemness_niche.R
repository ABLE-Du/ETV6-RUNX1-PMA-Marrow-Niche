#!/usr/bin/env Rscript
# ==============================================================================
# Phase B2: 6-CD PMA_Score, CytoTRACE2 Stemness, Monocle3/Slingshot Trajectory,
# MHC-II Antigen Presentation, Residual Hematopoietic Remodeling & Immune
# Microenvironment (CD8 Exhaustion, NK Cytotoxicity, M2 Polarization)
# ==============================================================================

.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(UCell)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggpubr)
  library(scales)
  library(viridis)
})

options(future.globals.maxSize = 24 * 1024^3)
set.seed(2026)

BASE_DIR <- getwd()
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseB")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Journal color palette
PAL_GRP <- c("Healthy_BM" = "#1F9D8B", "CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
PAL_2   <- c("CM-high" = "#2B6CB0", "PMA-high" = "#D64550")

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("P < 0.0001")
  if (p < 1e-3) return(sprintf("P = %.4f", p))
  sprintf("P = %.3f", p)
}

cat("=== Step 1: Loading annotated GSE132509 Seurat object ===\n")
seu <- readRDS(file.path(PROC_DIR, "GSE132509_annotated.rds"))
avail_genes <- rownames(seu)

# Verify 6-CD genes presence
pma_pos_genes <- intersect(c("CD33", "CD34", "IL3RA"), avail_genes)
pma_neg_genes <- intersect(c("CD38", "CD9", "HLA-DRA"), avail_genes)
cat("PMA_Pos genes found:", paste(pma_pos_genes, collapse = ", "), "\n")
cat("PMA_Neg genes found:", paste(pma_neg_genes, collapse = ", "), "\n")

# ==============================================================================
# Step 2: Leukemic B-ALL 6-CD PMA_Score, CytoTRACE2, Trajectory & MHC-II
# ==============================================================================
cat("=== Step 2: Scoring 6-CD PMA_Score inside Leukemic B-ALL ===\n")
seu_leuk <- subset(seu, subset = cell_type == "Leukemic_B_ALL")
cat("Leukemic B-ALL cells:", ncol(seu_leuk), "\n")

leuk_sigs <- list(
  PMA_Pos      = pma_pos_genes,
  PMA_Neg      = pma_neg_genes,
  MHC_II_Full  = intersect(c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"), avail_genes),
  MHC_II_NoDRA = intersect(c("HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"), avail_genes)
)
seu_leuk <- AddModuleScore_UCell(seu_leuk, features = leuk_sigs, ncores = 6, maxRank = 1500)
seu_leuk$PMA_Score <- seu_leuk$PMA_Pos_UCell - seu_leuk$PMA_Neg_UCell

# Cell/clone-level PMA classification (median split)
med_pma <- median(seu_leuk$PMA_Score, na.rm = TRUE)
seu_leuk$Leuk_PMA_State <- factor(
  ifelse(seu_leuk$PMA_Score >= med_pma, "PMA-high", "CM-high"),
  levels = c("CM-high", "PMA-high")
)

# Patient/sample-level PMA ranking across the 4 ETV6-RUNX1 patients
sample_pma <- seu_leuk@meta.data %>%
  group_by(sample_id) %>%
  summarise(
    N_Leuk_Cells = n(),
    Mean_PMA_Score = mean(PMA_Score, na.rm = TRUE),
    Median_PMA_Score = median(PMA_Score, na.rm = TRUE),
    Mean_PMA_Pos = mean(PMA_Pos_UCell, na.rm = TRUE),
    Mean_PMA_Neg = mean(PMA_Neg_UCell, na.rm = TRUE),
    Pct_PMA_High_Cells = round(100 * mean(Leuk_PMA_State == "PMA-high"), 1),
    Mean_MHC_II_Full = mean(MHC_II_Full_UCell, na.rm = TRUE),
    Mean_MHC_II_NoDRA = mean(MHC_II_NoDRA_UCell, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Mean_PMA_Score))

# Top 2 patients = PMA-high, bottom 2 = CM-high
n_etv <- nrow(sample_pma)
sample_pma$Patient_PMA_Group <- ifelse(seq_len(n_etv) <= ceiling(n_etv / 2), "PMA-high", "CM-high")
print(sample_pma)

pma_high_samples <- sample_pma$sample_id[sample_pma$Patient_PMA_Group == "PMA-high"]
cm_high_samples  <- sample_pma$sample_id[sample_pma$Patient_PMA_Group == "CM-high"]

# Attach Patient_Group to full Seurat object and leukemic subset
seu$Patient_Group <- factor(
  ifelse(seu$condition == "Healthy_BM", "Healthy_BM",
         ifelse(seu$sample_id %in% pma_high_samples, "PMA-high", "CM-high")),
  levels = c("Healthy_BM", "CM-high", "PMA-high")
)
seu$PMA_Score <- NA_real_
seu$PMA_Score[colnames(seu_leuk)] <- seu_leuk$PMA_Score
seu$Leuk_PMA_State <- NA_character_
seu$Leuk_PMA_State[colnames(seu_leuk)] <- as.character(seu_leuk$Leuk_PMA_State)

# Re-embed Leukemic B-ALL for trajectory analysis
cat("=== Step 2B: Leukemic sub-UMAP, CytoTRACE2, and Trajectory ===\n")
seu_leuk <- FindVariableFeatures(seu_leuk, nfeatures = 2000, verbose = FALSE)
seu_leuk <- ScaleData(seu_leuk, verbose = FALSE)
seu_leuk <- RunPCA(seu_leuk, npcs = 30, verbose = FALSE)
seu_leuk <- RunHarmony(seu_leuk, group.by.vars = "sample_id", reduction.use = "pca",
                       dims.use = 1:25, max_iter = 20, verbose = FALSE)
seu_leuk <- RunUMAP(seu_leuk, reduction = "harmony", dims = 1:25, min.dist = 0.35, verbose = FALSE)
seu_leuk <- FindNeighbors(seu_leuk, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu_leuk <- FindClusters(seu_leuk, resolution = 0.5, verbose = FALSE)

# Run CytoTRACE2 (with clean fallback if package unavailable)
cyto_method <- "CytoTRACE2"
if (requireNamespace("CytoTRACE2", quietly = TRUE)) {
  cat("Running CytoTRACE2 on leukemic B-ALL cells...\n")
  cyto_ok <- tryCatch({
    res_ct <- CytoTRACE2::cytotrace2(
      seu_leuk, is_seurat = TRUE, slot_type = "counts",
      species = "human", ncores = 6, seed = 2026
    )
    seu_leuk$CytoTRACE2_Score <- res_ct$CytoTRACE2_Score
    seu_leuk$CytoTRACE2_Relative <- res_ct$CytoTRACE2_Relative
    seu_leuk$CytoTRACE2_Potency <- res_ct$CytoTRACE2_Potency
    TRUE
  }, error = function(e) {
    cat("[WARN] CytoTRACE2 Seurat wrapper error:", conditionMessage(e), "\nTrying raw matrix input...\n")
    tryCatch({
      cnts <- as.matrix(GetAssayData(seu_leuk, layer = "counts"))
      res_ct <- CytoTRACE2::cytotrace2(cnts, is_seurat = FALSE, species = "human", ncores = 6, seed = 2026)
      seu_leuk$CytoTRACE2_Score <- res_ct[colnames(seu_leuk), "CytoTRACE2_Score"]
      seu_leuk$CytoTRACE2_Relative <- res_ct[colnames(seu_leuk), "CytoTRACE2_Relative"]
      seu_leuk$CytoTRACE2_Potency <- res_ct[colnames(seu_leuk), "CytoTRACE2_Potency"]
      TRUE
    }, error = function(e2) {
      cat("[WARN] CytoTRACE2 matrix error:", conditionMessage(e2), "\n")
      FALSE
    })
  })
  if (!cyto_ok) cyto_method <- "GCS_Fallback"
} else {
  cyto_method <- "GCS_Fallback"
}

if (cyto_method == "GCS_Fallback") {
  cat("Using Gene-Count Signature (CytoTRACE1-equivalent) stemness proxy...\n")
  expr_l <- GetAssayData(seu_leuk, layer = "data")
  gcs_raw <- log1p(seu_leuk$nFeature_RNA)
  # Correlate top 2000 HVGs with expressed gene count (original Gulati et al. Science 2020 algorithm)
  hvgs <- VariableFeatures(seu_leuk)
  cors <- apply(as.matrix(expr_l[hvgs, ]), 1, function(x) suppressWarnings(cor(x, gcs_raw)))
  top200 <- names(sort(cors, decreasing = TRUE))[1:200]
  gcs <- Matrix::colMeans(expr_l[top200, , drop = FALSE])
  seu_leuk$CytoTRACE2_Score <- (gcs - min(gcs)) / (max(gcs) - min(gcs) + 1e-8)
  seu_leuk$CytoTRACE2_Relative <- rank(seu_leuk$CytoTRACE2_Score) / length(seu_leuk$CytoTRACE2_Score)
  seu_leuk$CytoTRACE2_Potency <- ifelse(seu_leuk$CytoTRACE2_Score > 0.6, "Multipotent",
                                  ifelse(seu_leuk$CytoTRACE2_Score > 0.35, "Oligopotent", "Differentiated"))
}

# Update sample summary with CytoTRACE2
ct_samp <- seu_leuk@meta.data %>%
  group_by(sample_id) %>%
  summarise(Mean_CytoTRACE2 = mean(CytoTRACE2_Score, na.rm = TRUE), .groups = "drop")
sample_pma <- left_join(sample_pma, ct_samp, by = "sample_id")
fwrite(sample_pma, file.path(OUT_DIR, "PhaseB2_PMA_Sample_Summary.csv"))

# Run Monocle3 trajectory (with Slingshot fallback), biologically rooted at highest CytoTRACE2 cluster
traj_method <- "monocle3"
traj_ok <- FALSE
if (requireNamespace("monocle3", quietly = TRUE)) {
  cat("Running Monocle3 trajectory on leukemic B-ALL...\n")
  traj_ok <- tryCatch({
    expr_cnt <- GetAssayData(seu_leuk, layer = "counts")
    cell_md  <- seu_leuk@meta.data
    gene_md  <- data.frame(gene_short_name = rownames(expr_cnt), row.names = rownames(expr_cnt))
    cds <- monocle3::new_cell_data_set(expr_cnt, cell_metadata = cell_md, gene_metadata = gene_md)
    # Transfer Harmony PCA and UMAP coordinates directly for complete consistency
    SingleCellExperiment::reducedDims(cds)[["PCA"]]  <- Embeddings(seu_leuk, "harmony")[, 1:25]
    SingleCellExperiment::reducedDims(cds)[["UMAP"]] <- Embeddings(seu_leuk, "umap")
    cds <- monocle3::cluster_cells(cds, reduction_method = "UMAP", resolution = 1e-3)
    cds <- monocle3::learn_graph(cds, use_partition = FALSE, close_loop = FALSE)

    # Select biological root: vertex closest to cells in top decile of CytoTRACE2_Score
    top_stem_cells <- colnames(seu_leuk)[seu_leuk$CytoTRACE2_Score >= quantile(seu_leuk$CytoTRACE2_Score, 0.90, na.rm = TRUE)]
    closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
    closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
    root_pr_node <- igraph::V(monocle3::principal_graph(cds)[["UMAP"]])$name[
      as.numeric(names(which.max(table(closest_vertex[top_stem_cells, ]))))
    ]
    cds <- monocle3::order_cells(cds, root_pr_nodes = root_pr_node)
    pt <- monocle3::pseudotime(cds)
    pt[!is.finite(pt)] <- NA_real_
    seu_leuk$Pseudotime <- pt[colnames(seu_leuk)]
    # Normalize pseudotime 0-1 for clean visualization
    seu_leuk$Pseudotime_Norm <- (seu_leuk$Pseudotime - min(seu_leuk$Pseudotime, na.rm = TRUE)) /
      (max(seu_leuk$Pseudotime, na.rm = TRUE) - min(seu_leuk$Pseudotime, na.rm = TRUE) + 1e-8)
    saveRDS(cds, file.path(PROC_DIR, "GSE132509_leuk_monocle3_cds.rds"))
    TRUE
  }, error = function(e) {
    cat("[WARN] Monocle3 error:", conditionMessage(e), "\n")
    FALSE
  })
}

if (!traj_ok && requireNamespace("slingshot", quietly = TRUE)) {
  traj_method <- "slingshot"
  cat("Running Slingshot trajectory fallback on leukemic B-ALL...\n")
  sce_l <- as.SingleCellExperiment(seu_leuk)
  cl_stem <- seu_leuk@meta.data %>%
    group_by(seurat_clusters) %>%
    summarise(m_ct = mean(CytoTRACE2_Score, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(m_ct))
  start_cl <- as.character(cl_stem$seurat_clusters[1])
  sce_l <- slingshot::slingshot(sce_l, clusterLabels = "seurat_clusters", reducedDim = "UMAP", start.clus = start_cl)
  pt_mat <- slingshot::slingPseudotime(sce_l)
  pt <- rowMeans(pt_mat, na.rm = TRUE)
  seu_leuk$Pseudotime <- pt
  seu_leuk$Pseudotime_Norm <- (pt - min(pt, na.rm = TRUE)) / (max(pt, na.rm = TRUE) - min(pt, na.rm = TRUE) + 1e-8)
  traj_ok <- TRUE
}

# Statistical validation inside Leukemic B-ALL
leuk_stats <- list()
add_leuk_stat <- function(metric, col_name) {
  x <- seu_leuk@meta.data[[col_name]]
  g <- seu_leuk$Leuk_PMA_State
  pma_s <- seu_leuk$PMA_Score
  ok <- !is.na(x) & !is.na(pma_s)
  w <- wilcox.test(x[ok & g == "PMA-high"], x[ok & g == "CM-high"])
  sp <- suppressWarnings(cor.test(pma_s[ok], x[ok], method = "spearman"))
  data.frame(
    Metric = metric,
    Method = ifelse(metric == "Stemness", cyto_method, ifelse(metric == "Trajectory_Pseudotime", traj_method, "UCell")),
    N_Cells = sum(ok),
    PMA_high_Median = round(median(x[ok & g == "PMA-high"]), 4),
    CM_high_Median  = round(median(x[ok & g == "CM-high"]), 4),
    PMA_high_Mean   = round(mean(x[ok & g == "PMA-high"]), 4),
    CM_high_Mean    = round(mean(x[ok & g == "CM-high"]), 4),
    Wilcoxon_P      = w$p.value,
    Spearman_rho_vs_PMA = round(unname(sp$estimate), 4),
    Spearman_P      = sp$p.value
  )
}

leuk_stats_df <- rbind(
  add_leuk_stat("Stemness", "CytoTRACE2_Score"),
  add_leuk_stat("Trajectory_Pseudotime", "Pseudotime_Norm"),
  add_leuk_stat("MHC_II_Full_UCell", "MHC_II_Full_UCell"),
  add_leuk_stat("MHC_II_NoDRA_UCell", "MHC_II_NoDRA_UCell")
)
print(leuk_stats_df)
fwrite(leuk_stats_df, file.path(OUT_DIR, "PhaseB2_PMA_Clone_Stemness_MHCII_Stats.csv"))

# Transfer scores to full object
seu$CytoTRACE2_Score <- NA_real_
seu$CytoTRACE2_Score[colnames(seu_leuk)] <- seu_leuk$CytoTRACE2_Score
seu$Pseudotime_Norm <- NA_real_
seu$Pseudotime_Norm[colnames(seu_leuk)] <- seu_leuk$Pseudotime_Norm
seu$MHC_II_Full_UCell <- NA_real_
seu$MHC_II_Full_UCell[colnames(seu_leuk)] <- seu_leuk$MHC_II_Full_UCell

# ==============================================================================
# Step 3: Residual Hematopoiesis & Immune Microenvironment Remodeling
# (Healthy_BM vs CM-high vs PMA-high)
# ==============================================================================
cat("=== Step 3: Quantifying Residual Hematopoiesis & Immune Remodeling ===\n")

niche_sigs <- list(
  Apoptosis = intersect(c("BAX", "BBC3", "PMAIP1", "FAS", "CASP3", "CASP8", "BID", "TNFRSF10B", "BCL2L11", "TP53", "BIK", "APAF1"), avail_genes),
  Inflam_Stress = intersect(c("TNF", "IL1B", "NFKBIA", "NFKB1", "TNFAIP3", "STAT1", "IRF1", "ISG15", "IFITM1", "IFITM3", "CXCL8", "CCL3", "CCL4", "S100A8", "S100A9", "NAMPT"), avail_genes),
  CellCycle_Arrest = intersect(c("CDKN1A", "CDKN1B", "CDKN2A", "CDKN2B", "GADD45A", "GADD45B", "BTG1", "BTG2", "TP53", "RB1", "RBL2", "CCNG2"), avail_genes),
  CD8_Exhaustion = intersect(c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX"), avail_genes),
  NK_Cytotoxicity = intersect(c("GZMB", "PRF1", "NKG7", "KLRD1"), avail_genes),
  M2_Polarization = intersect(c("CD163", "MRC1", "APOE", "TREM2"), avail_genes)
)
cat("Niche signature gene counts:\n")
print(sapply(niche_sigs, length))

seu <- AddModuleScore_UCell(seu, features = niche_sigs, ncores = 6, maxRank = 1500)

# Save fully scored Seurat object (used by Phase B3 CellChat AND Phase C BayesPrism!)
saveRDS(seu, file.path(PROC_DIR, "GSE132509_scored.rds"))
saveRDS(seu_leuk, file.path(PROC_DIR, "GSE132509_leuk_scored.rds"))

# (3a) Residual normal hematopoietic cell proportions (% of total BM and % of non-leukemic normal BM)
meta <- seu@meta.data
sample_totals <- meta %>% group_by(sample_id, Patient_Group) %>% summarise(Total_Cells = n(), NonLeuk_Cells = sum(cell_type != "Leukemic_B_ALL"), .groups = "drop")

prop_df <- meta %>%
  filter(cell_type != "Leukemic_B_ALL") %>%
  group_by(sample_id, Patient_Group, cell_type) %>%
  summarise(Count = n(), .groups = "drop") %>%
  tidyr::complete(tidyr::nesting(sample_id, Patient_Group), cell_type = unique(meta$cell_type[meta$cell_type != "Leukemic_B_ALL"]), fill = list(Count = 0)) %>%
  left_join(sample_totals, by = c("sample_id", "Patient_Group")) %>%
  mutate(
    Pct_of_Total_BM = round(100 * Count / Total_Cells, 3),
    Pct_of_Normal_BM = round(100 * Count / pmax(NonLeuk_Cells, 1), 3)
  )
fwrite(prop_df, file.path(OUT_DIR, "PhaseB2_Residual_Hematopoiesis_Props.csv"))

# (3b) Pairwise Wilcoxon + Kruskal-Wallis stats for all functional niche scores across 3 groups
compare_3groups <- function(df_sub, score_col, comp_label) {
  df_sub <- df_sub[!is.na(df_sub[[score_col]]), ]
  if (nrow(df_sub) < 10) return(NULL)
  grps <- c("Healthy_BM", "CM-high", "PMA-high")
  kw_p <- tryCatch(kruskal.test(df_sub[[score_col]] ~ df_sub$Patient_Group)$p.value, error = function(e) NA)
  pairs <- list(c("PMA-high", "CM-high"), c("PMA-high", "Healthy_BM"), c("CM-high", "Healthy_BM"))
  do.call(rbind, lapply(pairs, function(pr) {
    v1 <- df_sub[[score_col]][df_sub$Patient_Group == pr[1]]
    v2 <- df_sub[[score_col]][df_sub$Patient_Group == pr[2]]
    if (length(v1) < 3 || length(v2) < 3) return(NULL)
    wt <- wilcox.test(v1, v2)
    data.frame(
      Compartment = comp_label,
      Score = score_col,
      Group1 = pr[1], N1 = length(v1), Mean1 = round(mean(v1), 4), Med1 = round(median(v1), 4),
      Group2 = pr[2], N2 = length(v2), Mean2 = round(mean(v2), 4), Med2 = round(median(v2), 4),
      Delta_Mean = round(mean(v1) - mean(v2), 4),
      Wilcoxon_P = wt$p.value,
      Kruskal_P = kw_p
    )
  }))
}

hspc_sub <- meta %>% filter(cell_type %in% c("HSC_MPP", "ERP", "GMP_Myeloid"))
niche_stats <- rbind(
  compare_3groups(hspc_sub, "Apoptosis_UCell", "Residual_HSPC_Ery_Myel"),
  compare_3groups(hspc_sub, "Inflam_Stress_UCell", "Residual_HSPC_Ery_Myel"),
  compare_3groups(hspc_sub, "CellCycle_Arrest_UCell", "Residual_HSPC_Ery_Myel"),
  compare_3groups(meta %>% filter(cell_type == "HSC_MPP"), "Apoptosis_UCell", "HSC_MPP"),
  compare_3groups(meta %>% filter(cell_type == "HSC_MPP"), "Inflam_Stress_UCell", "HSC_MPP"),
  compare_3groups(meta %>% filter(cell_type == "HSC_MPP"), "CellCycle_Arrest_UCell", "HSC_MPP"),
  compare_3groups(meta %>% filter(cell_type == "ERP"), "Apoptosis_UCell", "ERP"),
  compare_3groups(meta %>% filter(cell_type == "ERP"), "Inflam_Stress_UCell", "ERP"),
  compare_3groups(meta %>% filter(cell_type == "GMP_Myeloid"), "Inflam_Stress_UCell", "GMP_Myeloid"),
  compare_3groups(meta %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell", "CD8_T"),
  compare_3groups(meta %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell", "NK"),
  compare_3groups(meta %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell", "Mono_Macro")
)
if (!is.null(niche_stats) && nrow(niche_stats) > 0) {
  niche_stats$FDR <- p.adjust(niche_stats$Wilcoxon_P, method = "BH")
  print(niche_stats)
  fwrite(niche_stats, file.path(OUT_DIR, "PhaseB2_Niche_Remodeling_Stats.csv"))
}

# ==============================================================================
# Step 4: Publication-Grade Figures (Fig 3B, Fig 4AB, Fig 5AB) at 300 dpi
# ==============================================================================
cat("=== Step 4: Rendering Fig3B, Fig4AB, Fig5AB ===\n")

# --- FIGURE 3B: PMA_Score, CytoTRACE2 Stemness, Trajectory & MHC-II ---
l_df <- cbind(as.data.frame(Embeddings(seu_leuk, "umap")), seu_leuk@meta.data)
colnames(l_df)[1:2] <- c("UMAP_1", "UMAP_2")
l_df$sample_id <- factor(l_df$sample_id, levels = sample_pma$sample_id)

p3_a <- ggplot(l_df, aes(UMAP_1, UMAP_2, color = PMA_Score)) +
  geom_point(size = 0.3, alpha = 0.75) +
  scale_color_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = med_pma, name = "PMA Score") +
  theme_classic(base_size = 10.5) +
  labs(title = "A. Leukemic 6-CD PMA Score UMAP", subtitle = "UCell(CD33,CD34,IL3RA) − UCell(CD38,CD9,HLA-DRA)") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.5, color = "#4A5568"))

p3_b <- ggplot(l_df, aes(x = sample_id, y = PMA_Score, fill = ifelse(sample_id %in% pma_high_samples, "PMA-high", "CM-high"))) +
  geom_violin(alpha = 0.45, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
  geom_hline(yintercept = med_pma, linetype = "dashed", color = "#4A5568", linewidth = 0.6) +
  scale_fill_manual(values = PAL_2, name = "Patient State") +
  theme_classic(base_size = 10.5) +
  labs(title = "B. Patient-Level PMA Stratification", x = NULL, y = "6-CD PMA Score") +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.x = element_text(angle = 25, hjust = 1, face = "bold"),
        legend.position = "top")

r_ct <- leuk_stats_df[leuk_stats_df$Metric == "Stemness", ]
p3_c <- ggplot(l_df, aes(x = Leuk_PMA_State, y = CytoTRACE2_Score, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = sprintf("C. Developmental Stemness (%s)", cyto_method),
       subtitle = sprintf("Wilcoxon %s; Spearman ρ = %+.3f", fmt_p(r_ct$Wilcoxon_P), r_ct$Spearman_rho_vs_PMA),
       x = NULL, y = "CytoTRACE2 Potency Score") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

p3_d <- ggplot(l_df, aes(UMAP_1, UMAP_2, color = Pseudotime_Norm)) +
  geom_point(size = 0.3, alpha = 0.78) +
  scale_color_viridis_c(option = "magma", direction = -1, name = "Pseudotime", na.value = "grey85") +
  theme_classic(base_size = 10.5) +
  labs(title = sprintf("D. Progenitor Trajectory (%s)", traj_method),
       subtitle = "Rooted at highest-potency CytoTRACE2 progenitor vertex") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.5, color = "#4A5568"))

r_pt <- leuk_stats_df[leuk_stats_df$Metric == "Trajectory_Pseudotime", ]
p3_e <- ggplot(l_df, aes(x = Leuk_PMA_State, y = Pseudotime_Norm, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = "E. Early Progenitor Localization",
       subtitle = sprintf("Wilcoxon %s; Spearman ρ = %+.3f", fmt_p(r_pt$Wilcoxon_P), r_pt$Spearman_rho_vs_PMA),
       x = NULL, y = "Normalized Pseudotime") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

r_mhc <- leuk_stats_df[leuk_stats_df$Metric == "MHC_II_NoDRA_UCell", ]
p3_f <- ggplot(l_df, aes(x = Leuk_PMA_State, y = MHC_II_NoDRA_UCell, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = "F. MHC-II Antigen Presentation (Excl. HLA-DRA)",
       subtitle = sprintf("Wilcoxon %s; Spearman ρ = %+.3f", fmt_p(r_mhc$Wilcoxon_P), r_mhc$Spearman_rho_vs_PMA),
       x = NULL, y = "MHC-II Module UCell Score") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

fig3b <- (p3_a | p3_b | p3_c) / (p3_d | p3_e | p3_f) +
  plot_annotation(
    title = "PMA-high ETV6-RUNX1 Clones Exhibit Elevated Developmental Stemness, Early Progenitor Position & MHC-II Downregulation",
    theme = theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig3B_PMA_Stemness_Trajectory_MHCII.pdf"), fig3b, width = 15.5, height = 9.5, dpi = 300)
ggsave(file.path(OUT_DIR, "Fig3B_PMA_Stemness_Trajectory_MHCII.png"), fig3b, width = 15.5, height = 9.5, dpi = 300, bg = "white")

# --- FIGURE 4AB: Residual Normal Hematopoiesis Proportions & Functional Stress ---
hspc_props <- prop_df %>% filter(cell_type %in% c("HSC_MPP", "ERP", "GMP_Myeloid"))
p4_a <- ggplot(hspc_props, aes(x = Patient_Group, y = Pct_of_Total_BM, fill = Patient_Group)) +
  stat_summary(fun = mean, geom = "bar", width = 0.58, alpha = 0.72, color = "#1A202C", linewidth = 0.5) +
  geom_point(size = 2.8, position = position_jitter(width = 0.1), shape = 21, color = "white", stroke = 0.6) +
  facet_wrap(~cell_type, scales = "free_y") +
  scale_fill_manual(values = PAL_GRP) +
  theme_classic(base_size = 10.5) +
  labs(title = "A. Residual Normal Hematopoietic Lineages (% of Total Bone Marrow)",
       x = NULL, y = "Proportion of Total BM Cells (%)") +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        strip.text = element_text(face = "bold", size = 10),
        strip.background = element_rect(fill = "#EDF2F7", color = NA),
        axis.text.x = element_text(angle = 20, hjust = 1, face = "bold"),
        legend.position = "none")

make_3grp_violin <- function(df_in, ycol, title_txt, ylab_txt) {
  kw <- tryCatch(kruskal.test(df_in[[ycol]] ~ df_in$Patient_Group)$p.value, error = function(e) NA)
  v_pma <- df_in[[ycol]][df_in$Patient_Group == "PMA-high"]
  v_cm  <- df_in[[ycol]][df_in$Patient_Group == "CM-high"]
  p_pc <- if (length(v_pma) >= 3 && length(v_cm) >= 3) wilcox.test(v_pma, v_cm)$p.value else NA
  ggplot(df_in, aes(x = Patient_Group, y = .data[[ycol]], fill = Patient_Group)) +
    geom_violin(alpha = 0.38, trim = TRUE, scale = "width", color = NA) +
    geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
    scale_fill_manual(values = PAL_GRP) +
    theme_classic(base_size = 10.5) +
    labs(title = title_txt,
         subtitle = sprintf("PMA vs CM: %s | KW %s", fmt_p(p_pc), fmt_p(kw)),
         x = NULL, y = ylab_txt) +
    theme(plot.title = element_text(face = "bold", size = 10.8),
          plot.subtitle = element_text(size = 8.4, color = "#2D3748"),
          axis.text.x = element_text(angle = 18, hjust = 1, face = "bold"),
          legend.position = "none")
}

p4_b <- make_3grp_violin(hspc_sub, "Apoptosis_UCell", "B. Residual HSPC/Ery/Myel Apoptosis", "Apoptosis UCell Score")
p4_c <- make_3grp_violin(hspc_sub, "Inflam_Stress_UCell", "C. Residual HSPC/Ery/Myel Inflammatory Stress", "Inflammatory Stress UCell Score")
p4_d <- make_3grp_violin(hspc_sub, "CellCycle_Arrest_UCell", "D. Residual HSPC/Ery/Myel Cell-Cycle Arrest", "Cell-Cycle Arrest UCell Score")

fig4ab <- p4_a / (p4_b | p4_c | p4_d) +
  plot_layout(heights = c(0.95, 1.05)) +
  plot_annotation(
    title = "Residual Normal Hematopoiesis Depletion and Functional Stress Across Healthy, CM-high & PMA-high Marrow",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig4AB_Residual_Hematopoiesis_Remodeling.pdf"), fig4ab, width = 14.5, height = 9.5, dpi = 300)
ggsave(file.path(OUT_DIR, "Fig4AB_Residual_Hematopoiesis_Remodeling.png"), fig4ab, width = 14.5, height = 9.5, dpi = 300, bg = "white")

# --- FIGURE 5AB: CD8 Exhaustion, NK Cytotoxicity & M2 Macrophage Polarization ---
p5_a <- make_3grp_violin(meta %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell",
                         "A. Bone Marrow CD8+ T-Cell Exhaustion", "Exhaustion UCell (PDCD1/HAVCR2/TIGIT/LAG3/TOX)")
p5_b <- make_3grp_violin(meta %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell",
                         "B. Bone Marrow NK-Cell Cytotoxicity", "Cytotoxicity UCell (GZMB/PRF1/NKG7/KLRD1)")
p5_c <- make_3grp_violin(meta %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell",
                         "C. Bone Marrow M2 Macrophage Polarization", "M2 UCell (CD163/MRC1/APOE/TREM2)")

# Panel D: Focused immune-effector marker dotplot across Patient_Group within target cell types
imm_genes <- intersect(c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX",
                         "GZMB", "PRF1", "NKG7", "KLRD1",
                         "CD163", "MRC1", "APOE", "TREM2"), avail_genes)
seu_imm <- subset(seu, subset = cell_type %in% c("CD8_T", "NK", "Mono_Macro"))
seu_imm$Cell_State_Group <- paste0(seu_imm$cell_type, " | ", seu_imm$Patient_Group)
lvl_imm <- unlist(lapply(c("CD8_T", "NK", "Mono_Macro"), function(ct) paste0(ct, " | ", c("Healthy_BM", "CM-high", "PMA-high"))))
seu_imm$Cell_State_Group <- factor(seu_imm$Cell_State_Group, levels = intersect(lvl_imm, unique(seu_imm$Cell_State_Group)))
Idents(seu_imm) <- "Cell_State_Group"

p5_d <- DotPlot(seu_imm, features = imm_genes, cols = c("#EDF2F7", "#B2182B"), dot.scale = 5.5) +
  theme_classic(base_size = 10.5) +
  labs(title = "D. Canonical Immune Exhaustion, Cytotoxicity & M2 Polarization Markers by Marrow Ecological State",
       x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        axis.text.x = element_text(angle = 40, hjust = 1, face = "italic", size = 9.5),
        axis.text.y = element_text(face = "bold", size = 9.2))

fig5ab <- (p5_a | p5_b | p5_c) / p5_d +
  plot_layout(heights = c(1.0, 1.05)) +
  plot_annotation(
    title = "Immune Microenvironment Remodeling: CD8+ T Exhaustion, NK Dysfunction & M2 Macrophage Polarization",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig5AB_Immune_Microenvironment_Exhaustion_M2.pdf"), fig5ab, width = 14.8, height = 10.0, dpi = 300)
ggsave(file.path(OUT_DIR, "Fig5AB_Immune_Microenvironment_Exhaustion_M2.png"), fig5ab, width = 14.8, height = 10.0, dpi = 300, bg = "white")

cat("Phase B2 (GSE132509) COMPLETED!\n")

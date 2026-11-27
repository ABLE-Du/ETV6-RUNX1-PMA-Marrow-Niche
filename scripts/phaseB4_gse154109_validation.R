#!/usr/bin/env Rscript
# ==============================================================================
# Phase B4: Independent Single-Cell Cohort Validation (GSE154109)
# Bailur et al. (JCI Insight 2020): 7 Pediatric ALL BM + 4 Healthy Donor BM
# Validates: PMA_Score -> Stemness/MHC-II & Marrow T-Exhaustion/NK/M2/HSPC Stress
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
})

options(future.globals.maxSize = 24 * 1024^3)
set.seed(2026)

BASE_DIR <- getwd()
RAW_DIR  <- file.path(BASE_DIR, "data/raw")
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseB")

tar_path <- file.path(RAW_DIR, "GSE154109_RAW.tar")
sc_dir   <- file.path(RAW_DIR, "scRNA/GSE154109")

sample_map <- list(
  "Healthy_1" = "GSM4664009_0064",
  "Healthy_2" = "GSM4664010_3958",
  "Healthy_3" = "GSM4664011_5286",
  "Healthy_4" = "GSM4664012_7903",
  "ALL_1"     = "GSM4664021_1236",
  "ALL_2"     = "GSM4664022_1199",
  "ALL_3"     = "GSM4664023_1167",
  "ALL_4"     = "GSM4664024_1308",
  "ALL_5"     = "GSM4664025_1281",
  "ALL_6"     = "GSM4664026_1277",
  "ALL_7"     = "GSM4664027_1209"
)

# Extract only Healthy + ALL samples from GSE154109_RAW.tar if not already extracted
all_ready <- all(sapply(names(sample_map), function(s) {
  file.exists(file.path(sc_dir, s, "matrix.mtx.gz"))
}))

if (!all_ready) {
  if (!file.exists(tar_path)) {
    cat("[SKIP] GSE154109_RAW.tar not found; skipping GSE154109 validation.\n")
    quit(save = "no", status = 0)
  }
  tmp_ext <- file.path(RAW_DIR, "GSE154109_tar_extract")
  dir.create(tmp_ext, recursive = TRUE, showWarnings = FALSE)
  cat("Extracting GSE154109_RAW.tar...\n")
  untar(tar_path, exdir = tmp_ext)
  for (s in names(sample_map)) {
    prefix <- sample_map[[s]]
    sdir <- file.path(sc_dir, s)
    dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
    for (suf in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
      src <- file.path(tmp_ext, paste0(prefix, "_", suf))
      dst <- file.path(sdir, suf)
      if (file.exists(src) && !file.exists(dst)) file.copy(src, dst)
    }
  }
}

read_10x_v3 <- function(sdir, sample_name) {
  counts <- ReadMtx(
    mtx = file.path(sdir, "matrix.mtx.gz"),
    cells = file.path(sdir, "barcodes.tsv.gz"),
    features = file.path(sdir, "features.tsv.gz"),
    feature.column = 2
  )
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  counts
}

cat("=== Loading GSE154109 (4 Healthy BM + 7 Pediatric ALL BM) ===\n")
seu_list <- lapply(names(sample_map), function(s) {
  mat <- read_10x_v3(file.path(sc_dir, s), s)
  obj <- CreateSeuratObject(counts = mat, project = s, min.cells = 3, min.features = 200)
  obj$sample_id <- s
  obj$condition <- ifelse(grepl("^ALL", s), "Pediatric_ALL", "Healthy_BM")
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj
})
seu <- merge(seu_list[[1]], y = seu_list[-1])
seu <- JoinLayers(seu)
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
cat("GSE154109 Post-QC cells:", ncol(seu), "\n")

seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunHarmony(seu, group.by.vars = "sample_id", reduction.use = "pca", dims.use = 1:25, max_iter = 20, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.8, verbose = FALSE)

# Annotate compartments cleanly
avail <- rownames(seu)
expr_m <- GetAssayData(seu, layer = "data")
msets <- list(
  Leuk_Blast = intersect(c("DNTT", "VPREB1", "IGLL1", "MME", "CD79A", "PAX5", "SOX4", "CD19"), avail),
  Normal_B   = intersect(c("MS4A1", "IGHD", "TCL1A", "BANK1", "MZB1"), avail),
  T_Cell     = intersect(c("CD3D", "CD3E", "CD3G", "TRAC"), avail),
  CD8_T      = intersect(c("CD8A", "CD8B", "GZMK", "CCL5"), avail),
  NK         = intersect(c("GNLY", "KLRD1", "KLRF1", "PRF1", "GZMB", "NCAM1"), avail),
  ERP        = intersect(c("GATA1", "GYPA", "ALAS2", "KLF1", "TFRC", "AHSP", "CA1"), avail),
  Mono_Macro = intersect(c("CD14", "LYZ", "CSF1R", "CD68", "FCGR3A", "S100A8", "S100A9", "C1QA"), avail),
  HSC_MPP    = intersect(c("CD34", "AVP", "HLF", "SPINK2", "CRHBP"), avail)
)

cl_ids <- as.character(seu$seurat_clusters)
cl_map <- sapply(unique(cl_ids), function(cl) {
  idx <- which(cl_ids == cl)
  pct_all <- mean(seu$condition[idx] == "Pediatric_ALL")
  sc <- sapply(msets, function(g) if (length(g) == 0) 0 else mean(Matrix::colMeans(expr_m[g, idx, drop = FALSE])))
  if (sc["T_Cell"] > 0.55) {
    if (sc["CD8_T"] > 0.35) return("CD8_T") else return("CD4_Treg")
  }
  if (sc["NK"] > 0.7 && sc["T_Cell"] < 0.55) return("NK")
  if (sc["ERP"] > 0.75 && sc["Leuk_Blast"] < 0.5) return("ERP")
  if (sc["Mono_Macro"] > 0.55 && sc["Leuk_Blast"] < 0.5) return("Mono_Macro")
  if (sc["HSC_MPP"] > 0.35 && sc["Leuk_Blast"] < 0.45) return("HSC_MPP")
  if (sc["Leuk_Blast"] > 0.4 && pct_all > 0.65) return("Leukemic_B_ALL")
  if (sc["Normal_B"] > 0.6) return("Normal_B_Plasma")
  return(names(which.max(c(Leukemic_B_ALL = sc["Leuk_Blast"], Mono_Macro = sc["Mono_Macro"],
                           ERP = sc["ERP"], CD4_Treg = sc["T_Cell"], NK = sc["NK"]))))
})
names(cl_map) <- unique(cl_ids)
seu$cell_type <- unname(cl_map[cl_ids])
seu$cell_type[seu$condition == "Healthy_BM" & seu$cell_type == "Leukemic_B_ALL"] <- "Normal_B_Plasma"

# Refine CD8_T vs CD4_Treg vs NK inside T/NK cells at cell level
cd3_e <- Matrix::colMeans(expr_m[intersect(c("CD3D", "CD3E"), avail), , drop = FALSE])
cd8_e <- Matrix::colMeans(expr_m[intersect(c("CD8A", "CD8B"), avail), , drop = FALSE])
nk_e  <- Matrix::colMeans(expr_m[intersect(c("GNLY", "KLRD1", "KLRF1", "TYROBP"), avail), , drop = FALSE])
seu$cell_type[seu$cell_type %in% c("CD4_Treg", "CD8_T") & cd8_e > 0.4] <- "CD8_T"
seu$cell_type[seu$cell_type %in% c("CD4_Treg", "CD8_T") & cd3_e == 0 & nk_e > 0.8] <- "NK"

cat("GSE154109 cell counts:\n")
print(table(seu$sample_id, seu$cell_type))

# UCell scoring
sigs <- list(
  PMA_Pos = intersect(c("CD33", "CD34", "IL3RA"), avail),
  PMA_Neg = intersect(c("CD38", "CD9", "HLA-DRA"), avail),
  MHC_II_NoDRA = intersect(c("HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CIITA"), avail),
  CD8_Exhaustion = intersect(c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX"), avail),
  NK_Cytotoxicity = intersect(c("GZMB", "PRF1", "NKG7", "KLRD1"), avail),
  M2_Polarization = intersect(c("CD163", "MRC1", "APOE", "TREM2"), avail),
  Inflam_Stress = intersect(c("TNF", "IL1B", "NFKBIA", "STAT1", "IRF1", "ISG15", "CXCL8", "CCL3", "S100A8", "S100A9"), avail)
)
seu <- AddModuleScore_UCell(seu, features = sigs, ncores = 6, maxRank = 1500)
seu$PMA_Score <- seu$PMA_Pos_UCell - seu$PMA_Neg_UCell

# Classify 7 ALL samples into PMA-high vs CM-high by leukemic mean PMA_Score
leuk_md <- seu@meta.data %>% filter(cell_type == "Leukemic_B_ALL")
samp_pma <- leuk_md %>%
  group_by(sample_id) %>%
  summarise(
    N_Leuk = n(),
    Mean_PMA = mean(PMA_Score, na.rm = TRUE),
    Median_PMA = median(PMA_Score, na.rm = TRUE),
    Mean_MHC_II = mean(MHC_II_NoDRA_UCell, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Mean_PMA))

if (nrow(samp_pma) >= 2) {
  samp_pma$Patient_PMA_Group <- ifelse(seq_len(nrow(samp_pma)) <= ceiling(nrow(samp_pma) / 2), "PMA-high", "CM-high")
  pma_hi <- samp_pma$sample_id[samp_pma$Patient_PMA_Group == "PMA-high"]
  seu$Patient_Group <- factor(
    ifelse(seu$condition == "Healthy_BM", "Healthy_BM",
           ifelse(seu$sample_id %in% pma_hi, "PMA-high", "CM-high")),
    levels = c("Healthy_BM", "CM-high", "PMA-high")
  )
} else {
  seu$Patient_Group <- factor(seu$condition, levels = c("Healthy_BM", "Pediatric_ALL"))
}
print(samp_pma)
fwrite(samp_pma, file.path(OUT_DIR, "PhaseB4_GSE154109_Sample_PMA_Summary.csv"))

# Validate immune & MHC-II stats
md <- seu@meta.data
val_rows <- list()
add_cmp <- function(df_s, col, label, g1, g2) {
  v1 <- df_s[[col]][df_s$Patient_Group == g1]
  v2 <- df_s[[col]][df_s$Patient_Group == g2]
  if (length(v1) < 5 || length(v2) < 5) return(NULL)
  wt <- wilcox.test(v1, v2)
  data.frame(Cohort = "GSE154109", Feature = label, Group1 = g1, N1 = length(v1), Mean1 = round(mean(v1), 4),
             Group2 = g2, N2 = length(v2), Mean2 = round(mean(v2), 4), Wilcoxon_P = wt$p.value)
}

if ("PMA-high" %in% seu$Patient_Group && "CM-high" %in% seu$Patient_Group) {
  val_rows <- list(
    add_cmp(md %>% filter(cell_type == "Leukemic_B_ALL"), "MHC_II_NoDRA_UCell", "Leuk_MHC_II_NoDRA", "PMA-high", "CM-high"),
    add_cmp(md %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell", "CD8_T_Exhaustion", "PMA-high", "CM-high"),
    add_cmp(md %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell", "CD8_T_Exhaustion", "PMA-high", "Healthy_BM"),
    add_cmp(md %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell", "NK_Cytotoxicity", "PMA-high", "CM-high"),
    add_cmp(md %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell", "NK_Cytotoxicity", "PMA-high", "Healthy_BM"),
    add_cmp(md %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell", "M2_Polarization", "PMA-high", "CM-high"),
    add_cmp(md %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell", "M2_Polarization", "PMA-high", "Healthy_BM"),
    add_cmp(md %>% filter(cell_type %in% c("HSC_MPP", "ERP")), "Inflam_Stress_UCell", "HSPC_Ery_Inflam_Stress", "PMA-high", "CM-high")
  )
  val_df <- do.call(rbind, val_rows)
  print(val_df)
  fwrite(val_df, file.path(OUT_DIR, "PhaseB4_GSE154109_Validation_Stats.csv"))

  # Render clean 4-panel GSE154109 validation figure
  PAL_GRP <- c("Healthy_BM" = "#1F9D8B", "CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
  fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, "P < 0.0001", sprintf("P = %.4f", p)))
  mk_vp <- function(sub_d, ycol, ttl, yl) {
    v1 <- sub_d[[ycol]][sub_d$Patient_Group == "PMA-high"]
    v2 <- sub_d[[ycol]][sub_d$Patient_Group == "CM-high"]
    pp <- if (length(v1) >= 5 && length(v2) >= 5) wilcox.test(v1, v2)$p.value else NA
    ggplot(sub_d, aes(Patient_Group, .data[[ycol]], fill = Patient_Group)) +
      geom_violin(alpha = 0.38, trim = TRUE, scale = "width", color = NA) +
      geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
      scale_fill_manual(values = PAL_GRP) +
      theme_classic(base_size = 10.5) +
      labs(title = ttl, subtitle = paste("PMA vs CM:", fmt_p(pp)), x = NULL, y = yl) +
      theme(plot.title = element_text(face = "bold", size = 10.8),
            axis.text.x = element_text(angle = 18, hjust = 1, face = "bold"), legend.position = "none")
  }
  q1 <- mk_vp(md %>% filter(cell_type == "Leukemic_B_ALL", Patient_Group != "Healthy_BM"), "MHC_II_NoDRA_UCell", "A. Leukemic MHC-II (GSE154109)", "MHC-II UCell")
  q2 <- mk_vp(md %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell", "B. Marrow CD8+ T Exhaustion", "Exhaustion UCell")
  q3 <- mk_vp(md %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell", "C. Marrow NK Cytotoxicity", "Cytotoxicity UCell")
  q4 <- mk_vp(md %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell", "D. Marrow M2 Polarization", "M2 UCell")
  fig_val <- (q1 | q2 | q3 | q4) +
    plot_annotation(
      title = "Independent Single-Cell Cohort Validation (GSE154109: 7 Pediatric ALL + 4 Healthy Donor BM)",
      theme = theme(plot.title = element_text(face = "bold", size = 12.5, hjust = 0.5))
    )
  ggsave(file.path(OUT_DIR, "Fig5_Ext_GSE154109_Validation.pdf"), fig_val, width = 15.5, height = 4.8, dpi = 300)
  ggsave(file.path(OUT_DIR, "Fig5_Ext_GSE154109_Validation.png"), fig_val, width = 15.5, height = 4.8, dpi = 300, bg = "white")
}

saveRDS(seu, file.path(PROC_DIR, "GSE154109_scored.rds"))
cat("Phase B4 (GSE154109 Validation) COMPLETED!\n")

#!/usr/bin/env Rscript
# ==============================================================================
# Phase B1: Pediatric ETV6-RUNX1 B-ALL Bone Marrow scRNA-seq QC, Harmony
# Integration, and High-Resolution Two-Camp Ecosystem Annotation
# Primary cohort: GSE132509 (4 ETV6-RUNX1 + 3 healthy pediatric BM PBMMC)
# Validation cohort: GSE154109 (7 pediatric ALL + 4 healthy BM, if available)
# ==============================================================================

.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
  library(scales)
})

options(future.globals.maxSize = 24 * 1024^3)
set.seed(2026)

BASE_DIR <- getwd()
RAW_DIR  <- file.path(BASE_DIR, "data/raw")
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseB")
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Helper to extract targeted GSE132509 samples from RAW.tar if needed
prepare_gse132509_dirs <- function() {
  sc_dir <- file.path(RAW_DIR, "scRNA/GSE132509")
  samples <- list(
    "ETV6-RUNX1_1" = "GSM3872434_ETV6-RUNX1_1",
    "ETV6-RUNX1_2" = "GSM3872435_ETV6-RUNX1_2",
    "ETV6-RUNX1_3" = "GSM3872436_ETV6-RUNX1_3",
    "ETV6-RUNX1_4" = "GSM3872437_ETV6-RUNX1_4",
    "PBMMC_1"      = "GSM3872442_PBMMC_1",
    "PBMMC_2"      = "GSM3872443_PBMMC_2",
    "PBMMC_3"      = "GSM3872444_PBMMC_3"
  )

  # Check if already present in scRNA/GSE132509
  all_ready <- all(sapply(names(samples), function(s) {
    d <- file.path(sc_dir, s)
    file.exists(file.path(d, "matrix.mtx.gz")) &&
      file.exists(file.path(d, "barcodes.tsv.gz")) &&
      (file.exists(file.path(d, "genes.tsv.gz")) || file.exists(file.path(d, "features.tsv.gz")))
  }))

  if (!all_ready) {
    tar_path <- file.path(RAW_DIR, "GSE132509_RAW.tar")
    if (!file.exists(tar_path)) stop("Missing GSE132509_RAW.tar and scRNA/GSE132509 files!")
    cat("Extracting GSE132509_RAW.tar...\n")
    tmp_ext <- file.path(RAW_DIR, "GSE132509_tar_extract")
    dir.create(tmp_ext, recursive = TRUE, showWarnings = FALSE)
    untar(tar_path, exdir = tmp_ext)

    for (s in names(samples)) {
      prefix <- samples[[s]]
      sdir <- file.path(sc_dir, s)
      dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
      for (suf in c("barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz")) {
        src <- file.path(tmp_ext, paste0(prefix, ".", suf))
        dst <- file.path(sdir, suf)
        if (file.exists(src) && !file.exists(dst)) file.copy(src, dst)
      }
    }
  }
  return(sc_dir)
}

# Read single 10x sample folder safely (supports genes.tsv.gz and features.tsv.gz)
read_10x_safe <- function(sdir, sample_name) {
  # Seurat Read10X expects genes.tsv (uncompressed) or features.tsv.gz + barcodes.tsv.gz + matrix.mtx.gz
  # In GSE132509, files are barcodes.tsv.gz, genes.tsv.gz, matrix.mtx.gz (2 columns in genes.tsv.gz)
  # Use ReadMtx directly for 100% reliability across v2 and v3 10x formats!
  mtx <- file.path(sdir, "matrix.mtx.gz")
  bc  <- file.path(sdir, "barcodes.tsv.gz")
  feat <- if (file.exists(file.path(sdir, "features.tsv.gz"))) {
    file.path(sdir, "features.tsv.gz")
  } else {
    file.path(sdir, "genes.tsv.gz")
  }
  counts <- ReadMtx(mtx = mtx, cells = bc, features = feat, feature.column = 2)
  # Ensure unique gene names and prefixed cell barcodes
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  return(counts)
}

cat("=== Step 1: Loading GSE132509 (ETV6-RUNX1 x4 + PBMMC x3) ===\n")
sc_dir <- prepare_gse132509_dirs()
sample_names <- c("ETV6-RUNX1_1", "ETV6-RUNX1_2", "ETV6-RUNX1_3", "ETV6-RUNX1_4",
                  "PBMMC_1", "PBMMC_2", "PBMMC_3")

seu_list <- lapply(sample_names, function(s) {
  cat("  Reading", s, "...\n")
  mat <- read_10x_safe(file.path(sc_dir, s), s)
  obj <- CreateSeuratObject(counts = mat, project = s, min.cells = 3, min.features = 200)
  obj$sample_id <- s
  obj$condition <- ifelse(grepl("^ETV6-RUNX1", s), "ETV6-RUNX1", "Healthy_BM")
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj$percent.hb <- PercentageFeatureSet(obj, pattern = "^HB[^(P)]")
  return(obj)
})
names(seu_list) <- sample_names

# Record pre-QC counts
qc_before <- data.frame(
  Sample = sample_names,
  Condition = ifelse(grepl("^ETV6-RUNX1", sample_names), "ETV6-RUNX1", "Healthy_BM"),
  Cells_Raw_ge200 = sapply(seu_list, ncol)
)

# Merge and JoinLayers (Seurat v5)
seu <- merge(seu_list[[1]], y = seu_list[-1])
seu <- JoinLayers(seu)
cat("Merged raw cells (min.features>=200):", ncol(seu), "\n")

# Attach original GSE132509 author annotations (for cross-check)
annot_path <- file.path(RAW_DIR, "GSE132509_cell_annotations.tsv.gz")
if (file.exists(annot_path)) {
  orig_ann <- fread(annot_path)
  # Author cell_id format: ETV6.RUNX1.1_AAACCTGAGACTTTCG (dots instead of hyphens/underscores, no -1 suffix)
  clean_bc <- sub("-1$", "", colnames(seu))
  clean_bc <- gsub("^ETV6-RUNX1_", "ETV6.RUNX1.", clean_bc)
  clean_bc <- gsub("^PBMMC_", "PBMMC.", clean_bc)
  idx <- match(clean_bc, orig_ann$cell_id)
  seu$orig_author_celltype <- ifelse(is.na(idx), "Unmatched", orig_ann$celltype[idx])
  cat("Author annotation matched cells:", sum(!is.na(idx)), "/", ncol(seu), "\n")
}

# Strict QC filter as specified: nFeature_RNA > 200 & < 6000, percent.mt < 15%
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
cat("Post-QC cells:", ncol(seu), "\n")

qc_after <- as.data.frame(table(seu$sample_id))
colnames(qc_after) <- c("Sample", "Cells_PostQC")
qc_summary <- left_join(qc_before, qc_after, by = "Sample") %>%
  mutate(Retained_Pct = round(100 * Cells_PostQC / Cells_Raw_ge200, 2))
print(qc_summary)

# Standard Seurat v5 normalization + Harmony integration
cat("=== Step 2: Normalization, PCA, and Harmony Integration ===\n")
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 40, verbose = FALSE)

seu <- RunHarmony(seu, group.by.vars = "sample_id", reduction.use = "pca",
                  dims.use = 1:30, max_iter = 25, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:30, min.dist = 0.35, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.8, verbose = FALSE)

# ==============================================================================
# Step 3: Two-Tier High-Resolution Ecosystem Annotation
# Camp 1: Leukemic_B_ALL
# Camp 2: Residual Normal BM (HSC_MPP, ERP, GMP_Myeloid, CD4_T, CD8_T, Treg, NK,
#                             Mono_Macro, DC, Normal_B_Plasma)
# ==============================================================================
cat("=== Step 3: Two-Tier Marker-Driven Ecosystem Annotation ===\n")

# Compute clean lineage module scores for cluster-level + cell-level disambiguation
# IMPORTANT: Exclude ambient hemoglobin (HBB/HBA1/HBA2) from ERP classifier so ambient RBC RNA never hijacks Mono/GMP/HSC!
marker_sets <- list(
  B_ALL_Blast = c("DNTT", "VPREB1", "IGLL1", "MME", "CD79A", "CD79B", "PAX5", "EBF1", "RAG1", "RAG2", "SOX4", "CD19"),
  Normal_Mature_B = c("MS4A1", "IGHD", "TCL1A", "BANK1", "CD74", "HLA-DRA", "CD79A", "IGHM"),
  Plasma = c("MZB1", "SDC1", "JCHAIN", "XBP1", "IGHA1", "IGHG1", "PRDM1"),
  HSC_MPP = c("CD34", "AVP", "HLF", "SPINK2", "CRHBP", "PROM1", "HOPX", "MEIS1", "KIT"),
  ERP = c("GATA1", "GYPA", "ALAS2", "KLF1", "TFRC", "AHSP", "CA1", "GYPB", "EPOR", "HBM", "HEMGN"),
  GMP_Myeloid = c("MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CEBPE", "MS4A3", "RETN", "DEFA3"),
  Mono_Macro = c("CD14", "LYZ", "VCAN", "CSF1R", "CD68", "FCGR3A", "C1QA", "C1QB", "CD163", "MRC1", "APOE", "MS4A7", "S100A8", "S100A9", "FCN1"),
  DC = c("FCER1A", "CD1C", "CLEC10A", "LILRA4", "CLEC4C", "IRF8", "PLD4", "TCF4"),
  T_Cell = c("CD3D", "CD3E", "CD3G", "TRAC", "IL7R", "CD2"),
  CD4_T = c("CD4", "IL7R", "CCR7", "LTB", "TCF7", "MAL"),
  Treg = c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "TIGIT", "RTKN2", "BATF"),
  CD8_T = c("CD8A", "CD8B", "GZMK", "CCL5", "CST7", "NKG7"),
  NK = c("GNLY", "NKG7", "KLRD1", "KLRF1", "NCAM1", "PRF1", "GZMB", "TYROBP", "FCGR3A")
)

# Filter to genes present
avail <- rownames(seu)
marker_sets <- lapply(marker_sets, function(g) intersect(g, avail))

# Compute mean log-normalized expression per cluster for transparent, deterministic annotation
expr_mat <- GetAssayData(seu, layer = "data")
clust_ids <- as.character(seu$seurat_clusters)
uniq_cl <- sort(unique(as.integer(clust_ids)))

cl_profile <- do.call(rbind, lapply(uniq_cl, function(cl) {
  cells_cl <- which(clust_ids == as.character(cl))
  cond_frac <- mean(seu$condition[cells_cl] == "ETV6-RUNX1")
  orig_leuk_frac <- if ("orig_author_celltype" %in% colnames(seu@meta.data)) {
    mean(grepl("^ETV6\\.RUNX1", seu$orig_author_celltype[cells_cl]))
  } else NA
  scores <- sapply(marker_sets, function(gs) {
    if (length(gs) == 0) return(0)
    mean(Matrix::colMeans(expr_mat[gs, cells_cl, drop = FALSE]))
  })
  data.frame(
    Cluster = cl,
    N_cells = length(cells_cl),
    Pct_ETV6_Samples = round(100 * cond_frac, 1),
    Pct_Author_Leuk = round(100 * orig_leuk_frac, 1),
    t(round(scores, 3))
  )
}))
print(cl_profile)
fwrite(cl_profile, file.path(OUT_DIR, "PhaseB1_Cluster_Marker_Profiles.csv"))

# Assign coarse compartment per cluster (clean hierarchy immune to ambient HBB)
assign_coarse <- function(row) {
  b_all <- row[["B_ALL_Blast"]]
  mat_b <- row[["Normal_Mature_B"]]
  plas  <- row[["Plasma"]]
  t_sc  <- row[["T_Cell"]]
  nk_sc <- row[["NK"]]
  erp   <- row[["ERP"]]
  gmp   <- row[["GMP_Myeloid"]]
  mono  <- row[["Mono_Macro"]]
  dc    <- row[["DC"]]
  hsc   <- row[["HSC_MPP"]]
  pct_etv <- row[["Pct_ETV6_Samples"]]
  pct_aut <- row[["Pct_Author_Leuk"]]

  # 1. Clear Leukemic B-ALL clusters verified by author leukemic identity + B-ALL blasts
  if (b_all > 0.70 && !is.na(pct_aut) && pct_aut > 55) return("Leukemic_B_ALL")
  # 2. Clear T / NK clusters
  if (t_sc > 0.60 || (nk_sc > 0.75 && b_all < 0.55)) return("T_NK_Compartment")
  # 3. Clear Erythroid clusters (intrinsic GATA1/GYPA/ALAS2/KLF1/TFRC/AHSP > 0.75!)
  if (erp > 0.75 && b_all < 0.75) return("Erythroid_Compartment")
  # 4. Clear HSC/MPP + GMP + Mono/Macro + DC clusters (check BEFORE B_Mixed_Review!)
  if (max(mono, gmp, dc) > 0.45 && b_all < 0.55) return("Myeloid_HSPC_Compartment")
  if (hsc > 0.30 && b_all < 0.55 && (is.na(pct_aut) || pct_aut < 40)) return("Myeloid_HSPC_Compartment")
  # 5. Plasma + pDC mixed cluster (check DC/pDC vs Plasma at cell level inside Myeloid/Plasma handler)
  if (plas > 1.2 && dc > 0.45) return("Plasma_pDC_Review")
  if (plas > 1.2 && b_all < 0.6) return("Normal_B_Plasma")
  # 6. Remaining Leukemic B-ALL vs Normal B cells
  if (b_all > 0.45 && (pct_etv > 65 || (!is.na(pct_aut) && pct_aut > 50))) return("Leukemic_B_ALL")
  if (mat_b > 0.7 || b_all > 0.45) return("B_Mixed_Review")
  sc_vec <- c(T_NK_Compartment = max(t_sc, nk_sc),
              Erythroid_Compartment = erp,
              Myeloid_HSPC_Compartment = max(mono, gmp, dc, hsc),
              Normal_B_Plasma = max(mat_b, plas),
              Leukemic_B_ALL = b_all)
  names(which.max(sc_vec))
}

cl_coarse <- setNames(apply(cl_profile, 1, assign_coarse), as.character(cl_profile$Cluster))
cat("\nCoarse cluster mapping:\n")
print(cl_coarse)
seu$coarse_comp <- unname(cl_coarse[as.character(seu$seurat_clusters)])

# Cell-level guard: cells from Healthy_BM (PBMMC) can NEVER be Leukemic_B_ALL!
# And within ETV6-RUNX1 samples, cells matching author leukemic annotation or high DNTT/VPREB1/MME in B_Mixed are Leukemic_B_ALL
dntt_vpreb <- Matrix::colMeans(expr_mat[intersect(c("DNTT", "VPREB1", "IGLL1", "MME", "RAG1"), avail), , drop = FALSE])
ms4a1_ighd <- Matrix::colMeans(expr_mat[intersect(c("MS4A1", "IGHD", "BANK1", "TCL1A"), avail), , drop = FALSE])
seu$dntt_vpreb_score <- dntt_vpreb
seu$mature_b_score   <- ms4a1_ighd

# Resolve PBMMC cells falsely placed in Leukemic_B_ALL cluster (normal pre-B/pro-B in healthy kids!)
is_pbmmc <- seu$condition == "Healthy_BM"
seu$coarse_comp[is_pbmmc & seu$coarse_comp %in% c("Leukemic_B_ALL", "B_Mixed_Review")] <- "Normal_B_Plasma"

# Resolve B_Mixed_Review inside ETV6-RUNX1 patients
is_etv_mix <- (!is_pbmmc) & (seu$coarse_comp == "B_Mixed_Review")
if (any(is_etv_mix)) {
  leuk_call <- (seu$dntt_vpreb_score[is_etv_mix] > 0.35) |
    (grepl("^ETV6\\.RUNX1", seu$orig_author_celltype[is_etv_mix]))
  seu$coarse_comp[is_etv_mix] <- ifelse(leuk_call, "Leukemic_B_ALL", "Normal_B_Plasma")
}
# Also if a few mature CD20+/IGHD+ normal B cells sit inside Leukemic_B_ALL cluster (DNTT==0 & MS4A1>1 & orig != leuk)
is_norm_b_in_leuk <- (!is_pbmmc) & (seu$coarse_comp == "Leukemic_B_ALL") &
  (seu$dntt_vpreb_score < 0.05) & (seu$mature_b_score > 0.8) &
  (!grepl("^ETV6\\.RUNX1", seu$orig_author_celltype))
seu$coarse_comp[is_norm_b_in_leuk] <- "Normal_B_Plasma"

# Resolve Plasma_pDC_Review at cell level (pDC = LILRA4/CLEC4C/IRF8/PLD4+ vs Plasma = SDC1/IGHG1/IGHA1/MZB1+)
is_pp <- seu$coarse_comp == "Plasma_pDC_Review"
if (any(is_pp)) {
  pdc_sc <- Matrix::colMeans(expr_mat[intersect(c("LILRA4", "CLEC4C", "IL3RA", "PLD4", "TCF4", "IRF8"), avail), is_pp, drop = FALSE])
  ig_sc  <- Matrix::colMeans(expr_mat[intersect(c("SDC1", "IGHA1", "IGHG1", "IGHG2", "IGHG3", "IGKC"), avail), is_pp, drop = FALSE])
  seu$coarse_comp[is_pp] <- ifelse(pdc_sc > 0.6 & pdc_sc >= ig_sc * 0.6, "Myeloid_HSPC_Compartment", "Normal_B_Plasma")
}

# Initialize detailed cell_type
seu$cell_type <- seu$coarse_comp

# --- Tier 2A: High-resolution subclustering of T / NK compartment -> CD4_T, CD8_T, Treg, NK ---
tnk_cells <- colnames(seu)[seu$coarse_comp == "T_NK_Compartment"]
cat("\nSubclustering T/NK compartment (n =", length(tnk_cells), ")...\n")
if (length(tnk_cells) >= 50) {
  sub_tnk <- subset(seu, cells = tnk_cells)
  sub_tnk <- FindVariableFeatures(sub_tnk, nfeatures = 1500, verbose = FALSE)
  sub_tnk <- ScaleData(sub_tnk, verbose = FALSE)
  sub_tnk <- RunPCA(sub_tnk, npcs = 20, verbose = FALSE)
  sub_tnk <- FindNeighbors(sub_tnk, dims = 1:15, verbose = FALSE)
  sub_tnk <- FindClusters(sub_tnk, resolution = 1.2, verbose = FALSE)

  sub_expr <- GetAssayData(sub_tnk, layer = "data")
  cd3_expr  <- Matrix::colMeans(sub_expr[intersect(c("CD3D", "CD3E", "CD3G"), rownames(sub_expr)), , drop = FALSE])
  nk_expr   <- Matrix::colMeans(sub_expr[intersect(c("GNLY", "KLRD1", "KLRF1", "NCAM1", "TYROBP", "FCGR3A", "PRF1", "GZMB"), rownames(sub_expr)), , drop = FALSE])
  cd8_expr  <- Matrix::colMeans(sub_expr[intersect(c("CD8A", "CD8B"), rownames(sub_expr)), , drop = FALSE])
  cd4_expr  <- Matrix::colMeans(sub_expr[intersect(c("CD4", "IL7R", "CCR7", "LTB"), rownames(sub_expr)), , drop = FALSE])
  treg_expr <- Matrix::colMeans(sub_expr[intersect(c("FOXP3", "IL2RA", "IKZF2", "CTLA4", "RTKN2"), rownames(sub_expr)), , drop = FALSE])
  foxp3_raw <- if ("FOXP3" %in% rownames(sub_expr)) as.numeric(sub_expr["FOXP3", ]) else rep(0, ncol(sub_tnk))
  il2ra_raw <- if ("IL2RA" %in% rownames(sub_expr)) as.numeric(sub_expr["IL2RA", ]) else rep(0, ncol(sub_tnk))
  cd8a_raw  <- if ("CD8A"  %in% rownames(sub_expr)) as.numeric(sub_expr["CD8A", ])  else rep(0, ncol(sub_tnk))

  tnk_cl <- as.character(sub_tnk$seurat_clusters)
  cl_map <- sapply(unique(tnk_cl), function(cl) {
    idx <- which(tnk_cl == cl)
    m_cd3 <- mean(cd3_expr[idx]); m_nk <- mean(nk_expr[idx])
    m_cd8 <- mean(cd8_expr[idx]); m_cd4 <- mean(cd4_expr[idx])
    m_trg <- mean(treg_expr[idx])
    if (m_nk > 0.70 && m_cd3 < 0.70) return("NK")
    if (m_trg > 0.35 && m_cd8 < 0.30) return("Treg")
    if (m_cd8 > 0.35 && m_cd8 >= m_cd4 * 0.65) return("CD8_T")
    return("CD4_T")
  })
  names(cl_map) <- unique(tnk_cl)
  tnk_lbl <- unname(cl_map[tnk_cl])

  # Cell-level refinement for Treg and NK (allowing low ambient CD3)
  is_treg_cell <- (tnk_lbl == "CD4_T") & ((foxp3_raw > 0 & cd8a_raw == 0) | (il2ra_raw > 0.5 & treg_expr > 0.40 & cd8a_raw == 0))
  tnk_lbl[is_treg_cell] <- "Treg"
  is_nk_cell <- (nk_expr > 0.70) & (cd8a_raw == 0) & (cd3_expr < 0.35 | nk_expr > cd3_expr + 0.50)
  tnk_lbl[is_nk_cell] <- "NK"

  seu$cell_type[tnk_cells] <- tnk_lbl
  print(table(tnk_lbl))
}

# --- Tier 2B: Erythroid compartment -> ERP (intrinsic erythroid) ---
seu$cell_type[seu$coarse_comp == "Erythroid_Compartment"] <- "ERP"

# --- Tier 2C: High-resolution subclustering of Myeloid + HSPC compartment -> HSC_MPP, GMP_Myeloid, Mono_Macro, DC ---
myel_cells <- colnames(seu)[seu$coarse_comp == "Myeloid_HSPC_Compartment"]
cat("\nSubclustering Myeloid/HSPC/DC compartment (n =", length(myel_cells), ")...\n")
if (length(myel_cells) >= 30) {
  sub_m <- subset(seu, cells = myel_cells)
  sub_m <- FindVariableFeatures(sub_m, nfeatures = 1500, verbose = FALSE)
  sub_m <- ScaleData(sub_m, verbose = FALSE)
  sub_m <- RunPCA(sub_m, npcs = 20, verbose = FALSE)
  sub_m <- FindNeighbors(sub_m, dims = 1:15, verbose = FALSE)
  sub_m <- FindClusters(sub_m, resolution = 1.0, verbose = FALSE)

  m_expr <- GetAssayData(sub_m, layer = "data")
  s_hsc  <- Matrix::colMeans(m_expr[intersect(c("CD34", "AVP", "HLF", "SPINK2", "CRHBP", "PROM1", "HOPX", "MEIS1"), rownames(m_expr)), , drop = FALSE])
  s_gmp  <- Matrix::colMeans(m_expr[intersect(c("MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CEBPE", "MS4A3", "RETN"), rownames(m_expr)), , drop = FALSE])
  s_mono <- Matrix::colMeans(m_expr[intersect(c("CD14", "LYZ", "VCAN", "CSF1R", "CD68", "FCGR3A", "C1QA", "C1QB", "CD163", "MRC1", "APOE", "MS4A7", "S100A8", "S100A9", "FCN1"), rownames(m_expr)), , drop = FALSE])
  s_dc   <- Matrix::colMeans(m_expr[intersect(c("FCER1A", "CD1C", "CLEC10A", "LILRA4", "CLEC4C", "IRF8", "PLD4", "TCF4"), rownames(m_expr)), , drop = FALSE])

  m_cl <- as.character(sub_m$seurat_clusters)
  m_map <- sapply(unique(m_cl), function(cl) {
    idx <- which(m_cl == cl)
    sc <- c(
      HSC_MPP     = mean(s_hsc[idx]) * 1.6,
      GMP_Myeloid = mean(s_gmp[idx]) * 1.25,
      Mono_Macro  = mean(s_mono[idx]),
      DC          = mean(s_dc[idx]) * 1.45
    )
    names(which.max(sc))
  })
  names(m_map) <- unique(m_cl)
  m_lbl <- unname(m_map[m_cl])

  # Cell-level refinement for canonical HSC_MPP, DC, GMP_Myeloid, and Mono_Macro
  cd34_m   <- if ("CD34"   %in% rownames(m_expr)) as.numeric(m_expr["CD34", ])   else rep(0, ncol(sub_m))
  lilra4_m <- if ("LILRA4" %in% rownames(m_expr)) as.numeric(m_expr["LILRA4", ]) else rep(0, ncol(sub_m))
  cd1c_m   <- if ("CD1C"   %in% rownames(m_expr)) as.numeric(m_expr["CD1C", ])   else rep(0, ncol(sub_m))
  fcer1a_m <- if ("FCER1A" %in% rownames(m_expr)) as.numeric(m_expr["FCER1A", ]) else rep(0, ncol(sub_m))
  mpo_el   <- Matrix::colMeans(m_expr[intersect(c("MPO", "ELANE", "AZU1", "PRTN3"), rownames(m_expr)), , drop = FALSE])

  is_hsc_cell <- (cd34_m > 0.4) & (s_hsc > 0.35) & (mpo_el < 0.8) & (s_mono < 0.8)
  m_lbl[is_hsc_cell] <- "HSC_MPP"
  is_dc_cell <- (lilra4_m > 0.4) | ((cd1c_m > 0.5 | fcer1a_m > 0.5) & s_dc > 0.50)
  m_lbl[is_dc_cell] <- "DC"
  is_gmp_cell <- (mpo_el > 0.70) & (!is_dc_cell) & (s_hsc < 0.5)
  m_lbl[is_gmp_cell] <- "GMP_Myeloid"

  seu$cell_type[myel_cells] <- m_lbl
  print(table(m_lbl))
}

# Define two major camps
seu$major_camp <- ifelse(seu$cell_type == "Leukemic_B_ALL", "Leukemic_B_ALL", "Residual_Normal_BM")
cell_levels <- c("Leukemic_B_ALL", "HSC_MPP", "ERP", "GMP_Myeloid",
                 "Mono_Macro", "DC", "CD4_T", "Treg", "CD8_T", "NK", "Normal_B_Plasma")
seu$cell_type <- factor(seu$cell_type, levels = intersect(cell_levels, unique(seu$cell_type)))

cat("\n=== Final Annotated Cell Counts (GSE132509) ===\n")
ct_tab <- table(seu$sample_id, seu$cell_type)
print(ct_tab)

ct_df <- as.data.frame.matrix(ct_tab) %>% rownames_to_column("Sample")
ct_df <- left_join(qc_summary, ct_df, by = "Sample")
fwrite(ct_df, file.path(OUT_DIR, "PhaseB1_QC_and_CellCounts.csv"))

# Save checkpoint Seurat object
saveRDS(seu, file.path(PROC_DIR, "GSE132509_annotated.rds"))
cat("Saved GSE132509_annotated.rds\n")

# ==============================================================================
# Step 4: Publication-Grade Figure 3A (UMAP + Two-Camp + Canonical Marker DotPlot)
# ==============================================================================
cat("=== Step 4: Rendering Fig3A_BM_Ecosystem_UMAP_Markers ===\n")

pal_ct <- c(
  "Leukemic_B_ALL"  = "#C0392B",
  "HSC_MPP"         = "#F39C12",
  "ERP"             = "#E74C3C",
  "GMP_Myeloid"     = "#D35400",
  "Mono_Macro"      = "#16A085",
  "DC"              = "#1ABC9C",
  "CD4_T"           = "#2980B9",
  "Treg"            = "#8E44AD",
  "CD8_T"           = "#1B4F72",
  "NK"              = "#5DADE2",
  "Normal_B_Plasma" = "#7F8C8D"
)
pal_camp <- c("Leukemic_B_ALL" = "#C0392B", "Residual_Normal_BM" = "#2B6CB0")

umap_df <- as.data.frame(Embeddings(seu, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell_type  <- seu$cell_type
umap_df$major_camp <- seu$major_camp
umap_df$condition  <- seu$condition
umap_df$sample_id  <- seu$sample_id

# Compute label centroids cleanly
centroids <- umap_df %>%
  group_by(cell_type) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n = n(), .groups = "drop")

p1 <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = major_camp)) +
  geom_point(size = 0.25, alpha = 0.65) +
  scale_color_manual(values = pal_camp, name = "Major Camp",
                     labels = c("Leukemic_B_ALL" = "Leukemic B-ALL Blasts",
                                "Residual_Normal_BM" = "Residual / Normal BM")) +
  guides(color = guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
  theme_classic(base_size = 11) +
  labs(title = "A. Two-Camp Bone Marrow Architecture (GSE132509)",
       subtitle = sprintf("4 ETV6-RUNX1 + 3 Healthy PBMMC (n = %s QC-passed cells)", format(ncol(seu), big.mark = ","))) +
  theme(plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.2, color = "#4A5568"),
        legend.position = "bottom")

p2 <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.7) +
  ggrepel::geom_label_repel(
    data = centroids, aes(UMAP_1, UMAP_2, label = cell_type),
    inherit.aes = FALSE, size = 3.0, fontface = "bold",
    fill = alpha("white", 0.85), color = "#111111", box.padding = 0.28,
    point.padding = 0.15, max.overlaps = 30, segment.color = "#555555", segment.size = 0.3
  ) +
  scale_color_manual(values = pal_ct, name = "Lineage") +
  guides(color = guide_legend(ncol = 3, override.aes = list(size = 3.0, alpha = 1))) +
  theme_classic(base_size = 11) +
  labs(title = "B. High-Resolution Ecosystem Annotation (11 Populations)",
       subtitle = "Harmony-integrated UMAP across leukemic & residual hematopoietic/immune lineages") +
  theme(plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.2, color = "#4A5568"),
        legend.position = "bottom")

# Canonical marker DotPlot
dot_genes <- intersect(c(
  "DNTT", "VPREB1", "MME", "CD79A",
  "CD34", "SPINK2", "AVP",
  "HBB", "GATA1", "ALAS2",
  "MPO", "ELANE", "AZU1",
  "CD14", "LYZ", "CSF1R", "CD68",
  "FCER1A", "CD1C", "LILRA4",
  "CD3D", "IL7R", "FOXP3", "IL2RA",
  "CD8A", "GZMK", "GNLY", "KLRD1",
  "MS4A1", "MZB1"
), rownames(seu))

Idents(seu) <- "cell_type"
p3 <- DotPlot(seu, features = dot_genes, cols = c("#EDF2F7", "#B2182B"), dot.scale = 5.2) +
  theme_classic(base_size = 10.5) +
  labs(title = "C. Canonical Lineage Marker Validation Across Annotated Bone Marrow Compartments",
       x = NULL, y = NULL) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic", size = 9.2),
    axis.text.y = element_text(face = "bold", size = 9.5),
    legend.position = "right"
  )

fig3a <- (p1 | p2) / p3 + plot_layout(heights = c(1.15, 0.95))
ggsave(file.path(OUT_DIR, "Fig3A_BM_Ecosystem_UMAP_Markers.pdf"), fig3a, width = 15.0, height = 11.5, dpi = 300)
ggsave(file.path(OUT_DIR, "Fig3A_BM_Ecosystem_UMAP_Markers.png"), fig3a, width = 15.0, height = 11.5, dpi = 300, bg = "white")

cat("Phase B1 (GSE132509) COMPLETED!\n")

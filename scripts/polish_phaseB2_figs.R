#!/usr/bin/env Rscript
# Fast re-render of Phase B2 figures with cairo_pdf, zero-height jitter fix, and precise titles
.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(data.table)
  library(ggplot2); library(patchwork); library(scales)
})

BASE_DIR <- getwd()
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseB")

seu      <- readRDS(file.path(PROC_DIR, "GSE132509_scored.rds"))
seu_leuk <- readRDS(file.path(PROC_DIR, "GSE132509_leuk_scored.rds"))
sample_pma    <- fread(file.path(OUT_DIR, "PhaseB2_PMA_Sample_Summary.csv"), data.table = FALSE)
leuk_stats_df <- fread(file.path(OUT_DIR, "PhaseB2_PMA_Clone_Stemness_MHCII_Stats.csv"), data.table = FALSE)
prop_df       <- fread(file.path(OUT_DIR, "PhaseB2_Residual_Hematopoiesis_Props.csv"), data.table = FALSE)

PAL_GRP <- c("Healthy_BM" = "#1F9D8B", "CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
PAL_2   <- c("CM-high" = "#2B6CB0", "PMA-high" = "#D64550")
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, "P < 0.0001", ifelse(p < 1e-3, sprintf("P = %.4f", p), sprintf("P = %.3f", p))))

# Also compute within-patient Spearman correlations (PMA_Score vs CytoTRACE2, Pseudotime, MHC_II_Full, MHC_II_NoDRA)
within_rows <- do.call(rbind, lapply(unique(seu_leuk$sample_id), function(sid) {
  sub <- seu_leuk@meta.data %>% filter(sample_id == sid)
  do.call(rbind, lapply(c("CytoTRACE2_Score", "Pseudotime_Norm", "MHC_II_Full_UCell", "MHC_II_NoDRA_UCell"), function(col) {
    ct <- suppressWarnings(cor.test(sub$PMA_Score, sub[[col]], method = "spearman"))
    data.frame(Sample = sid, N = nrow(sub), Metric = col, Spearman_rho = round(unname(ct$estimate), 4), P_value = ct$p.value)
  }))
}))
fwrite(within_rows, file.path(OUT_DIR, "PhaseB2_WithinPatient_PMA_Correlations.csv"))
print(within_rows)

# --- FIGURE 3B ---
l_df <- cbind(as.data.frame(Embeddings(seu_leuk, "umap")), seu_leuk@meta.data)
colnames(l_df)[1:2] <- c("UMAP_1", "UMAP_2")
l_df$sample_id <- factor(l_df$sample_id, levels = sample_pma$sample_id)
med_pma <- median(l_df$PMA_Score, na.rm = TRUE)
pma_high_samples <- sample_pma$sample_id[sample_pma$Patient_PMA_Group == "PMA-high"]

p3_a <- ggplot(l_df, aes(UMAP_1, UMAP_2, color = PMA_Score)) +
  geom_point(size = 0.3, alpha = 0.75) +
  scale_color_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = med_pma, name = "PMA Score") +
  theme_classic(base_size = 10.5) +
  labs(title = "A. Leukemic 6-CD PMA Score UMAP", subtitle = "UCell(CD33,CD34,IL3RA) - UCell(CD38,CD9,HLA-DRA)") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.5, color = "#4A5568"))

p3_b <- ggplot(l_df, aes(x = sample_id, y = PMA_Score, fill = ifelse(sample_id %in% pma_high_samples, "PMA-high", "CM-high"))) +
  geom_violin(alpha = 0.45, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.9, color = "#1A202C") +
  geom_hline(yintercept = med_pma, linetype = "dashed", color = "#4A5568", linewidth = 0.6) +
  scale_fill_manual(values = PAL_2, name = "Patient State") +
  theme_classic(base_size = 10.5) +
  labs(title = "B. Patient-Level PMA Stratification", x = NULL, y = "6-CD PMA Score") +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.x = element_text(angle = 25, hjust = 1, face = "bold"), legend.position = "top")

r_ct <- leuk_stats_df[leuk_stats_df$Metric == "Stemness", ]
p3_c <- ggplot(l_df, aes(x = Leuk_PMA_State, y = CytoTRACE2_Score, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = "C. Developmental Stemness (CytoTRACE2)",
       subtitle = sprintf("Wilcoxon %s; Spearman r = %+.3f", fmt_p(r_ct$Wilcoxon_P), r_ct$Spearman_rho_vs_PMA),
       x = NULL, y = "CytoTRACE2 Potency Score") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

p3_d <- ggplot(l_df, aes(UMAP_1, UMAP_2, color = Pseudotime_Norm)) +
  geom_point(size = 0.3, alpha = 0.78) +
  scale_color_viridis_c(option = "magma", direction = -1, name = "Pseudotime", na.value = "grey85") +
  theme_classic(base_size = 10.5) +
  labs(title = "D. Progenitor Trajectory (Monocle3)",
       subtitle = "Rooted at highest-potency CytoTRACE2 progenitor vertex") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.5, color = "#4A5568"))

r_pt <- leuk_stats_df[leuk_stats_df$Metric == "Trajectory_Pseudotime", ]
p3_e <- ggplot(l_df, aes(x = Leuk_PMA_State, y = Pseudotime_Norm, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = "E. Monocle3 Trajectory Pseudotime",
       subtitle = sprintf("Wilcoxon %s; Spearman r = %+.3f", fmt_p(r_pt$Wilcoxon_P), r_pt$Spearman_rho_vs_PMA),
       x = NULL, y = "Normalized Pseudotime") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

r_mhc <- leuk_stats_df[leuk_stats_df$Metric == "MHC_II_NoDRA_UCell", ]
p3_f <- ggplot(l_df, aes(x = Leuk_PMA_State, y = MHC_II_NoDRA_UCell, fill = Leuk_PMA_State)) +
  geom_violin(alpha = 0.40, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.92, color = "#1A202C") +
  scale_fill_manual(values = PAL_2) +
  theme_classic(base_size = 10.5) +
  labs(title = "F. MHC-II Antigen Presentation (Excl. HLA-DRA)",
       subtitle = sprintf("Wilcoxon %s; Spearman r = %+.3f", fmt_p(r_mhc$Wilcoxon_P), r_mhc$Spearman_rho_vs_PMA),
       x = NULL, y = "MHC-II Module UCell Score") +
  theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8.8, color = "#2D3748"), legend.position = "none")

fig3b <- (p3_a | p3_b | p3_c) / (p3_d | p3_e | p3_f) +
  plot_annotation(
    title = "6-CD PMA Functional Stratification, CytoTRACE2 Developmental Stemness & Trajectory in ETV6-RUNX1 B-ALL",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig3B_PMA_Stemness_Trajectory_MHCII.pdf"), fig3b, width = 15.5, height = 9.5, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig3B_PMA_Stemness_Trajectory_MHCII.png"), fig3b, width = 15.5, height = 9.5, dpi = 300, bg = "white")

# --- FIGURE 4AB (zero-height jitter fix!) ---
meta <- seu@meta.data
hspc_sub <- meta %>% filter(cell_type %in% c("HSC_MPP", "ERP", "GMP_Myeloid"))
prop_df$Patient_Group <- factor(prop_df$Patient_Group, levels = c("Healthy_BM", "CM-high", "PMA-high"))
hspc_props <- prop_df %>% filter(cell_type %in% c("HSC_MPP", "ERP", "GMP_Myeloid"))

p4_a <- ggplot(hspc_props, aes(x = Patient_Group, y = Pct_of_Total_BM, fill = Patient_Group)) +
  stat_summary(fun = mean, geom = "bar", width = 0.58, alpha = 0.72, color = "#1A202C", linewidth = 0.5) +
  geom_point(size = 2.8, position = position_jitter(width = 0.10, height = 0), shape = 21, color = "white", stroke = 0.6) +
  facet_wrap(~cell_type, scales = "free_y") +
  scale_fill_manual(values = PAL_GRP) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  theme_classic(base_size = 10.5) +
  labs(title = "A. Residual Normal Hematopoietic Lineages (% of Total Bone Marrow)",
       x = NULL, y = "Proportion of Total BM Cells (%)") +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        strip.text = element_text(face = "bold", size = 10),
        strip.background = element_rect(fill = "#EDF2F7", color = NA),
        axis.text.x = element_text(angle = 20, hjust = 1, face = "bold"), legend.position = "none")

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
    labs(title = title_txt, subtitle = sprintf("PMA vs CM: %s | KW %s", fmt_p(p_pc), fmt_p(kw)), x = NULL, y = ylab_txt) +
    theme(plot.title = element_text(face = "bold", size = 10.8),
          plot.subtitle = element_text(size = 8.4, color = "#2D3748"),
          axis.text.x = element_text(angle = 18, hjust = 1, face = "bold"), legend.position = "none")
}

p4_b <- make_3grp_violin(hspc_sub, "Apoptosis_UCell", "B. Residual HSPC/Ery/Myel Apoptosis", "Apoptosis UCell Score")
p4_c <- make_3grp_violin(hspc_sub, "Inflam_Stress_UCell", "C. Residual HSPC/Ery/Myel Inflammatory Stress", "Inflammatory Stress UCell")
p4_d <- make_3grp_violin(hspc_sub, "CellCycle_Arrest_UCell", "D. Residual HSPC/Ery/Myel Cell-Cycle Arrest", "Cell-Cycle Arrest UCell")

fig4ab <- p4_a / (p4_b | p4_c | p4_d) + plot_layout(heights = c(0.95, 1.05)) +
  plot_annotation(
    title = "Residual Normal Hematopoiesis Depletion and Functional Stress Across Healthy, CM-high & PMA-high Marrow",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig4AB_Residual_Hematopoiesis_Remodeling.pdf"), fig4ab, width = 14.5, height = 9.5, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig4AB_Residual_Hematopoiesis_Remodeling.png"), fig4ab, width = 14.5, height = 9.5, dpi = 300, bg = "white")

# --- FIGURE 5AB (clean wrapped y-axis labels) ---
p5_a <- make_3grp_violin(meta %>% filter(cell_type == "CD8_T"), "CD8_Exhaustion_UCell",
                         "A. Bone Marrow CD8+ T-Cell Exhaustion", "CD8 Exhaustion UCell\n(PDCD1/HAVCR2/TIGIT/LAG3/TOX)")
p5_b <- make_3grp_violin(meta %>% filter(cell_type == "NK"), "NK_Cytotoxicity_UCell",
                         "B. Bone Marrow NK-Cell Cytotoxicity", "NK Cytotoxicity UCell\n(GZMB/PRF1/NKG7/KLRD1)")
p5_c <- make_3grp_violin(meta %>% filter(cell_type == "Mono_Macro"), "M2_Polarization_UCell",
                         "C. Bone Marrow M2 Macrophage Polarization", "M2 Polarization UCell\n(CD163/MRC1/APOE/TREM2)")

imm_genes <- intersect(c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "TOX",
                         "GZMB", "PRF1", "NKG7", "KLRD1",
                         "CD163", "MRC1", "APOE", "TREM2"), rownames(seu))
seu_imm <- subset(seu, subset = cell_type %in% c("CD8_T", "NK", "Mono_Macro"))
seu_imm$Cell_State_Group <- paste0(seu_imm$cell_type, " | ", seu_imm$Patient_Group)
lvl_imm <- unlist(lapply(c("CD8_T", "NK", "Mono_Macro"), function(ct) paste0(ct, " | ", c("Healthy_BM", "CM-high", "PMA-high"))))
seu_imm$Cell_State_Group <- factor(seu_imm$Cell_State_Group, levels = intersect(lvl_imm, unique(seu_imm$Cell_State_Group)))
Idents(seu_imm) <- "Cell_State_Group"

p5_d <- DotPlot(seu_imm, features = imm_genes, cols = c("#EDF2F7", "#B2182B"), dot.scale = 5.5) +
  theme_classic(base_size = 10.5) +
  labs(title = "D. Canonical Immune Exhaustion, Cytotoxicity & M2 Polarization Markers by Marrow Ecological State", x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        axis.text.x = element_text(angle = 40, hjust = 1, face = "italic", size = 9.5),
        axis.text.y = element_text(face = "bold", size = 9.2))

fig5ab <- (p5_a | p5_b | p5_c) / p5_d + plot_layout(heights = c(1.0, 1.05)) +
  plot_annotation(
    title = "Immune Microenvironment Remodeling: CD8+ T Exhaustion, NK Dysfunction & M2 Macrophage Polarization",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig5AB_Immune_Microenvironment_Exhaustion_M2.pdf"), fig5ab, width = 14.8, height = 10.0, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig5AB_Immune_Microenvironment_Exhaustion_M2.png"), fig5ab, width = 14.8, height = 10.0, dpi = 300, bg = "white")
cat("Phase B2 polished figures saved!\n")

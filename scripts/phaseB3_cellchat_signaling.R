#!/usr/bin/env Rscript
# ==============================================================================
# Phase B3: Comparative CellChat Signaling Analysis (PMA-high vs CM-high)
# Focus: Leukemic B-ALL -> Residual Hematopoietic Progenitors (HSC/ERP/GMP)
#        & Leukemic B-ALL -> Immune Niche (CD4 T, CD8 T, Treg, NK, Mono/Macro, DC)
# Priority Axes: MIF, LGALS9 (GALECTIN), TGFB (TGFb), MHC-II, CXCL, IL3
# ==============================================================================

.libPaths(c("C:/R_libs_etv6", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
})

options(stringsAsFactors = FALSE, future.globals.maxSize = 24 * 1024^3)
set.seed(2026)

BASE_DIR <- getwd()
PROC_DIR <- file.path(BASE_DIR, "data/processed")
OUT_DIR  <- file.path(BASE_DIR, "results/PhaseB")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Step 1: Loading scored GSE132509 Seurat object ===\n")
seu <- readRDS(file.path(PROC_DIR, "GSE132509_scored.rds"))

# Focus on ETV6-RUNX1 patients (PMA-high vs CM-high) and drop unused Healthy_BM factor level!
seu_etv <- subset(seu, subset = Patient_Group %in% c("CM-high", "PMA-high"))
seu_etv$Patient_Group <- droplevels(seu_etv$Patient_Group)
cat("Cell counts by Patient_Group x cell_type:\n")
tab_grp <- table(seu_etv$Patient_Group, seu_etv$cell_type)
print(tab_grp)

# Keep all cell types present in BOTH ETV6-RUNX1 groups with >= 4 cells (captures HSC_MPP, ERP, Mono_Macro, DC, CD4_T, Treg, CD8_T, NK!)
shared_cts <- colnames(tab_grp)[apply(tab_grp, 2, function(col) all(col >= 4))]
shared_cts <- c("Leukemic_B_ALL", setdiff(shared_cts, "Leukemic_B_ALL"))
cat("Shared cell types for comparative CellChat (>=4 cells/group):\n")
print(shared_cts)

seu_cc <- subset(seu_etv, subset = cell_type %in% shared_cts)
seu_cc$cc_label <- factor(as.character(seu_cc$cell_type), levels = shared_cts)

build_cellchat <- function(seu_sub, group_name) {
  cat("\n--- Building CellChat for", group_name, "(n =", ncol(seu_sub), ") ---\n")
  data_in <- GetAssayData(seu_sub, assay = "RNA", layer = "data")
  meta_in <- data.frame(
    labels  = as.character(seu_sub$cc_label),
    samples = factor(as.character(seu_sub$sample_id)),
    row.names = colnames(seu_sub)
  )
  cc <- createCellChat(object = data_in, meta = meta_in, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", raw.use = TRUE, population.size = FALSE)
  cc <- filterCommunication(cc, min.cells = 3)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  return(cc)
}

cc_cm  <- build_cellchat(subset(seu_cc, subset = Patient_Group == "CM-high"), "CM-high")
cc_pma <- build_cellchat(subset(seu_cc, subset = Patient_Group == "PMA-high"), "PMA-high")

saveRDS(cc_cm,  file.path(PROC_DIR, "CellChat_GSE132509_CM_high.rds"))
saveRDS(cc_pma, file.path(PROC_DIR, "CellChat_GSE132509_PMA_high.rds"))

object.list <- list(CM_high = cc_cm, PMA_high = cc_pma)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
saveRDS(cellchat, file.path(PROC_DIR, "CellChat_GSE132509_Merged.rds"))

# ==============================================================================
# Step 2: Export Complete Quantitative Signaling Tables (Pathway & L-R Pairs)
# ==============================================================================
cat("=== Step 2: Exporting CellChat Quantitative Tables ===\n")

# Extract all inferred L-R communications from both conditions
df_cm  <- subsetCommunication(cc_cm)  %>% mutate(Condition = "CM_high")
df_pma <- subsetCommunication(cc_pma) %>% mutate(Condition = "PMA_high")
df_all <- bind_rows(df_cm, df_pma)

# Summarize pathway-level flux comparison
path_sum <- df_all %>%
  group_by(pathway_name, Condition) %>%
  summarise(Total_Prob = sum(prob, na.rm = TRUE), N_Pairs = n(), .groups = "drop") %>%
  pivot_wider(names_from = Condition, values_from = c(Total_Prob, N_Pairs), values_fill = 0) %>%
  mutate(
    Log2FC_PMA_vs_CM = log2((Total_Prob_PMA_high + 1e-5) / (Total_Prob_CM_high + 1e-5)),
    Delta_Prob = Total_Prob_PMA_high - Total_Prob_CM_high
  ) %>%
  arrange(desc(abs(Delta_Prob)))
fwrite(path_sum, file.path(OUT_DIR, "PhaseB3_CellChat_Pathway_Flux_Diff.csv"))

# Extract Leukemic_B_ALL outgoing/incoming along the 6 priority axes
priority_pathways <- c("MIF", "GALECTIN", "TGFb", "MHC-II", "CXCL", "IL3")
df_6axes <- df_all %>%
  filter(pathway_name %in% priority_pathways | grepl("MIF|LGALS9|TGFB|HLA-D|CXCL|IL3", interaction_name, ignore.case = TRUE)) %>%
  arrange(pathway_name, source, target, Condition)
fwrite(df_6axes, file.path(OUT_DIR, "PhaseB3_CellChat_LR_6Axes_Pairs.csv"))
cat("Priority 6-axis L-R pairs inferred:", nrow(df_6axes), "\n")
print(table(df_6axes$pathway_name, df_6axes$Condition))

# Direct expression summary for all 6 axes (including IL3/IL3RA, MIF/CD74/CXCR4, LGALS9/HAVCR2/CD44, TGFB1/TGFBR1/2, HLA-DRA/CD4, CXCL12/CXCR4)
axis_genes <- intersect(c(
  "MIF", "CD74", "CXCR4", "CD44",
  "LGALS9", "HAVCR2", "P4HB",
  "TGFB1", "TGFBR1", "TGFBR2",
  "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD4",
  "CXCL12", "CXCL8", "CXCR2", "CXCR4",
  "IL3", "IL3RA", "CSF2RB"
), rownames(seu_cc))

expr_cc <- GetAssayData(seu_cc, layer = "data")
lr_expr_df <- do.call(rbind, lapply(unique(seu_cc$Patient_Group), function(grp) {
  do.call(rbind, lapply(shared_cts, function(ct) {
    cells <- which(seu_cc$Patient_Group == grp & seu_cc$cc_label == ct)
    if (length(cells) == 0) return(NULL)
    data.frame(
      Condition = as.character(grp),
      CellType = ct,
      Gene = axis_genes,
      Mean_Expr = as.numeric(Matrix::rowMeans(expr_cc[axis_genes, cells, drop = FALSE])),
      Pct_Expr = as.numeric(100 * Matrix::rowMeans(expr_cc[axis_genes, cells, drop = FALSE] > 0))
    )
  }))
}))
fwrite(lr_expr_df, file.path(OUT_DIR, "PhaseB3_6Axes_Direct_LR_Expression.csv"))

# ==============================================================================
# Step 3: Publication-Grade Figures (Fig4C: Leuk -> HSPC; Fig5C: Leuk -> Immune & 6 Axes)
# ==============================================================================
cat("=== Step 3: Rendering Fig4C & Fig5C ===\n")

hspc_targets   <- intersect(c("HSC_MPP", "ERP", "GMP_Myeloid"), shared_cts)
immune_targets <- intersect(c("CD4_T", "CD8_T", "Treg", "NK", "Mono_Macro", "DC"), shared_cts)
PAL_COND <- c("CM_high" = "#2B6CB0", "PMA_high" = "#D64550")

# Helper for clean custom ggplot2 comparative bubble plot (prevents overlapping labels!)
plot_lr_bubble <- function(df_sub, title_txt, subtitle_txt) {
  if (nrow(df_sub) == 0) {
    return(ggplot() + theme_void() + labs(title = title_txt, subtitle = "No significant interactions passed filter"))
  }
  df_plot <- df_sub %>%
    mutate(
      Pair_Target = paste0(target, " (", ifelse(Condition == "PMA_high", "PMA", "CM"), ")"),
      negLogP = pmin(-log10(pval + 1e-4), 3.5),
      Interaction_Label = paste0("[", pathway_name, "] ", interaction_name_2)
    )
  # Order targets cleanly (CM next to PMA for each target cell type)
  t_ord <- unlist(lapply(unique(df_sub$target), function(t) c(paste0(t, " (CM)"), paste0(t, " (PMA)"))))
  df_plot$Pair_Target <- factor(df_plot$Pair_Target, levels = intersect(t_ord, unique(df_plot$Pair_Target)))

  # Keep top 28 most informative L-R pairs if huge
  top_int <- df_plot %>%
    group_by(Interaction_Label) %>%
    summarise(mx = max(prob), .groups = "drop") %>%
    arrange(desc(mx)) %>%
    slice_head(n = 28) %>%
    pull(Interaction_Label)
  df_plot <- df_plot %>% filter(Interaction_Label %in% top_int)

  ggplot(df_plot, aes(x = Pair_Target, y = reorder(Interaction_Label, prob), size = negLogP, color = prob)) +
    geom_point(alpha = 0.92) +
    scale_color_viridis_c(option = "inferno", direction = -1, name = "Comm. Prob") +
    scale_size_continuous(range = c(2.4, 6.2), name = "-log10(P)") +
    theme_bw(base_size = 10) +
    labs(title = title_txt, subtitle = subtitle_txt, x = NULL, y = NULL) +
    theme(
      plot.title = element_text(face = "bold", size = 11.2),
      plot.subtitle = element_text(size = 8.6, color = "#4A5568"),
      axis.text.x = element_text(angle = 38, hjust = 1, face = "bold", size = 9.0),
      axis.text.y = element_text(size = 8.4),
      panel.grid.major = element_line(color = "#EDF2F7"),
      panel.border = element_rect(color = "#4A5568", linewidth = 0.7)
    )
}

# --- FIGURE 4C: Overall Information Flow + Leukemic -> Residual HSPC Signaling ---
p_flow <- rankNet(cellchat, mode = "comparison", stacked = TRUE, do.stat = TRUE,
                  color.use = c("#2B6CB0", "#D64550")) +
  labs(title = "A. Global Signaling Information Flow (PMA-high vs CM-high)") +
  theme(plot.title = element_text(face = "bold", size = 11.2), axis.text.y = element_text(size = 8.2))

df_leuk_hspc <- df_all %>% filter(source == "Leukemic_B_ALL", target %in% hspc_targets)
p_hspc_bub <- plot_lr_bubble(
  df_leuk_hspc,
  "B. Leukemic B-ALL -> Residual HSPC/Ery/Myeloid Signaling",
  "Comparative ligand-receptor communication probability (CM-high vs PMA-high)"
)

# Differential interaction strength heatmap (PMA_high - CM_high)
w_cm  <- cc_cm@net$weight[shared_cts, shared_cts]
w_pma <- cc_pma@net$weight[shared_cts, shared_cts]
w_diff <- w_pma - w_cm
diff_long <- as.data.frame(as.table(w_diff))
colnames(diff_long) <- c("Sender", "Receiver", "Delta_Weight")

p_diff_hm <- ggplot(diff_long, aes(x = Receiver, y = Sender, fill = Delta_Weight)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(abs(Delta_Weight) >= 0.01, sprintf("%+.2f", Delta_Weight), "")), size = 2.6, fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, name = "Δ Weight\n(PMA − CM)") +
  theme_classic(base_size = 10) +
  labs(title = "C. Differential Signaling Flux Matrix (PMA-high minus CM-high)", x = "Receiver Compartment", y = "Sender Compartment") +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        axis.text.x = element_text(angle = 38, hjust = 1, face = "bold", size = 8.8),
        axis.text.y = element_text(face = "bold", size = 8.8))

fig4c <- (p_flow | p_diff_hm) / p_hspc_bub +
  plot_layout(heights = c(1.05, 1.05)) +
  plot_annotation(
    title = "Differential Leukemic-to-Hematopoietic Niche Signaling Between PMA-high and CM-high B-ALL (CellChat)",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig4C_CellChat_Leuk_to_HSPC.pdf"), fig4c, width = 15.5, height = 11.5, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig4C_CellChat_Leuk_to_HSPC.png"), fig4c, width = 15.5, height = 11.5, dpi = 300, bg = "white")

# --- FIGURE 5C: Leukemic -> Immune Niche Focused on the 6 Priority Axes + Circle Networks ---
df_leuk_imm_6 <- df_all %>%
  filter(
    (source == "Leukemic_B_ALL" & target %in% immune_targets) |
      (target == "Leukemic_B_ALL" & source %in% immune_targets),
    pathway_name %in% priority_pathways
  )

# If sparse on exact 6 pathways, include top Leuk -> Immune pairs alongside all 6-axis hits
df_leuk_imm_out <- df_all %>%
  filter(source == "Leukemic_B_ALL", target %in% immune_targets) %>%
  mutate(Is_Priority = pathway_name %in% priority_pathways)

p5c_a <- plot_lr_bubble(
  if (sum(df_leuk_imm_out$Is_Priority) >= 6) df_leuk_imm_out %>% filter(Is_Priority) else df_leuk_imm_out,
  "A. Leukemic B-ALL -> Immune Niche: Priority 6-Axis L-R Flux (MIF, GALECTIN/LGALS9, TGFb, MHC-II, CXCL, IL3)",
  "Comparison of PMA-high vs CM-high outgoing leukemic signals to T, Treg, NK, Macrophage & DC"
)

# Panel B: Priority 6-Axis Pathway Total Flux Barplot (PMA-high vs CM-high)
p6_df <- path_sum %>%
  filter(pathway_name %in% priority_pathways) %>%
  select(pathway_name, Total_Prob_CM_high, Total_Prob_PMA_high) %>%
  pivot_longer(-pathway_name, names_to = "Condition", values_to = "Flux") %>%
  mutate(Condition = ifelse(Condition == "Total_Prob_PMA_high", "PMA-high", "CM-high"))

# Ensure all 6 priority axes appear even if flux = 0 (e.g., sparse IL3 ligand in droplet scRNA)
missing_p6 <- setdiff(priority_pathways, unique(p6_df$pathway_name))
if (length(missing_p6) > 0) {
  p6_df <- bind_rows(p6_df, expand.grid(pathway_name = missing_p6, Condition = c("CM-high", "PMA-high"), Flux = 0))
}
p6_df$pathway_name <- factor(p6_df$pathway_name, levels = priority_pathways)

p5c_b <- ggplot(p6_df, aes(x = pathway_name, y = Flux, fill = Condition)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "#1A202C", linewidth = 0.4) +
  scale_fill_manual(values = c("CM-high" = "#2B6CB0", "PMA-high" = "#D64550")) +
  theme_classic(base_size = 10.5) +
  labs(title = "B. Total Pathway Signaling Flux Across Priority 6 Axes",
       subtitle = "Sum of CellChat communication probabilities across BM ecosystem",
       x = "Signaling Pathway", y = "Total Information Flux (Prob)") +
  theme(plot.title = element_text(face = "bold", size = 11.2),
        plot.subtitle = element_text(size = 8.5, color = "#4A5568"),
        axis.text.x = element_text(face = "bold", size = 9.5),
        legend.position = "top")

# Panel C: Direct L-R Expression Profile across Leukemic_B_ALL & Target Niches (verifies IL3RA/CD123, MIF, LGALS9, TGFB1, HLA-DRA, CXCR4)
lr_sub <- lr_expr_df %>%
  filter(CellType %in% c("Leukemic_B_ALL", "HSC_MPP", "CD8_T", "NK", "Mono_Macro")) %>%
  mutate(RowLbl = paste0(CellType, " | ", Condition))
row_ord <- unlist(lapply(c("Leukemic_B_ALL", "HSC_MPP", "CD8_T", "NK", "Mono_Macro"),
                         function(ct) paste0(ct, " | ", c("CM-high", "PMA-high"))))
lr_sub$RowLbl <- factor(lr_sub$RowLbl, levels = intersect(row_ord, unique(lr_sub$RowLbl)))

p5c_c <- ggplot(lr_sub, aes(x = Gene, y = RowLbl, size = Pct_Expr, color = Mean_Expr)) +
  geom_point(alpha = 0.92) +
  scale_color_gradient(low = "#EDF2F7", high = "#B2182B", name = "Mean LogExpr") +
  scale_size_continuous(range = c(0.8, 5.5), name = "% Expressing") +
  theme_bw(base_size = 9.8) +
  labs(title = "C. Direct Expression of Priority 6-Axis Ligands & Receptors (Including IL3/IL3RA)",
       x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11.0),
        axis.text.x = element_text(angle = 40, hjust = 1, face = "italic", size = 8.8),
        axis.text.y = element_text(face = "bold", size = 8.5),
        panel.grid.major = element_line(color = "#F1F5F9"))

fig5c <- p5c_a / (p5c_b | p5c_c) +
  plot_layout(heights = c(1.1, 1.0)) +
  plot_annotation(
    title = "Immune-Modulatory Cell-Cell Communication in PMA-high vs CM-high ETV6-RUNX1 Bone Marrow",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8, hjust = 0.5))
  )
ggsave(file.path(OUT_DIR, "Fig5C_CellChat_Leuk_to_Immune_6Axes.pdf"), fig5c, width = 16.0, height = 11.5, dpi = 300, device = cairo_pdf)
ggsave(file.path(OUT_DIR, "Fig5C_CellChat_Leuk_to_Immune_6Axes.png"), fig5c, width = 16.0, height = 11.5, dpi = 300, bg = "white")

# Also export dedicated CellChat Differential Circle Network figure for active priority pathways
active_p6 <- intersect(priority_pathways, union(cc_cm@netP$pathways, cc_pma@netP$pathways))
cat("Active priority pathways for network plots:", paste(active_p6, collapse = ", "), "\n")

render_circle_networks <- function(out_file, is_pdf = TRUE) {
  if (is_pdf) {
    pdf(out_file, width = 13.5, height = 9.0)
  } else {
    png(out_file, width = 13.5, height = 9.0, units = "in", res = 300)
  }
  par(mfrow = c(2, 3), xpd = TRUE, mar = c(1, 1, 3, 1))
  # Panel 1: Global differential interaction weight circle plot (red = stronger in PMA-high, blue = stronger in CM-high)
  netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight",
                            title.name = "Global Diff. Flux (Red=PMA-high, Blue=CM-high)")
  # Up to 5 active priority pathway networks in PMA-high (or CM-high if absent in PMA-high)
  for (pw in head(active_p6, 5)) {
    if (pw %in% cc_pma@netP$pathways) {
      netVisual_aggregate(cc_pma, signaling = pw, layout = "circle",
                          signaling.name = paste0(pw, " Signaling (PMA-high)"))
    } else if (pw %in% cc_cm@netP$pathways) {
      netVisual_aggregate(cc_cm, signaling = pw, layout = "circle",
                          signaling.name = paste0(pw, " Signaling (CM-high)"))
    }
  }
  dev.off()
}
tryCatch({
  render_circle_networks(file.path(OUT_DIR, "Fig5C_Ext_CellChat_Pathway_Networks.pdf"), TRUE)
  render_circle_networks(file.path(OUT_DIR, "Fig5C_Ext_CellChat_Pathway_Networks.png"), FALSE)
}, error = function(e) cat("[WARN] Circle network rendering:", conditionMessage(e), "\n"))

cat("Phase B3 (CellChat) COMPLETED!\n")

# Install R bioinformatics stack for ETV6-RUNX1 B-ALL multi-omics pipeline
# Uses Tsinghua TUNA mirrors + Windows binaries + Rtools45 for GitHub packages

options(
  repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
  BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor",
  timeout = 600,
  Ncpus = 8,
  download.file.method = "libcurl"
)

# Ensure Rtools45 is on PATH
rtools_paths <- c(
  "C:/rtools45/x86_64-w64-mingw32.static.posix/bin",
  "C:/rtools45/usr/bin"
)
Sys.setenv(PATH = paste(c(rtools_paths, Sys.getenv("PATH")), collapse = ";"))

# Use clean ASCII R library path to avoid Windows non-ASCII compilation issues
lib_dir <- "C:/R_libs_etv6"
if (!dir.exists(lib_dir)) dir.create(lib_dir, recursive = TRUE)
.libPaths(c(lib_dir, .libPaths()))

cat("=== Library paths ===\n")
print(.libPaths())

install_cran <- function(pkgs) {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(missing) > 0) {
    cat(sprintf("\n--- Installing %d CRAN packages ---\n", length(missing)))
    install.packages(missing, lib = lib_dir, Ncpus = 8, dependencies = TRUE)
  }
}

install_bioc <- function(pkgs) {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(missing) > 0) {
    cat(sprintf("\n--- Installing %d Bioconductor packages ---\n", length(missing)))
    BiocManager::install(missing, lib = lib_dir, update = FALSE, ask = FALSE, Ncpus = 8)
  }
}

# 1. Core CRAN packages
cran_pkgs <- c(
  "BiocManager", "remotes", "pak",
  "Seurat", "SeuratObject", "harmony",
  "Matrix", "data.table", "dplyr", "tidyr", "tibble", "stringr", "purrr",
  "ggplot2", "patchwork", "cowplot", "ggrepel", "ggpubr", "ggalluvial",
  "pheatmap", "RColorBrewer", "viridis", "circlize", "igraph", "NMF",
  "survival", "survminer", "readxl", "openxlsx",
  "future", "future.apply", "pbapply", "doParallel", "snowfall", "gplots",
  "HiClimR", "svglite", "ridge", "car", "glmnet", "msigdbr",
  "R.utils", "jsonlite", "scales", "gridExtra", "ggbeeswarm", "ggrastr",
  "oncoPredict"
)
install_cran(cran_pkgs)

# 2. Core Bioconductor packages
bioc_pkgs <- c(
  "UCell", "ComplexHeatmap", "BiocGenerics", "BiocParallel",
  "SingleCellExperiment", "SummarizedExperiment", "Biobase",
  "limma", "GSVA", "GSEABase", "scran", "scuttle",
  "BiocNeighbors", "BiocSingular", "DelayedArray", "DelayedMatrixStats",
  "S4Vectors", "IRanges", "GenomicRanges", "batchelor",
  "SingleR", "celldex", "org.Hs.eg.db", "AnnotationDbi",
  "clusterProfiler", "fgsea", "AUCell", "sva", "genefilter",
  "slingshot", "tradeSeq", "glmGamPoi", "GEOquery"
)
install_bioc(bioc_pkgs)

# 3. GitHub specialized packages
gh_install <- function(repo, pkg, subdir = NULL) {
  if (pkg %in% rownames(installed.packages())) {
    cat(sprintf("[OK] %s already installed.\n", pkg))
    return(invisible(TRUE))
  }
  cat(sprintf("\n--- Installing GitHub %s (%s) ---\n", pkg, repo))
  tryCatch({
    if (is.null(subdir)) {
      remotes::install_github(repo, lib = lib_dir, upgrade = "never", dependencies = TRUE, quiet = FALSE)
    } else {
      remotes::install_github(repo, subdir = subdir, lib = lib_dir, upgrade = "never", dependencies = TRUE, quiet = FALSE)
    }
    cat(sprintf("[SUCCESS] Installed %s\n", pkg))
  }, error = function(e) {
    cat(sprintf("[WARN] Failed to install %s: %s\n", pkg, conditionMessage(e)))
  })
}

gh_install("immunogenomics/presto", "presto")
gh_install("digitalcytometry/cytotrace2", "CytoTRACE2", subdir = "cytotrace2_r")
gh_install("jinworks/CellChat", "CellChat")
gh_install("Danko-Lab/BayesPrism", "BayesPrism", subdir = "BayesPrism")
gh_install("cole-trapnell-lab/leidenbase", "leidenbase")
gh_install("cole-trapnell-lab/monocle3", "monocle3")
gh_install("satijalab/seurat-wrappers", "SeuratWrappers")

# 4. Final audit
check_pkgs <- c(
  "Seurat", "harmony", "UCell", "CytoTRACE2", "monocle3", "slingshot",
  "CellChat", "BayesPrism", "GSVA", "ComplexHeatmap", "oncoPredict",
  "survival", "survminer", "limma", "presto", "fgsea", "msigdbr", "SingleR"
)
cat("\n=== FINAL R PACKAGE AUDIT ===\n")
inst <- rownames(installed.packages())
for (p in check_pkgs) {
  status <- if (p %in% inst) paste0("INSTALLED (", as.character(packageVersion(p)), ")") else "MISSING"
  cat(sprintf("  %-18s : %s\n", p, status))
}
cat("R_PACKAGE_SETUP_COMPLETE\n")

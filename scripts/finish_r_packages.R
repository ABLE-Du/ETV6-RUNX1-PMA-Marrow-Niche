# Surgical completion of R packages + binary curl + hgu133plus2.db + GitHub bio packages
options(
  repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
  BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor",
  timeout = 900,
  Ncpus = 8
)

Sys.setenv(PATH = paste(c(
  "C:/rtools45/x86_64-w64-mingw32.static.posix/bin",
  "C:/rtools45/usr/bin",
  Sys.getenv("PATH")
), collapse = ";"))

lib_dir <- "C:/R_libs_etv6"
.libPaths(c(lib_dir, .libPaths()))

# 1. Install binary curl (so it doesn't try to compile from source) + hgu133plus2.db + org.Hs.eg.db
if (!"curl" %in% rownames(installed.packages())) {
  install.packages("curl", lib = lib_dir, type = "binary")
}
bioc_extra <- c("org.Hs.eg.db", "hgu133plus2.db", "UCell", "ComplexHeatmap", "GSVA", "slingshot", "scran", "limma", "fgsea", "GEOquery")
miss_bioc <- bioc_extra[!bioc_extra %in% rownames(installed.packages())]
if (length(miss_bioc) > 0) {
  cat("Installing missing Bioc packages:", paste(miss_bioc, collapse = ", "), "\n")
  BiocManager::install(miss_bioc, lib = lib_dir, update = FALSE, ask = FALSE, Ncpus = 8)
}

# Check CRAN core packages too
cran_core <- c("Seurat", "harmony", "oncoPredict", "survival", "survminer", "msigdbr", "NMF", "ggalluvial", "circlize", "HiClimR", "snowfall", "gplots", "ridge", "car", "glmnet", "ggpubr", "patchwork", "ggrepel")
miss_cran <- cran_core[!cran_core %in% rownames(installed.packages())]
if (length(miss_cran) > 0) {
  cat("Installing missing CRAN packages:", paste(miss_cran, collapse = ", "), "\n")
  install.packages(miss_cran, lib = lib_dir, type = "binary", Ncpus = 8)
}

# 2. Install GitHub packages from pre-downloaded tarballs (or direct GitHub)
tar_dir <- "C:/R_libs_etv6/_gh_src"
dir.create(tar_dir, recursive = TRUE, showWarnings = FALSE)

install_gh_fast <- function(pkg, url, subdir = NULL) {
  if (pkg %in% rownames(installed.packages())) {
    cat(sprintf("[OK] %s already installed (%s)\n", pkg, as.character(packageVersion(pkg))))
    return(invisible(TRUE))
  }
  dest <- file.path(tar_dir, paste0(pkg, ".tar.gz"))
  cat(sprintf("\n--- Fetching %s from %s ---\n", pkg, url))
  if (!file.exists(dest) || file.info(dest)$size < 10000) {
    cmd <- sprintf('curl.exe -L --retry 3 --max-time 600 -o "%s" "%s"', dest, url)
    ret <- system(cmd)
    if (ret != 0 || !file.exists(dest) || file.info(dest)$size < 10000) {
      cat(sprintf("[WARN] Download failed for %s\n", pkg))
      return(invisible(FALSE))
    }
  }
  cat(sprintf("Downloaded %s (%.2f MB), installing...\n", pkg, file.info(dest)$size / 1e6))
  tryCatch({
    remotes::install_local(dest, subdir = subdir, lib = lib_dir, upgrade = "never", dependencies = TRUE, force = TRUE)
    cat(sprintf("[SUCCESS] Installed %s\n", pkg))
  }, error = function(e) {
    cat(sprintf("[WARN] Install failed for %s: %s\n", pkg, conditionMessage(e)))
  })
}

# Small/essential packages FIRST!
install_gh_fast("BayesPrism", "https://github.com/Danko-Lab/BayesPrism/archive/refs/heads/main.tar.gz", subdir = "BayesPrism")
install_gh_fast("CellChat",   "https://github.com/jinworks/CellChat/archive/refs/heads/main.tar.gz")
install_gh_fast("leidenbase", "https://github.com/cole-trapnell-lab/leidenbase/archive/refs/heads/master.tar.gz")
install_gh_fast("monocle3",   "https://github.com/cole-trapnell-lab/monocle3/archive/refs/heads/master.tar.gz")
install_gh_fast("CytoTRACE2", "https://github.com/digitalcytometry/cytotrace2/archive/refs/heads/main.tar.gz", subdir = "cytotrace2_r")

# Final audit
check_pkgs <- c(
  "Seurat", "harmony", "UCell", "CytoTRACE2", "monocle3", "slingshot",
  "CellChat", "BayesPrism", "GSVA", "ComplexHeatmap", "oncoPredict",
  "survival", "survminer", "limma", "presto", "fgsea", "msigdbr", "hgu133plus2.db", "org.Hs.eg.db"
)
cat("\n=== FINAL R PACKAGE AUDIT ===\n")
inst <- rownames(installed.packages())
for (p in check_pkgs) {
  status <- if (p %in% inst) paste0("INSTALLED (", as.character(packageVersion(p)), ")") else "MISSING"
  cat(sprintf("  %-18s : %s\n", p, status))
}
cat("FINISH_R_PACKAGES_DONE\n")

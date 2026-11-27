options(
  repos = c(bnprks = "https://bnprks.r-universe.dev", CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
  BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor",
  timeout = 600,
  Ncpus = 8
)
Sys.setenv(PATH = paste(c("C:/rtools45/x86_64-w64-mingw32.static.posix/bin", "C:/rtools45/usr/bin", Sys.getenv("PATH")), collapse = ";"))
.libPaths(c("C:/R_libs_etv6", .libPaths()))

if (!"BPCells" %in% rownames(installed.packages())) {
  cat("Installing BPCells from bnprks.r-universe.dev...\n")
  tryCatch(install.packages("BPCells", lib = "C:/R_libs_etv6"), error = function(e) cat("BPCells err:", conditionMessage(e), "\n"))
}

# Remove invalid filename if present
f0 <- "C:/R_libs_etv6/_gh_clean/monocle3/R/bpcells.R.0"
if (file.exists(f0)) file.remove(f0)

# If BPCells still unavailable for R 4.6 binary, check whether monocle3 DESCRIPTION only needs BPCells optionally
if (!"BPCells" %in% rownames(installed.packages())) {
  cat("BPCells not available for R 4.6; checking monocle3 DESCRIPTION...\n")
  desc <- readLines("C:/R_libs_etv6/_gh_clean/monocle3/DESCRIPTION")
  cat(paste(grep("BPCells", desc, value = TRUE), collapse = "\n"), "\n")
} else {
  remotes::install_local("C:/R_libs_etv6/_gh_clean/monocle3", lib = "C:/R_libs_etv6", upgrade = "never", dependencies = TRUE, build_vignettes = FALSE)
}
cat("monocle3 installed:", "monocle3" %in% rownames(installed.packages()), "\n")

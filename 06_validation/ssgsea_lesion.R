# ssgsea_lesion.R — 对病灶级矩阵计算 ssGSEA（与主分析同一函数）
suppressPackageStartupMessages(library(GSVA))
args <- commandArgs(trailingOnly = TRUE)
matdir <- args[1]; gmtf <- args[2]
sets <- list()
for (ln in readLines(gmtf)) {
  p <- strsplit(ln, "\t")[[1]]
  if (length(p) > 2) sets[[p[1]]] <- p[-(1:2)]
}
keep <- c("SEG1_ADIPOKINE_CORE", "SEG2_LIPID_PATHWAY", "SEG3_EXECUTOR",
          "ALMP_COMPOSITIONAL_AXIS", "ALMP_TUMOR_INTRINSIC_AXIS", "ALMP_ALL_308")
sets <- sets[keep]
for (f in list.files(matdir, pattern = "_lesion_gene_log2\\.tsv$", full.names = TRUE)) {
  name <- sub("_lesion_gene_log2\\.tsv$", "", basename(f))
  mat <- as.matrix(read.delim(f, row.names = 1, check.names = FALSE))
  res <- gsva(ssgseaParam(mat, sets, normalize = TRUE), verbose = FALSE)
  write.table(res, file.path(matdir, paste0(name, "_lesion_ssgsea.tsv")),
              sep = "\t", quote = FALSE, col.names = NA)
  cat(name, "lesion ssGSEA:", nrow(res), "x", ncol(res), "\n")
}

## ============================================================
## INTERNEURON MARKERS in the Tran et al. (2021) amygdala inhibitory clusters
## Manuscript: Methods 2.6, Supplementary Table S4
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Marker profile of the Tran et al. (2021) amygdala inhibitory clusters (identity of Inhib_D)
suppressPackageStartupMessages({ library(SingleCellExperiment) })
sce_file <- path.expand("~/SCE_AMY-n5_tran-etal.rda")
if (!file.exists(sce_file)) { options(timeout = 1200)
    download.file("https://libd-snrnaseq-pilot.s3.us-east-2.amazonaws.com/SCE_AMY-n5_tran-etal.rda", sce_file, mode = "wb") }
e <- new.env()
load(sce_file, envir = e)
obj <- Filter(function(x) is(x, "SingleCellExperiment"), mget(ls(e), envir = e))[[1]]
ct <- as.character(colData(obj)$cellType)
cat("nuclei:", ncol(obj), "| Inhib_D nuclei:", sum(ct == "Inhib_D"), "\n")
sym <- rownames(obj)
if (!"PVALB" %in% sym) for (col in c("gene_name", "Symbol", "symbol", "gene_symbol")) if (col %in% colnames(rowData(obj))) { sym <- as.character(rowData(obj)[[col]])
    break }
markers <- c("GAD1", "GAD2", "PVALB", "SST", "VIP", "LAMP5", "CCK", "NPY", "CRH", "TAC1", "KCNAB1", "HAPLN1", "TUBB2A")
lc <- logcounts(obj)
inh <- sort(unique(ct[grepl("^Inhib", ct)]))
## mean logcounts / percentage of nuclei with nonzero counts, per inhibitory cluster
tab <- NULL
for (g in markers) {
    i <- which(sym == g)[1]
    if (is.na(i)) { cat(g, "not found\n")
        next }
    v <- sapply(inh, function(k) { x <- lc[i, ct == k]
        sprintf("%.2f / %.0f%%", mean(x), 100 * mean(x > 0)) })
    tab <- rbind(tab, data.frame(Gene = g, t(v), check.names = FALSE))
}
print(tab, row.names = FALSE)
out_dir <- path.expand("~/Desktop/Sensitivity_analyses/SingleNucleus")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(tab, file.path(out_dir, "inhibitory_cluster_markers.csv"), row.names = FALSE)   # Supplementary Table S4

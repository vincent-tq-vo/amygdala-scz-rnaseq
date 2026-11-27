## ============================================================
## EXTENDED QC PANEL: 10 quality measures + sex check, all 28 samples
## Flags |robust z| > 3 on each measure. Run in a fresh R session (~4 min).
## Output: ~/Desktop/Paper_CSVs/outlier_check/qc_panel_extended_28_samples.csv
## Needs internet once (SRA run table, for mapping rate).
## ============================================================
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })

ids28 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
           "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449",
           "SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456",
           "SRR5361458","SRR5361459","SRR5361460","SRR5361461","SRR5361462","SRR5361463",
           "SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466")

base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
bp <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
                    if (file.exists(a)) a else if (file.exists(b)) b else NA }
files <- setNames(sapply(ids28, bp), ids28)
stopifnot(!any(is.na(files)))
tx_path <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(tx_path[file.exists(tx_path)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
allc <- txi$counts                                   # all genes, before filtering
sym  <- nm$gene_name[match(rownames(allc), nm$gene_id)]

st  <- data.frame(row.names = ids28, condition = factor(ifelse(ids28 %in% scz, "schizo", "control")))
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- DESeq(dds[rowMeans(counts(dds)) > 5, ], quiet = TRUE)
vsd <- assay(vst(dds, blind = TRUE))
raw <- counts(dds)
nc <- counts(dds, normalized = TRUE)

## ---- Measures 1-6: library and expression-distribution measures ----
lib  <- colSums(raw)                                                     # 1 library size
det  <- colSums(raw >= 10)                                               # 2 genes detected
cm   <- cor(vsd)
diag(cm) <- NA
mcor <- rowMeans(cm, na.rm = TRUE)     # 3 mean correlation
keep <- rowMeans(nc) > 10
lg <- log2(nc[keep, ] + 1)
rle_iqr <- apply(lg - apply(lg, 1, median), 2, IQR)                      # 4 RLE spread
dm   <- as.matrix(dist(t(vsd)))
diag(dm) <- NA
mdist <- rowMeans(dm, na.rm = TRUE)   # 5 mean distance
ck   <- assays(dds)[["cooks"]]
ck_share <- as.numeric(table(factor(colnames(ck)[apply(ck, 1, which.max)], levels = ids28))) / nrow(ck)  # 6 Cook's

## ---- Measures 7-10: composition, mapping and multivariate measures ----
mito  <- colSums(allc[grepl("^MT-", sym), , drop = FALSE]) / colSums(allc)          # 7 mitochondrial fraction
top100 <- apply(allc, 2, function(x) sum(sort(x, decreasing = TRUE)[1:100]) / sum(x)) # 8 top-100 gene share
ri <- tryCatch(read.csv("https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA379666"),
               error = function(e) NULL)
maprate <- if (!is.null(ri)) colSums(allc) / ri$spots[match(ids28, ri$Run)] else rep(NA, 28)   # 9 mapping rate
pc <- prcomp(t(vsd[order(-apply(vsd, 1, var))[1:500], ]))$x[, 1:5]
maha <- mahalanobis(pc, colMeans(pc), cov(pc))                                       # 10 PCA Mahalanobis (5 PCs)

## ---- Sex check (identity, not counted as a quality failure) ----
ychr <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY")
cpm  <- t(t(allc) / colSums(allc)) * 1e6
xist <- cpm[match("XIST", sym), ]
yexp <- colMeans(cpm[sym %in% ychr, , drop = FALSE])

## ---- Score and flag ----
rz <- function(x) { m <- mad(x, na.rm = TRUE)
    if (is.na(m) || m == 0) return(rep(NA, length(x)))
    (x - median(x, na.rm = TRUE)) / m }
qc <- data.frame(SRR = ids28, Group = ifelse(ids28 %in% scz, "SCZ", "Control"),
                 z_library = rz(lib), z_detected = rz(det), z_correlation = rz(mcor), z_RLE = rz(rle_iqr),
                 z_distance = rz(mdist), z_cooks = rz(ck_share), z_mito = rz(mito), z_top100 = rz(top100),
                 z_maprate = rz(maprate), z_mahalanobis = rz(maha))
zcols <- grep("^z_", names(qc), value = TRUE)
qc[zcols] <- round(qc[zcols], 2)
qc$n_failed <- rowSums(abs(qc[zcols]) > 3, na.rm = TRUE)
qc$failed_checks <- apply(qc[zcols], 1, function(z) {
    f <- sub("^z_", "", zcols)[!is.na(z) & abs(z) > 3]
    if (length(f)) paste(f, collapse = ", ") else "" })
qc$raw_mito_pct <- round(100 * mito, 2)
qc$raw_maprate_pct <- round(100 * maprate, 1)
qc$XIST_cpm <- round(xist, 1)
qc$Ygenes_cpm <- round(yexp, 1)
qc$sex_call <- ifelse(yexp > 1 & xist < 5, "male", ifelse(yexp < 1 & xist > 5, "FEMALE?", "unclear"))
qc <- qc[order(-qc$n_failed, -abs(qc$z_distance)), ]

dir.create(path.expand("~/Desktop/Paper_CSVs/outlier_check"), recursive = TRUE, showWarnings = FALSE)
write.csv(qc, path.expand("~/Desktop/Paper_CSVs/outlier_check/qc_panel_extended_28_samples.csv"), row.names = FALSE)

options(width = 250)
cat("\n=== EXTENDED QC PANEL, ALL 28 SAMPLES (|robust z| > 3 = failure) ===\n")
print(qc[, c("SRR", "Group", zcols, "n_failed", "failed_checks")], row.names = FALSE)
cat("\nSamples failing 2 or more of", length(zcols), "checks:", paste(qc$SRR[qc$n_failed >= 2], collapse = ", "), "\n")
if (all(is.na(maprate))) cat("NOTE: mapping rate skipped (SRA run table could not be downloaded)\n")
cat("\n=== Sex check (all donors are recorded as male) ===\n")
print(table(qc$sex_call))
if (any(qc$sex_call != "male")) print(qc[qc$sex_call != "male", c("SRR", "XIST_cpm", "Ygenes_cpm", "sex_call")], row.names = FALSE)

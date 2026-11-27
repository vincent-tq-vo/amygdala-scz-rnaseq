## ============================================================
## TRANSCRIPT-LEVEL READ ASSIGNMENT for FOXH1 and CD160, and gene-model structure of the low-expression increased genes
## Manuscript: Section 3.5, Supplementary Table S3
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Read assignment from the Salmon output: which transcripts carry the reads, and per-sample assignment totals
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
txcol <- names(tx2gene)[1]
q <- lapply(ids, function(s) read.delim(fpath(s), stringsAsFactors = FALSE))
names(q) <- ids
cat("files read:", length(q), "| columns:", paste(names(q[[1]]), collapse = ", "), "\n")
grp <- ifelse(ids %in% scz, "SCZ", "CTRL")
## 1. Total reads assigned by Salmon per sample, by group
tot <- sapply(q, function(d) sum(d$NumReads))
cat(sprintf("Assigned reads (millions): CTRL median %.1f [%.1f-%.1f] | SCZ median %.1f [%.1f-%.1f] | Wilcoxon p = %.2f\n",
median(tot[grp == "CTRL"]) / 1e6, min(tot[grp == "CTRL"]) / 1e6, max(tot[grp == "CTRL"]) / 1e6,
median(tot[grp == "SCZ"]) / 1e6, min(tot[grp == "SCZ"]) / 1e6, max(tot[grp == "SCZ"]) / 1e6, wilcox.test(tot ~ grp)$p.value))
cov <- tryCatch(read.csv(path.expand("~/Desktop/CSVs/covariates_n27.csv")), error = function(e) NULL)
if (!is.null(cov)) {
    dc <- grep("read|depth|spot", names(cov), ignore.case = TRUE, value = TRUE)[1]
    ic <- grep("srr|run|sample|id", names(cov), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(dc) && !is.na(ic)) {
        rate <- tot / cov[[dc]][match(ids, cov[[ic]])]
        cat(sprintf("Assignment rate (assigned / %s): CTRL median %.2f | SCZ median %.2f | Wilcoxon p = %.2f\n", dc, median(rate[grp == "CTRL"], na.rm = TRUE), median(rate[grp == "SCZ"], na.rm = TRUE), wilcox.test(rate ~ grp)$p.value))
    } else cat("covariates file found but no read-depth column recognized; columns:", paste(names(cov), collapse = ", "), "\n")
}
## 2. For each gene: reads per transcript, in high schizophrenia donors vs controls
for (g in c("FOXH1", "F9", "MYL7", "APOA1", "CD160")) {
    tx <- tx2gene[[txcol]][tx2gene$gene_name == g]
    m <- sapply(q, function(d) { v <- d$NumReads[match(tx, d$Name)]
        v[is.na(v)] <- 0
        v })
    if (is.null(dim(m))) m <- matrix(m, nrow = length(tx))
    rownames(m) <- tx
    lens <- q[[1]]$Length[match(tx, q[[1]]$Name)]
    gs <- colSums(m)
    hi <- ids[grp == "SCZ" & gs > max(gs[grp == "CTRL"])]
    cat(sprintf("\n%s | %d transcripts | gene reads: CTRL median %.0f, SCZ median %.0f | SCZ donors above every control: %d\n", g, length(tx), median(gs[grp == "CTRL"]), median(gs[grp == "SCZ"]), length(hi)))
    share <- function(cols) { s <- rowSums(m[, cols, drop = FALSE])
        if (sum(s) == 0) rep(0, length(s)) else 100 * s / sum(s) }
    sh_hi <- if (length(hi)) share(hi) else rep(NA, length(tx))
    sh_ct <- share(ids[grp == "CTRL"])
    o <- order(-ifelse(is.na(sh_hi), sh_ct, sh_hi))
    for (k in head(o, 4)) cat(sprintf("   %-20s length %5s bp | share of reads: high SCZ donors %5.1f%% | controls %5.1f%%\n", tx[k], ifelse(is.na(lens[k]), "?", lens[k]), sh_hi[k], sh_ct[k]))
}

## Check gene-model structure for the low-expression increased genes in tx2gene
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1], stringsAsFactors = FALSE)
gidcol <- names(tx2gene)[sapply(tx2gene, function(x) mean(grepl("^ENSG", as.character(x))) > 0.5)][1]
if (is.na(gidcol)) stop("No gene ID column (ENSG...) found; columns are: ", paste(names(tx2gene), collapse = ", "))
cat("tx2gene columns:", paste(names(tx2gene), collapse = ", "), "| rows:", nrow(tx2gene), "| unique transcript_id:", length(unique(tx2gene$transcript_id)), "| gene ID column:", gidcol, "\n")
for (g in c("MYL7", "FOXH1", "CD160", "F9", "APOA1")) {
    sub <- unique(tx2gene[tx2gene$gene_name == g, c("transcript_id", gidcol)])
    tab <- table(sub[[gidcol]])
    cat(sprintf("%s: %d unique transcripts across %d gene ID(s): %s\n", g, nrow(sub), length(tab), paste(sprintf("%s (%d)", names(tab), as.integer(tab)), collapse = "; ")))
}

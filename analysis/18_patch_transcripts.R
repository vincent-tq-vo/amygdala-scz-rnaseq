## ============================================================
## ALTERNATIVE HAPLOTYPE AND PATCH TRANSCRIPTS: mapping of the 12,136 transcripts, reassignment to primary genes, rerun of the primary analysis, APBA1 patch-copy share, GO and neuronal pathways with merged counts
## Manuscript: Methods 2.2, Section 3.3, Table 3 (patch column)
## Parts 1-5 each load their own inputs, so any part can be run on its own.
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Part 1. Map all 12,136 missing transcripts using GENCODE v50's full annotation (includes patch/haplotype scaffolds)
suppressPackageStartupMessages(library(data.table))
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
gtf <- path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")
if (!file.exists(gtf)) { options(timeout = 1800)
    download.file("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz", gtf, mode = "wb") }
cat("GTF size (MB):", round(file.info(gtf)$size / 1e6), "\n")
tx <- fread(cmd = paste("gzip -dc", shQuote(gtf), "| awk -F'\\t' '$3==\"transcript\"' | cut -f1,9"), sep = "\t", header = FALSE, col.names = c("chr", "attr"))
tx[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
tx[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
cat("transcripts in full GTF:", nrow(tx), "\n")
q <- lapply(setNames(ids, ids), function(s) read.delim(fpath(s)))
missing <- setdiff(q[[1]]$Name, tx2gene[[1]])
m <- tx[match(missing, transcript_id)]
primary <- paste0("chr", c(1:22, "X", "Y", "M"))
cat("missing transcripts found in full GTF:", sum(!is.na(m$transcript_id)), "of", length(missing),
"| on primary chromosomes:", sum(m$chr %in% primary), "| on patch/haplotype scaffolds:", sum(!is.na(m$chr) & !m$chr %in% primary), "\n")
## for each top-20 gene: share of its reads that went to transcripts missing from tx2gene
tx2 <- data.table(transcript = tx2gene[[1]], gene_name = tx$gene_name[match(tx2gene[[1]], tx$transcript_id)])
share <- sapply(top20, function(g) {
    kept <- tx2$transcript[tx2$gene_name %in% g]
    lost <- missing[m$gene_name %in% g]
    r_kept <- sum(sapply(q, function(d) sum(d$NumReads[d$Name %in% kept])))
    r_lost <- sum(sapply(q, function(d) sum(d$NumReads[d$Name %in% lost])))
    c(missing_transcripts = length(lost), pct_reads_lost = round(100 * r_lost / (r_kept + r_lost), 2)) })
cat("top-20 genes: number of missing transcripts and % of the gene's reads lost:\n")
print(t(share))
cat("top-20 genes losing any reads:", paste(colnames(share)[share["pct_reads_lost", ] > 0], collapse = ", "), "\n")

## Part 2. Merge patch/haplotype transcripts into their primary genes, rerun the primary analysis and compare with the primary results
suppressPackageStartupMessages({ library(data.table)
    library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
files <- setNames(sapply(ids, fpath), ids)
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
names(tx2gene)[1:2] <- c("tx", "gene_id")
gtf <- path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")
gt <- fread(cmd = paste("gzip -dc", shQuote(gtf), "| awk -F'\\t' '$3==\"transcript\"' | cut -f9"), sep = "\t", header = FALSE, col.names = "attr")
gt[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
gt <- as.data.frame(gt)
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
missing <- setdiff(read.delim(files[1])$Name, tx2gene$tx)
pm <- gt[match(missing, gt$transcript_id), ]
pm$gene_id <- nm$gene_id[match(pm$gene_name, nm$gene_name)]          # primary gene with the same name
cat("patch transcripts assignable to a primary gene:", sum(!is.na(pm$gene_id)), "of", nrow(pm), "\n")
tx2gene_merged <- rbind(tx2gene[, c("tx", "gene_id")], data.frame(tx = pm$transcript_id[!is.na(pm$gene_id)], gene_id = pm$gene_id[!is.na(pm$gene_id)]))
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
run <- function(t2g) {
    txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = t2g))
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_name <- nm$gene_name[match(rownames(r), nm$gene_id)]
    r }
res_primary <- run(tx2gene[, c("tx", "gene_id")])
res_merged <- run(tx2gene_merged)
de <- function(r) rownames(r)[which(r$padj < 0.05)]
st5 <- function(r) rownames(r)[which(r$padj < 0.05 & abs(r$log2FoldChange) > 1)]
cat("primary: tested", nrow(res_primary), "(reported: 27943) | DE", length(de(res_primary)), "(reported: 2790) | strict", length(st5(res_primary)), "(reported: 165)\n")
cat("merged:  tested", nrow(res_merged), "| DE", length(de(res_merged)), "| strict", length(st5(res_merged)), "\n")
cat("overlap: DE genes kept", length(intersect(de(res_primary), de(res_merged))), "of", length(de(res_primary)), "| strict genes kept", length(intersect(st5(res_primary), st5(res_merged))), "of", length(st5(res_primary)), "\n")
g20 <- nm$gene_id[match(top20, nm$gene_name)]
cmp <- data.frame(gene = top20, LFC_primary = round(res_primary[g20, "log2FoldChange"], 2), padj_primary = signif(res_primary[g20, "padj"], 2),
LFC_merged = round(res_merged[g20, "log2FoldChange"], 2), padj_merged = signif(res_merged[g20, "padj"], 2))
cat("top 20, primary vs merged:\n")
print(cmp, row.names = FALSE)
cat("APBA1 padj with merged counts (4 significant figures):", signif(res_merged[g20[top20 == "APBA1"], "padj"], 4), "\n")
cat("top 20 still strict after merging:", sum(abs(cmp$LFC_merged) > 1 & cmp$padj_merged < 0.05, na.rm = TRUE), "of 20\n")

## Part 3. APBA1 patch-copy share by group; genes that lose reads (including HLA genes); GO with merged counts
suppressPackageStartupMessages({ library(data.table)
    library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
files <- setNames(sapply(ids, fpath), ids)
is_scz <- ids %in% scz
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
names(tx2gene)[1:2] <- c("tx", "gene_id")
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
gt <- fread(cmd = paste("gzip -dc", shQuote(path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")), "| awk -F'\\t' '$3==\"transcript\"' | cut -f9"),
sep = "\t", header = FALSE, col.names = "attr")
gt[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
gt <- as.data.frame(gt)
q <- lapply(files, read.delim)
missing <- setdiff(q[[1]]$Name, tx2gene$tx)
mgene <- gt$gene_name[match(missing, gt$transcript_id)]
## 3a. APBA1: share of its reads on the patch copy, per sample
a_kept <- tx2gene$tx[tx2gene$gene_name %in% "APBA1"]
a_lost <- missing[mgene %in% "APBA1"]
share <- sapply(q, function(d) { l <- sum(d$NumReads[d$Name %in% a_lost])
    k <- sum(d$NumReads[d$Name %in% a_kept])
    l / (l + k) })
cat("APBA1 % of reads on alternative-haplotype copy: SCZ median", round(100 * median(share[is_scz]), 1),
"(range", paste(round(100 * range(share[is_scz]), 1), collapse = "-"), ") | control median", round(100 * median(share[!is_scz]), 1),
"(range", paste(round(100 * range(share[!is_scz]), 1), collapse = "-"), ") | Wilcoxon p =", signif(wilcox.test(share[is_scz], share[!is_scz])$p.value, 2), "\n")
## 3b. Genes that lose the most reads
lostm <- sapply(q, function(d) d$NumReads[match(missing, d$Name)])
lostm[is.na(lostm)] <- 0
by_gene <- sort(tapply(rowSums(lostm), mgene, sum), decreasing = TRUE)
cat("top 20 genes by reads lost:\n")
print(round(head(by_gene, 20)))
cat("share of all lost reads in HLA genes:", round(100 * sum(by_gene[grepl("^HLA-", names(by_gene))]) / sum(by_gene), 1), "% |",
"HLA genes among top 50:", sum(grepl("^HLA-", names(head(by_gene, 50)))), "\n")
## 3c. GO with merged counts vs primary counts
pid <- nm$gene_id[match(mgene, nm$gene_name)]
tx2gene_merged <- rbind(tx2gene[, c("tx", "gene_id")], data.frame(tx = missing[!is.na(pid)], gene_id = pid[!is.na(pid)]))
st <- data.frame(row.names = ids, condition = factor(ifelse(is_scz, "schizo", "control"), c("control", "schizo")))
fit <- function(t2g) { txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = t2g))
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE)) }
go_both <- function(r) {
    ens <- sub("\\..*", "", rownames(r))
    map <- suppressMessages(suppressWarnings(bitr(unique(ens), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))
    uni <- unique(map$ENTREZID)
    sig <- r[which(r$padj < 0.05), ]
    se <- sub("\\..*", "", rownames(sig))
    g <- function(x) unique(map$ENTREZID[map$ENSEMBL %in% x])
    list(down = as.data.frame(enrichGO(g(se[sig$log2FoldChange < 0]), OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05)),
    up = as.data.frame(enrichGO(g(se[sig$log2FoldChange > 0]), OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05))) }
go_primary <- go_both(fit(tx2gene[, c("tx", "gene_id")]))
go_merged <- go_both(fit(tx2gene_merged))
cat("primary GO terms: down", nrow(go_primary$down), "(reported: 57) | up", nrow(go_primary$up), "(reported: 54)\n")
cat("merged GO terms:  down", nrow(go_merged$down), "| up", nrow(go_merged$up), "\n")
for (k in c("up", "down")) {
    top_primary <- head(go_primary[[k]]$Description, 10)
    top_merged <- head(go_merged[[k]]$Description, 10)
    cat(k, ": of primary top 10, still significant with merged counts:", sum(top_primary %in% go_merged[[k]]$Description), "/ 10 | top 5 merged:",
    paste(head(top_merged, 5), collapse = " | "), "\n") }
## Part 4. Neuronal KEGG pathway test (Figure 1D) with primary vs merged counts; status of the genes that lose the most reads
suppressPackageStartupMessages({ library(data.table)
    library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
files <- setNames(sapply(ids, fpath), ids)
is_scz <- ids %in% scz
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
names(tx2gene)[1:2] <- c("tx", "gene_id")
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
gt <- fread(cmd = paste("gzip -dc", shQuote(path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")), "| awk -F'\\t' '$3==\"transcript\"' | cut -f9"),
sep = "\t", header = FALSE, col.names = "attr")
gt[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
gt <- as.data.frame(gt)
q1 <- read.delim(files[1])
missing <- setdiff(q1$Name, tx2gene$tx)
mgene <- gt$gene_name[match(missing, gt$transcript_id)]
pid <- nm$gene_id[match(mgene, nm$gene_name)]
tx2gene_primary <- tx2gene[, c("tx", "gene_id")]
tx2gene_merged <- rbind(tx2gene_primary, data.frame(tx = missing[!is.na(pid)], gene_id = pid[!is.na(pid)]))
st <- data.frame(row.names = ids, condition = factor(ifelse(is_scz, "schizo", "control"), c("control", "schizo")))
fit <- function(t2g) { txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = t2g))
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$ENSEMBL <- sub("\\..*", "", rownames(r))
    r }
res_primary <- fit(tx2gene_primary)
res_merged <- fit(tx2gene_merged)
cat("DE genes: primary", sum(res_primary$padj < 0.05, na.rm = TRUE), "(reported: 2790) | merged", sum(res_merged$padj < 0.05, na.rm = TRUE), "\n")
kegg <- download_KEGG("hsa")
p2g <- kegg$KEGGPATHID2EXTID
paths <- c(hsa04728 = "Dopaminergic synapse", hsa04724 = "Glutamatergic synapse", hsa04725 = "Cholinergic synapse", hsa04727 = "GABAergic synapse",
hsa04726 = "Serotonergic synapse", hsa04020 = "Calcium signaling", hsa04360 = "Axon guidance", hsa04721 = "Synaptic vesicle cycle")
ptest <- function(r) {
    map <- suppressMessages(suppressWarnings(bitr(unique(r$ENSEMBL), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))
    r <- merge(r, map, by = "ENSEMBL")
    r <- r[!duplicated(r$ENTREZID), ]
    out <- do.call(rbind, lapply(names(paths), function(p) { g <- r[r$ENTREZID %in% p2g$to[p2g$from == p] & !is.na(r$padj) & r$padj < 0.05, ]
        dn <- sum(g$log2FoldChange < 0)
        up <- sum(g$log2FoldChange > 0)
        data.frame(pathway = paths[[p]], decreased = dn, increased = up, p = if (dn + up > 0) binom.test(dn, dn + up)$p.value else NA) }))
    out$padj <- signif(p.adjust(out$p, "BH"), 2)
    out$p <- NULL
    out }
o <- ptest(res_primary)
n <- ptest(res_merged)
cat("primary counts, as in Figure 1D (dopaminergic 16 vs 2, glutamatergic 13 vs 2, GABAergic 9 vs 0, ...):\n")
print(o, row.names = FALSE)
cat("merged counts:\n")
print(n, row.names = FALSE)
cat("significant pathways (padj < 0.05): primary", sum(o$padj < 0.05), "| merged", sum(n$padj < 0.05), "\n")
sym <- suppressMessages(mapIds(org.Hs.eg.db, c(res_primary$ENSEMBL, res_merged$ENSEMBL), "SYMBOL", "ENSEMBL"))
for (g in c("GABBR1", "MAPT", "HSPA1A", "HSPA1B", "MOG", "APBA1")) {
    e <- names(sym)[which(sym == g)][1]
    a <- res_primary[res_primary$ENSEMBL == e, ]
    b <- res_merged[res_merged$ENSEMBL == e, ]
    cat(g, ": primary log2FC", round(a$log2FoldChange, 2), "padj", signif(a$padj, 2), "| merged log2FC", round(b$log2FoldChange, 2), "padj", signif(b$padj, 2), "\n") }

## Part 5. TUBB2A fold changes and the GO top-10 table, primary vs patch-merged counts
suppressPackageStartupMessages({ library(data.table)
    library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
files <- setNames(sapply(ids, fpath), ids)
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
names(tx2gene)[1:2] <- c("tx", "gene_id")
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
gt <- fread(cmd = paste("gzip -dc", shQuote(path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")), "| awk -F'\\t' '$3==\"transcript\"' | cut -f9"), sep = "\t", header = FALSE, col.names = "attr")
gt[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)][, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, attr := NULL]
gt <- as.data.frame(gt)
missing <- setdiff(read.delim(files[1])$Name, tx2gene$tx)
pid <- nm$gene_id[match(gt$gene_name[match(missing, gt$transcript_id)], nm$gene_name)]
tx2gene_merged <- rbind(tx2gene[, c("tx", "gene_id")], data.frame(tx = missing[!is.na(pid)], gene_id = pid[!is.na(pid)]))
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
fit <- function(t2g) { txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = t2g))
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_name <- nm$gene_name[match(rownames(r), nm$gene_id)]
    r }
p <- fit(tx2gene[, c("tx", "gene_id")])
m <- fit(tx2gene_merged)
cat("DE genes: primary", sum(p$padj < 0.05, na.rm = TRUE), "(reported: 2790) | merged", sum(m$padj < 0.05, na.rm = TRUE), "(reported: 2826)\n")
tb <- function(r) r[which(r$gene_name == "TUBB2A")[1], ]
cat(sprintf("TUBB2A: primary log2FC %.4f (padj %.2g) | merged log2FC %.4f (padj %.2g)\n", tb(p)$log2FoldChange, tb(p)$padj, tb(m)$log2FoldChange, tb(m)$padj))
go <- function(r, down) { ens <- sub("\\..*", "", rownames(r))
    map <- suppressMessages(suppressWarnings(bitr(unique(ens), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))
    sig <- r[which(r$padj < 0.05), ]
    se <- sub("\\..*", "", rownames(sig))
    sel <- if (down) se[sig$log2FoldChange < 0] else se[sig$log2FoldChange > 0]
    as.data.frame(enrichGO(unique(map$ENTREZID[map$ENSEMBL %in% sel]), OrgDb = org.Hs.eg.db, ont = "BP", universe = unique(map$ENTREZID), pvalueCutoff = 0.05)) }
gtab <- do.call(rbind, lapply(c(TRUE, FALSE), function(down) { o <- go(p, down)
    n <- go(m, down)
    data.frame(direction = if (down) "decreased" else "increased", rank = 1:10, term = head(o$Description, 10),
    padj_primary = signif(head(o$p.adjust, 10), 2), padj_merged = signif(n$p.adjust[match(head(o$Description, 10), n$Description)], 2)) }))
cat("GO top 10 still significant with merged counts:", sum(gtab$padj_merged < 0.05, na.rm = TRUE), "of 20 (reported: 20)\n")
print(gtab, row.names = FALSE)
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
write.csv(gtab, file.path(out, "merged_GO_top10.csv"), row.names = FALSE)
cat("saved merged_GO_top10.csv\n")

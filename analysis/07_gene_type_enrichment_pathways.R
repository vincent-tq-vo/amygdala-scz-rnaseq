## ============================================================
## GENE-TYPE FILTER, ENRICHMENT, NEURONAL PATHWAYS AND RELATED CHECKS  (run in a fresh R session)
## 1. protein-coding gene-type filter for the 20-gene selection (Methods 2.3)
## 2. KEGG and GO enrichment with the tested genes as background (Methods 2.5)
## 3. neuronal KEGG pathways: two-sided binomial test of decreased vs increased genes (Figure 1D)
## 4. cell-type deconvolution with MuSiC (exploratory; not reported in the manuscript) and blood markers
## 5. age + pH + PMI model, apeglm fold changes and the n = 28 comparison
## Output: ~/Desktop/Sensitivity_analyses/
## Runtime ~15-25 min (deconvolution is the slow part)
## ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(rtracklayer)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(SingleCellExperiment)
})
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
op <- function(f) file.path(out, f)
say <- function(...) cat("\n", ..., "\n")

## ---------- 1. DATA (identical to the main analysis) ----------
ids_28 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361461","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
tx2gene <- read.csv(c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")[file.exists(c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv"))][1])
cov <- read.csv(path.expand("~/Desktop/CSVs/covariates_n27.csv"), stringsAsFactors = FALSE)
cov$SRR <- trimws(cov$SRR)
tox_kw <- "adverse|poison|overdose|toxicity|intoxication"

make_dds <- function(ids, design = ~ condition) {
    files <- setNames(sapply(ids, fpath), ids)
    txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
    cv <- cov[match(ids, cov$SRR), ]
    st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
    if (!any(is.na(cv$SRR))) {
        st$Age_z <- as.numeric(scale(cv$Age))
        st$pH_z <- as.numeric(scale(cv$pH))
        st$PMI_z <- as.numeric(scale(cv$PMI))
    }
    d <- DESeqDataSetFromTximport(txi, colData = st, design = design)
    d <- d[rowMeans(counts(d)) > 5, ]
    list(dds = DESeq(d, quiet = TRUE), txi = txi)
}
ids27 <- setdiff(ids_28, "SRR5361461")
m27 <- make_dds(ids27)
dds <- m27$dds
res <- as.data.frame(lfcShrink(dds, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
res$gene_id <- rownames(res)
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
res$gene_name <- nm$gene_name[match(res$gene_id, nm$gene_id)]
say("genes tested:", nrow(res), "(reported: 27943) | strict:", sum(res$padj < 0.05 & abs(res$log2FoldChange) > 1, na.rm = TRUE), "(reported: 165)")

top20_selected <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
               "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")

## ---------- 2. gene-type filter ----------
gtf_hits <- list.files(path.expand(c("~/Desktop", "~/Downloads", "~/Documents")), pattern = "^gencode\\.v50.*annotation.*\\.gtf(\\.gz)?$",
                       recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (length(gtf_hits)) {
    say("Gene type: gene types from GTF:", gtf_hits[1])
    gtf <- import(gtf_hits[1], feature.type = "gene")
    gt <- unique(as.data.frame(mcols(gtf)[, c("gene_id", "gene_type")]))
    res$gene_type <- gt$gene_type[match(res$gene_id, gt$gene_id)]
} else {
    say("Gene type: GENCODE GTF not found on this computer; gene types taken from org.Hs.eg.db (NCBI gene type)")
    ens <- sub("\\..*", "", res$gene_id)
    gtype <- suppressMessages(mapIds(org.Hs.eg.db, keys = unique(ens), keytype = "ENSEMBL", column = "GENETYPE", multiVals = "first"))
    res$gene_type <- ifelse(gtype[ens] %in% "protein-coding", "protein_coding", gtype[ens])
}
say("Gene type: genes with a gene type:", sum(!is.na(res$gene_type)), "of", nrow(res))
norm <- counts(dds, normalized = TRUE)
is_scz <- colData(dds)$condition == "schizo"
cv_avg <- function(ids) { x <- norm[ids, , drop = FALSE]
    (apply(x[, !is_scz, drop = FALSE], 1, sd) / rowMeans(x[, !is_scz, drop = FALSE]) +
     apply(x[,  is_scz, drop = FALSE], 1, sd) / rowMeans(x[,  is_scz, drop = FALSE])) / 2 }
select20 <- function(r) {
    s <- r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) > 1 & r$gene_type %in% "protein_coding", ]
    s$score <- -log10(s$padj) / cv_avg(s$gene_id)
    up <- s[s$log2FoldChange > 0, ]
    dn <- s[s$log2FoldChange < 0, ]
    rbind(head(up[order(-up$score), ], 10), head(dn[order(-dn$score), ], 10))
}
top20_protein_coding <- select20(res)
write.csv(top20_protein_coding[, c("gene_name","gene_type","log2FoldChange","padj","score")], op("gene_type_filter_top20.csv"), row.names = FALSE)
say("Gene type: top 20 after the protein-coding filter:", paste(top20_protein_coding$gene_name, collapse = ", "))
say("Gene type: removed from the selected 20:", paste(setdiff(top20_selected, top20_protein_coding$gene_name), collapse = ", "),
    "| added:", paste(setdiff(top20_protein_coding$gene_name, top20_selected), collapse = ", "))
say("Gene type: gene types of the selected 20:", paste(names(table(res$gene_type[match(top20_selected, res$gene_name)])), collapse = ", "))

## ---------- 3. enrichment with tested genes as universe ----------
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]
ent <- function(g) unique(bitr(sub("\\..*", "", g), "ENSEMBL", "ENTREZID", org.Hs.eg.db)$ENTREZID)
uni <- ent(res$gene_id)
kegg <- enrichKEGG(ent(sig$gene_id), organism = "hsa", universe = uni, pvalueCutoff = 0.05)
kdf <- as.data.frame(kegg)
write.csv(kdf, op("KEGG_enrichment_tested_universe.csv"), row.names = FALSE)
say("Enrichment: KEGG pathways (universe = tested genes):", nrow(kdf))
if (nrow(kdf)) print(kdf[, c("ID", "Description", "Count", "FoldEnrichment", "p.adjust")])
for (dir in c("up", "down")) {
    g <- if (dir == "up") sig$gene_id[sig$log2FoldChange > 0] else sig$gene_id[sig$log2FoldChange < 0]
    go <- as.data.frame(enrichGO(ent(g), OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05))
    write.csv(go, op(paste0("GO_BP_", dir, "_universe_tested.csv")), row.names = FALSE)
    say("Enrichment: GO", dir, "terms:", nrow(go))
    if (nrow(go)) print(head(go[, c("Description", "Count", "FoldEnrichment", "p.adjust")], 5))
}

## ---------- 4. Direction of differentially expressed genes in neuronal pathways ----------
paths <- c(hsa04020 = "Calcium signaling", hsa04360 = "Axon guidance", hsa04728 = "Dopaminergic synapse",
           hsa04724 = "Glutamatergic synapse", hsa04725 = "Cholinergic synapse", hsa04726 = "Serotonergic synapse",
           hsa04727 = "GABAergic synapse", hsa04721 = "Synaptic vesicle cycle")
kg <- download_KEGG("hsa")
k2g <- kg$KEGGPATHID2EXTID
sig$entrez <- mapIds(org.Hs.eg.db, sub("\\..*", "", sig$gene_id), "ENTREZID", "ENSEMBL")
bt <- do.call(rbind, lapply(names(paths), function(p) {
    gg <- sig[sig$entrez %in% k2g$to[k2g$from == p], ]
    dn <- sum(gg$log2FoldChange < 0)
    up <- sum(gg$log2FoldChange > 0)
    data.frame(pathway = paths[p], decreased = dn, increased = up, p = binom.test(dn, dn + up, 0.5)$p.value)
}))
bt$padj <- p.adjust(bt$p, "BH")
write.csv(bt, op("neuronal_KEGG_binomial.csv"), row.names = FALSE)
say("Neuronal pathways, two-sided binomial test (decreased vs increased):")
print(bt)

## ---------- 5. cell-type deconvolution (MuSiC, Tran et al. reference) ----------
music_ok <- tryCatch({ suppressPackageStartupMessages(library(MuSiC))
    TRUE },
    error = function(e) { say("Cell composition: MuSiC could not load, deconvolution skipped. Reason:", conditionMessage(e))
    FALSE })
if (music_ok) tryCatch({
    sce_file <- path.expand("~/SCE_AMY-n5_tran-etal.rda")
    if (!file.exists(sce_file)) { options(timeout = 1200)
        download.file("https://libd-snrnaseq-pilot.s3.us-east-2.amazonaws.com/SCE_AMY-n5_tran-etal.rda", sce_file, mode = "wb") }
    loaded <- load(sce_file)
    sce <- get(loaded[1])
    sce <- sce[, !(as.character(sce$cellType) %in% c("drop.lowNTx_A", "drop.lowNTx_B"))]
    sce$broad <- sub("_.*", "", as.character(sce$cellType))
    say("Broad cell types in reference:", paste(names(table(sce$broad)), collapse = ", "))
    bulk <- m27$txi$counts
    if (grepl("^ENSG", rownames(sce)[1])) {
        rownames(bulk) <- sub("\\..*", "", rownames(bulk))
    } else {
        sym <- nm$gene_name[match(rownames(bulk), nm$gene_id)]
        keep <- !is.na(sym) & !duplicated(sym)
        bulk <- bulk[keep, ]
        rownames(bulk) <- sym[keep]
    }
    common <- intersect(rownames(bulk), rownames(sce))
    say("Genes shared between bulk and reference:", length(common))
    est <- music_prop(bulk.mtx = round(bulk[common, ]), sc.sce = sce[common, ], clusters = "broad", samples = "donor")
    prop <- as.data.frame(est$Est.prop.weighted)
    prop$group <- ifelse(rownames(prop) %in% scz, "SCZ", "Control")
    write.csv(prop, op("MuSiC_proportions.csv"))
    ct <- setdiff(colnames(prop), "group")
    comp <- do.call(rbind, lapply(ct, function(c) data.frame(cell_type = c,
    control_mean = mean(prop[prop$group == "Control", c]), scz_mean = mean(prop[prop$group == "SCZ", c]),
    p_wilcoxon = wilcox.test(prop[[c]] ~ prop$group)$p.value)))
    write.csv(comp, op("MuSiC_proportions_by_group.csv"), row.names = FALSE)
    say("Cell composition: estimated cell-type proportions by group:")
    print(comp, digits = 3)

    ## DESeq2 adjusted for composition: neurons (Excit+Inhib) and vascular (Endo+Mural) proportions
    pc <- function(pat) rowSums(prop[, grepl(pat, colnames(prop)), drop = FALSE])
    dds_c <- dds
    colData(dds_c)$neuron_z   <- as.numeric(scale(pc("^Excit|^Inhib")[colnames(dds)]))
    colData(dds_c)$vascular_z <- as.numeric(scale(pc("^Endo|^Mural")[colnames(dds)]))
    design(dds_c) <- ~ neuron_z + vascular_z + condition
    dds_c <- DESeq(dds_c, quiet = TRUE)
    rc <- as.data.frame(results(dds_c, name = "condition_schizo_vs_control"))
    rc$gene_name <- nm$gene_name[match(rownames(rc), nm$gene_id)]
    t20c <- merge(res[res$gene_name %in% top20_selected, c("gene_name", "log2FoldChange", "padj")],
              rc[rc$gene_name %in% top20_selected, c("gene_name", "log2FoldChange", "padj")], by = "gene_name", suffixes = c("_orig", "_composition_adj"))
    write.csv(t20c, op("top20_composition_adjusted.csv"), row.names = FALSE)
    say("Cell composition: top 20 after adjusting for neuron + vascular proportions:")
    print(t20c, digits = 3)
    say("Cell composition: still significant:", sum(t20c$padj_composition_adj < 0.05, na.rm = TRUE), "/ 20 | same direction:",
    sum(sign(t20c$log2FoldChange_orig) == sign(t20c$log2FoldChange_composition_adj)), "/ 20")

}, error = function(e) say("Cell composition: deconvolution stopped with error:", conditionMessage(e)))

## Blood contamination markers
bl <- c("HBB", "HBA1", "HBA2")
bid <- res$gene_id[res$gene_name %in% bl]
say("Cell composition: blood markers:")
print(res[res$gene_id %in% bid, c("gene_name", "baseMean", "log2FoldChange", "padj")])
if (length(bid)) {
    blood <- colSums(norm[bid, , drop = FALSE])
    for (g in c("F9", "MYL7", "APOA1", "FOXH1")) {
        gid <- res$gene_id[res$gene_name == g][1]
        ctst <- cor.test(blood, norm[gid, ], method = "spearman")
        say("  blood vs", g, ": Spearman rho =", round(ctst$estimate, 2), "p =", signif(ctst$p.value, 2))
    }
}

## ---------- 6. covariates in the main model ----------
dds_cov <- dds
design(dds_cov) <- ~ Age_z + pH_z + PMI_z + condition
dds_cov <- DESeq(dds_cov, quiet = TRUE)
rv <- as.data.frame(results(dds_cov, name = "condition_schizo_vs_control"))
rv$gene_name <- nm$gene_name[match(rownames(rv), nm$gene_id)]
say("Covariates: with age + pH + PMI in model: DE genes", sum(rv$padj < 0.05, na.rm = TRUE), "(vs 2790) | top 20 significant:",
    sum(rv$padj[rv$gene_name %in% top20_selected] < 0.05, na.rm = TRUE), "/ 20")

## ---------- 7. apeglm shrinkage ----------
ra <- as.data.frame(lfcShrink(dds, coef = "condition_schizo_vs_control", type = "apeglm", quiet = TRUE))
ra$gene_name <- nm$gene_name[match(rownames(ra), nm$gene_id)]
cmp <- merge(res[res$gene_name %in% top20_selected, c("gene_name", "log2FoldChange")], ra[ra$gene_name %in% top20_selected, c("gene_name", "log2FoldChange")],
             by = "gene_name", suffixes = c("_normal", "_apeglm"))
say("apeglm vs normal prior, top 20 (correlation):", round(cor(cmp[, 2], cmp[, 3]), 3),
    "| strict genes with apeglm:", sum(ra$padj < 0.05 & abs(ra$log2FoldChange) > 1, na.rm = TRUE))

## ---------- 8. n = 28 analysis ----------
m28 <- make_dds(ids_28)
r28 <- as.data.frame(results(m28$dds, name = "condition_schizo_vs_control"))
say("n = 28: DE genes", sum(r28$padj < 0.05, na.rm = TRUE), "| strict", sum(r28$padj < 0.05 & abs(r28$log2FoldChange) > 1, na.rm = TRUE))

say("DONE. Files are in", out)

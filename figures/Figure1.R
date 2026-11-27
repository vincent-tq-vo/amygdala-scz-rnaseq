## ============================================================
## FIGURE 1 (run in a fresh R session)
## Color scheme (EnhancedVolcano volcano colors, pheatmap blue-yellow-red heatmap with
## navy/dark-red group bar, enrichplot GO dot plot). KEGG bars: orange = increased, blue = decreased.
## Panels (match the manuscript legend):
##   A volcano: dashed lines at padj = 0.05 and |log2FC| = 1; red = passes both (165 genes);
##     the 19 interpretable selected genes are labeled (APBA1 withdrawn)
##   B heatmap of the 50 most significant of the 165 genes (row z-score, truncated at +/-3);
##     rows labeled for the selected genes and the other genes named in the Results text
##   C GO biological processes, six per direction (universe = tested genes)
##   D gene-level breakdown of eight neuronal KEGG pathways (labels = decreased / increased)
## Needs internet (KEGG pathway gene lists are downloaded).
## Output: ~/Desktop/Figure1/Figure1.png (+ single panels); TIFF made with png_to_tiff.R
## Runtime: ~5 min
## ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(dplyr)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
    library(patchwork)
    library(grid)
})

out_dir <- path.expand("~/Desktop/Figure1")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
op <- function(f) file.path(out_dir, f)

## ---------------- primary DESeq2 model (n = 27) ----------------
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]

txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st  <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(lfcShrink(dds, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
res$gene_id <- rownames(res)
res$gene_name <- nm$gene_name[match(res$gene_id, nm$gene_id)]
miss <- is.na(res$gene_name) | res$gene_name == ""
res$gene_name[miss] <- sub("\\..*$", "", res$gene_id[miss])
sig    <- res[!is.na(res$padj) & res$padj < 0.05, ]
strict <- sig[abs(sig$log2FoldChange) > 1, ]
cat("genes:", nrow(res), "(27943) | padj<0.05:", nrow(sig), "(2790) | strict:", nrow(strict), "(165)\n")

## ---------------- shared style (same in Figure 1 and Figures 2-10) ----------------
## Color scheme (shared by all figures):
##   donor groups: navy = control, dark red = schizophrenia (heatmap bar, donor columns)
##   heatmap: pheatmap default blue-yellow-red (red = higher, blue = lower expression)
##   volcano: EnhancedVolcano colors (grey / green / blue / red)
##   KEGG bars: orange = increased, blue = decreased (same direction as the heatmap), grey = not significant
##   BrainSpan regions: ggplot default palette; amygdala trajectory: dark red line, blue points
group_cols <- c(Control = "#2E5A88", Schizophrenia = "#9B2226")
heat_cols  <- colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100)
col_inc <- "#E36A2A"
col_dec <- "#3A5DB9"
col_ns <- "#A6A6A6"
volc_cols <- c("NS" = "grey30", "Log2 FC" = "forestgreen", "padj" = "royalblue", "padj and log2 FC" = "red2")
th <- theme_classic(base_size = 7, base_family = "sans") + theme(
    text = element_text(colour = "grey15"),
    plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 3)),
    plot.title.position = "plot",
    plot.subtitle = element_text(size = 6, colour = "grey35", hjust = 0),
    axis.title = element_text(size = 6.5), axis.text = element_text(size = 6, colour = "grey20"),
    axis.line = element_line(linewidth = 0.3, colour = "grey30"),
    axis.ticks = element_line(linewidth = 0.3, colour = "grey30"), axis.ticks.length = unit(1.5, "pt"),
    legend.title = element_text(size = 6, face = "bold"), legend.text = element_text(size = 6),
    legend.key.size = unit(0.25, "cm"), legend.background = element_blank(),
    plot.margin = margin(4, 6, 4, 4))

## ---------------- A. volcano ----------------
sel19 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
           "KCNAB1","HAPLN1","PCDHGC5","SPRN","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
v <- res[!is.na(res$padj), ]
v$cat <- factor(ifelse(v$padj < 0.05 & abs(v$log2FoldChange) > 1, "padj and log2 FC",
                ifelse(v$padj < 0.05, "padj", ifelse(abs(v$log2FoldChange) > 1, "Log2 FC", "NS"))),
                c("NS", "Log2 FC", "padj", "padj and log2 FC"))
v <- v[order(v$cat), ]
lab <- v[v$gene_name %in% sel19, ]
stopifnot(nrow(lab) == 19)
cat("red points (padj < 0.05 and |log2FC| > 1):", sum(v$cat == "padj and log2 FC"), "(165)\n")
pA <- ggplot(v, aes(log2FoldChange, -log10(padj), colour = cat)) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    geom_point(size = 0.8, alpha = 0.55, stroke = 0) +
    geom_text_repel(data = lab[lab$log2FoldChange < 0, ], aes(label = gene_name), colour = "black", size = 2,
                    fontface = "italic", nudge_x = -0.55, direction = "y", hjust = 1, segment.size = 0.2,
                    segment.colour = "grey40", max.overlaps = Inf, box.padding = 0.15, min.segment.length = 0, seed = 1) +
    geom_text_repel(data = lab[lab$log2FoldChange > 0, ], aes(label = gene_name), colour = "black", size = 2,
                    fontface = "italic", nudge_x = 0.65, direction = "y", hjust = 0, segment.size = 0.2, force = 2,
                    segment.colour = "grey40", max.overlaps = Inf, box.padding = 0.3, min.segment.length = 0, seed = 1) +
    coord_cartesian(xlim = c(-2.9, 2.9), clip = "on") +
    scale_colour_manual(values = volc_cols, name = NULL, drop = FALSE) +
    labs(title = "Differential expression (n = 27)", x = expression(log[2]*" fold change (schizophrenia vs control)"),
         y = expression(-log[10]*" padj")) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8, alpha = 1))) +
    th + theme(legend.position = "bottom")
ggsave(op("Fig1A_volcano.png"), pA, width = 3.5, height = 3.4, dpi = 300, bg = "white")

## ---------------- B. top-50 heatmap ----------------
nc  <- counts(dds, normalized = TRUE)
top <- strict[order(strict$padj), ][1:50, ]
m   <- t(scale(t(log2(nc[top$gene_id, ] + 1))))
rownames(m) <- make.unique(top$gene_name)
m[m > 3] <- 3
m[m < -3] <- -3
ann <- data.frame(Group = factor(ifelse(ids %in% scz, "Schizophrenia", "Control"), names(group_cols)), row.names = ids)
## label only the genes named in the Results text; the rest stay unlabeled to keep the panel readable
named <- c("KCNAB1", "HAPLN1", "SPRN", "APBA1", "PAPPA2", "PCDHGC5", "PCDHGB5", "FOXH1", "CD160", "APOA1",
           "F9", "FLNA", "PDLIM1", "PLEKHA4", "POLD1", "FOSL1", "SOCS3", "EMP1", "GPRC5A")
ph <- pheatmap(m, annotation_col = ann, annotation_colors = list(Group = group_cols), annotation_names_col = FALSE,
               color = heat_cols, border_color = NA, breaks = seq(-3, 3, length.out = 101),
               legend_breaks = c(-2, -1, 0, 1, 2),
               labels_row = ifelse(rownames(m) %in% named, rownames(m), ""),
               show_colnames = FALSE, cellwidth = 3.4, cellheight = 5.2, fontsize = 6, fontsize_row = 5,
               treeheight_row = 18, treeheight_col = 14, fontfamily = "sans", silent = TRUE)
png(op("Fig1B_heatmap.png"), width = 3.5, height = 4.4, units = "in", res = 300)
grid.draw(ph$gtable)
dev.off()
pB <- wrap_elements(full = ph$gtable) +
    labs(title = "Top 50 genes (row z-score)") + th

## ---------------- C. GO dot plot (universe = tested genes) ----------------
ent <- function(x) unique(suppressMessages(suppressWarnings(bitr(sub("\\..*", "", x), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))$ENTREZID)
uni <- ent(rownames(res))
gl  <- list(Decreased = ent(rownames(sig)[sig$log2FoldChange < 0]), Increased = ent(rownames(sig)[sig$log2FoldChange > 0]))
cat("Entrez-mapped: decreased", length(gl$Decreased), "(761) | increased", length(gl$Increased), "(907)\n")
cc <- compareCluster(gl, fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05)
pC <- dotplot(cc, showCategory = 6, label_format = 36, font.size = 6.5) +
    labs(title = "GO biological processes", x = NULL) +
    theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0), plot.title.position = "plot",
          axis.text.y = element_text(size = 6, colour = "grey15", lineheight = 0.8),
          axis.text.x = element_text(size = 6.5, colour = "grey15"), axis.title.x = element_text(size = 7),
          legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
          legend.key.size = unit(0.3, "cm")) +
    scale_size_continuous(range = c(1.2, 3.8), name = "GeneRatio")
ggsave(op("Fig1C_GO.png"), pC, width = 3.5, height = 3.6, dpi = 300, bg = "white")

## ---------------- D. neuronal KEGG pathways ----------------
neuro <- c(hsa04020 = "Calcium signaling", hsa04360 = "Axon guidance", hsa04728 = "Dopaminergic synapse",
           hsa04724 = "Glutamatergic synapse", hsa04725 = "Cholinergic synapse", hsa04726 = "Serotonergic synapse",
           hsa04727 = "GABAergic synapse", hsa04721 = "Synaptic vesicle cycle")
ks <- download_KEGG("hsa")$KEGGPATHID2EXTID
mp <- suppressWarnings(bitr(unique(sub("\\..*", "", res$gene_id)), "ENSEMBL", "ENTREZID", org.Hs.eg.db))
gt <- data.frame(ENSEMBL = sub("\\..*", "", res$gene_id), padj = res$padj, lfc = res$log2FoldChange) %>%
    inner_join(mp, by = "ENSEMBL") %>% arrange(padj) %>% distinct(ENTREZID, .keep_all = TRUE) %>%
    mutate(Status = case_when(!is.na(padj) & padj < 0.05 & lfc > 0 ~ "Increased",
                              !is.na(padj) & padj < 0.05 & lfc < 0 ~ "Decreased", TRUE ~ "Not significant"))
bd <- do.call(rbind, lapply(names(neuro), function(p) data.frame(Pathway = neuro[[p]],
          Status = gt$Status[gt$ENTREZID %in% ks$to[ks$from == p]]))) %>% count(Pathway, Status, name = "n")
tot <- bd %>% group_by(Pathway) %>% summarise(t = sum(n)) %>% arrange(desc(t))
bd$Pathway <- factor(bd$Pathway, tot$Pathway)
bd$Status  <- factor(bd$Status, c("Not significant", "Increased", "Decreased"))
print(tidyr::pivot_wider(bd, names_from = Status, values_from = n, values_fill = 0))
lab_d <- bd %>% filter(Status != "Not significant") %>% tidyr::pivot_wider(names_from = Status, values_from = n, values_fill = 0) %>%
    left_join(tot, by = "Pathway") %>% mutate(lbl = paste0(Decreased, " / ", Increased))
pD <- ggplot(bd, aes(Pathway, n, fill = Status)) + geom_col(width = 0.7, colour = "white", linewidth = 0.25) +
    geom_text(data = lab_d, aes(Pathway, t + 6, label = lbl), inherit.aes = FALSE, size = 2, colour = "grey20") +
    scale_fill_manual(values = c("Not significant" = col_ns, Increased = col_inc, Decreased = col_dec),
                      breaks = c("Decreased", "Increased", "Not significant"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = "Neuronal KEGG pathways", x = NULL, y = "Number of tested genes") +
    th + theme(legend.position = "top", axis.text.x = element_text(angle = 40, hjust = 1),
               panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey92"))
ggsave(op("Fig1D_KEGG.png"), pD, width = 3.5, height = 3.4, dpi = 300, bg = "white")

## ---------------- assemble ----------------
## Each row is wrapped on its own, so the long GO term labels in C cannot push the volcano (A) to the right.
## Panel letters are set directly on each panel.
tag_th <- theme(plot.tag = element_text(size = 9, face = "bold", family = "sans"))
top_row <- (pA + labs(tag = "A") + tag_th | pB + labs(tag = "B") + tag_th) + plot_layout(widths = c(1.1, 1))
bot_row <- (pC + labs(tag = "C") + tag_th | pD + labs(tag = "D") + tag_th)
fig <- wrap_elements(full = top_row) / wrap_elements(full = bot_row) + plot_layout(heights = c(1.2, 1))
ggsave(op("Figure1.png"),  fig, width = 7.2, height = 9, dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()), op("sessionInfo_figure1.txt"))
cat("\nDONE. Figure 1 is in", out_dir, "\n")

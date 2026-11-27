## ============================================================
## SUPPLEMENTARY FIGURES S1-S3 (run in a fresh R session)
##   S1  PCA of the 27 analyzed samples (500 most variable genes, variance-stabilized counts)
##   S2  Quality control: (A) robust z-scores of the ten QC measures for all 28 samples
##       (|z| > 3 = flagged, from Supplementary Table S1); (B) sample-to-sample distances (n = 27)
##   S3  GO networks for the five most significant terms per direction (same enrichment as
##       Figure 1C and Supplementary Tables S12-S13: universe = tested genes), genes colored by
##       log2 fold change; the three genes with the largest |log2 fold change| in each term are named
## Same colors as the main figures: navy = control, dark red = schizophrenia;
## blue = decreased / lower, red-orange = increased / higher.
## Output: ~/Desktop/Supplementary_Figures/  (PNG, 300 dpi; TIFF made with png_to_tiff.R)
## Runtime: ~5 min. No Excel file needed (the QC z-scores for S2A are written into the script).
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
    library(patchwork)
    library(grid)
    library(igraph)
})
set.seed(1)
out_dir <- path.expand("~/Desktop/Supplementary_Figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
op <- function(f) file.path(out_dir, f)

## ---------------- primary DESeq2 model (n = 27), same as Figure 1 ----------------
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
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]
vsd <- vst(dds, blind = TRUE)
cat("genes:", nrow(res), "(27943) | padj<0.05:", nrow(sig), "(2790)\n")

## ---------------- shared style (same as the main figures) ----------------
group_cols <- c(Control = "#2E5A88", Schizophrenia = "#9B2226")
heat_cols  <- colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100)
col_inc <- "#E36A2A"
col_dec <- "#3A5DB9"
th <- theme_classic(base_size = 7, base_family = "sans") + theme(
    text = element_text(colour = "grey15"),
    plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 3)),
    plot.title.position = "plot",
    axis.title = element_text(size = 6.5), axis.text = element_text(size = 6, colour = "grey20"),
    axis.line = element_line(linewidth = 0.3, colour = "grey30"),
    axis.ticks = element_line(linewidth = 0.3, colour = "grey30"), axis.ticks.length = unit(1.5, "pt"),
    legend.title = element_text(size = 6, face = "bold"), legend.text = element_text(size = 6),
    legend.key.size = unit(0.25, "cm"), legend.background = element_blank(),
    plot.margin = margin(4, 6, 4, 4))
tag_th <- theme(plot.tag = element_text(size = 9, face = "bold", family = "sans"))

## ======================= S1: PCA =======================
pca <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
pca$Group <- factor(ifelse(pca$condition == "schizo", "Schizophrenia", "Control"), names(group_cols))
cat("PCA variance: PC1", pv[1], "% (29) | PC2", pv[2], "% (14)\n")
s1 <- ggplot(pca, aes(PC1, PC2, colour = Group)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey85") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey85") +
    geom_point(size = 1.8) +
    geom_text_repel(aes(label = name), size = 1.7, show.legend = FALSE, max.overlaps = Inf, seed = 1,
                    segment.size = 0.15, segment.colour = "grey60", box.padding = 0.25, point.padding = 0.1,
                    force = 2, min.segment.length = 0.2) +
    scale_colour_manual(values = group_cols, name = NULL) +
    labs(title = "Principal component analysis (n = 27)",
         x = paste0("PC1 (", pv[1], "% of variance)"), y = paste0("PC2 (", pv[2], "% of variance)")) +
    th + theme(legend.position = "top", legend.justification = "left")
ggsave(op("FigureS1_PCA.png"),  s1, width = 3.5, height = 3.2, dpi = 300, bg = "white")

## ======================= S2: quality control =======================
## (A) robust z-scores of the ten QC measures (Supplementary Table S1, all 28 samples)
## robust z-scores from Supplementary Table S1 (All_Tables.xlsx, sheet S1_QC_panel), written into the script
## so that this figure does not depend on which copy of the Excel file is on this computer
qc_csv <- "Sample,Group,Library size,Genes detected,Mean correlation,RLE spread,Mean distance,Cooks distance,Mitochondrial fraction,Top-100 gene share,Mapping rate,PCA Mahalanobis,Checks failed
SRR5361461,Schizophrenia,0.56,-1.39,-3.55,1.98,2.87,4.11,2.874,2.87,-1.18,6.64,3
SRR5361462,Schizophrenia,0.34,-0.03,-1.61,1.42,1.53,5.04,-0.72,-0.75,1.27,4.12,2
SRR5361465,Schizophrenia,-0.32,-1.83,-3.62,2.21,2.84,5.39,1.61,2.01,-1.00,0.88,2
SRR5361431,Control,3.06,1.86,-0.30,0.68,0.33,-0.01,-1.07,-1.17,-1.12,-0.03,1
SRR5361447,Schizophrenia,-1.02,-3.36,-2.25,1.25,1.80,1.49,3.003,2.92,1.02,0.06,2
SRR5361453,Schizophrenia,0.73,0.50,-0.28,-0.40,0.20,1.28,0.60,0.66,0.37,5.23,1
SRR5361428,Control,-0.21,-0.55,0.86,-0.42,-0.84,-0.80,-0.47,-0.40,-0.38,-0.42,0
SRR5361430,Control,-0.67,-1.80,0.07,0.41,-0.05,0.01,0.65,1.00,-0.66,-0.66,0
SRR5361432,Control,-0.52,-2.11,-0.90,1.07,0.76,0.06,1.51,1.87,-0.84,0.02,0
SRR5361437,Control,-0.45,-0.39,1.25,-1.18,-1.31,-0.81,-0.14,-0.01,0.54,-0.82,0
SRR5361438,Control,-0.37,-0.53,-0.18,0.27,0.10,-0.43,-0.91,-0.88,0.36,0.72,0
SRR5361443,Control,1.31,0.97,0.66,-0.77,-0.66,-0.43,0.26,0.20,0.88,-0.37,0
SRR5361444,Control,0.91,0.49,0.64,-0.67,-0.63,-0.65,-0.08,-0.04,1.21,-0.69,0
SRR5361445,Schizophrenia,-0.72,-1.32,-0.13,0.51,0.07,0.45,0.81,1.01,-0.26,-0.91,0
SRR5361448,Control,0.59,1.02,0.69,-1.09,-0.74,-0.61,-0.57,-0.64,-0.05,0.25,0
SRR5361449,Schizophrenia,-0.82,-1.01,-0.62,0.67,0.52,0.73,0.29,0.50,-1.80,-0.50,0
SRR5361450,Control,-0.02,0.75,0.96,-0.76,-0.98,-0.57,-0.60,-0.69,-2.31,-0.54,0
SRR5361451,Schizophrenia,-0.69,-0.43,-0.36,0.45,0.23,0.36,0.52,0.52,-1.09,-0.02,0
SRR5361452,Control,1.77,1.21,0.58,-0.40,-0.55,-0.45,-0.31,-0.32,1.38,1.48,0
SRR5361455,Schizophrenia,1.27,0.42,0.31,-0.62,-0.33,0.62,0.97,0.94,0.68,-0.27,0
SRR5361456,Control,0.29,0.60,0.71,-0.71,-0.72,-0.49,0.00,-0.15,0.03,0.20,0
SRR5361458,Schizophrenia,-1.03,-2.55,-1.71,1.41,1.52,1.58,1.52,1.53,0.49,1.41,0
SRR5361459,Control,0.02,0.03,1.11,-0.94,-1.16,-0.78,0.00,0.01,-0.05,-0.74,0
SRR5361460,Control,0.90,0.55,0.47,-0.43,-0.44,-0.70,-0.40,-0.44,0.85,2.58,0
SRR5361463,Control,-0.84,-1.04,0.49,-0.07,-0.54,-0.77,-0.70,-0.82,0.03,-0.49,0
SRR5361466,Schizophrenia,0.28,0.14,-0.07,0.07,0.05,0.41,0.70,0.62,-0.67,0.79,0
SRR5361467,Control,-0.15,0.13,1.03,-0.72,-1.07,-0.77,-0.78,-0.85,0.57,-0.62,0
SRR5361468,Control,0.68,0.49,-0.69,0.62,0.69,1.34,-0.86,-0.31,-0.03,1.95,0"
qc <- read.csv(text = qc_csv, check.names = FALSE)
names(qc)[names(qc) == "Cooks distance"] <- "Cook's distance"
meas <- c("Library size", "Genes detected", "Mean correlation", "RLE spread", "Mean distance",
          "Cook's distance", "Mitochondrial fraction", "Top-100 gene share", "Mapping rate", "PCA Mahalanobis")
stopifnot(all(meas %in% names(qc)), nrow(qc) == 28, !anyNA(qc[meas]))
zmat <- sapply(meas, function(m) qc[[m]])
rownames(zmat) <- qc$Sample
qc$Group <- factor(qc$Group, names(group_cols))
ord <- order(qc$Group, -qc[["Checks failed"]], qc$Sample)
zl <- data.frame(Sample = rep(qc$Sample, length(meas)), Measure = rep(meas, each = nrow(qc)),
                 z = as.vector(zmat), Group = rep(qc$Group, length(meas)))
zl$Sample  <- factor(zl$Sample, rev(qc$Sample[ord]))
zl$Measure <- factor(zl$Measure, meas)
zl$flag    <- abs(zl$z) > 3
s2a <- ggplot(zl, aes(Measure, Sample, fill = pmax(pmin(z, 4), -4))) +
    geom_tile(colour = "grey85", linewidth = 0.2) +
    geom_tile(data = zl[zl$flag, ], colour = "black", linewidth = 0.6, fill = NA) +
    geom_text(data = zl[zl$flag, ], aes(label = sprintf("%.1f", z)), size = 1.7, colour = "white", fontface = "bold") +
    facet_grid(Group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ## same blue-yellow-red palette, with the pale centre kept narrow so |z| of 1-2 is already clearly coloured
    ## and |z| > 3 (flagged) is deep red / deep blue
    scale_fill_gradientn(colours = rev(RColorBrewer::brewer.pal(11, "RdYlBu")),
                         values = scales::rescale(c(-4, -3, -2, -1.2, -0.5, 0, 0.5, 1.2, 2, 3, 4)),
                         limits = c(-4, 4), breaks = c(-3, 0, 3), name = "Robust z",
                         guide = guide_colourbar(barwidth = unit(3, "cm"), barheight = unit(0.22, "cm"), title.vjust = 0.8)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(labels = function(x) ifelse(x == "SRR5361461", "SRR5361461 (excluded)", x)) +
    labs(title = "Quality-control measures (all 28 samples)", x = NULL, y = NULL) +
    th + theme(axis.text.x = element_text(angle = 45, hjust = 0, size = 5.5),
               axis.text.y = element_text(size = 5.5), axis.line = element_blank(), axis.ticks = element_blank(),
               strip.background = element_blank(), strip.text.y.left = element_text(size = 6, face = "bold", angle = 90), strip.placement = "outside",
               panel.spacing = unit(2, "pt"), legend.position = "bottom",
               legend.key.width = unit(0.6, "cm"), legend.key.height = unit(0.2, "cm"),
               plot.margin = margin(4, 22, 4, 4))

## (B) sample-to-sample distances, analyzed samples (n = 27)
sd_dist <- dist(t(assay(vsd)))
## order: controls then schizophrenia, hierarchical clustering within each group.
## Colours: pheatmap default palette (blue = similar, red = different).
## The colour range spans the 2nd-98th percentile of the between-sample distances so that differences are
## visible; the diagonal (a sample with itself, distance 0) and any value outside the range take the end colours.
dmat <- as.matrix(sd_dist)
grp  <- setNames(factor(ifelse(ids %in% scz, "Schizophrenia", "Control"), names(group_cols)), ids)
ord_s <- unlist(lapply(levels(grp), function(gname) {
    s <- names(grp)[grp == gname]
    s[hclust(as.dist(dmat[s, s]), method = "average")$order] }))
dm <- dmat[ord_s, ord_s]
n_ctl <- sum(grp == "Control")
n_all <- nrow(dm)
offd  <- dm[upper.tri(dm)]
d_lim <- unname(quantile(offd, c(0.02, 0.98)))
dl <- data.frame(S1 = factor(rep(rownames(dm), ncol(dm)), rownames(dm)),
                 S2 = factor(rep(colnames(dm), each = nrow(dm)), rev(colnames(dm))), d = as.vector(dm))
w_cc <- dmat[grp == "Control", grp == "Control"]
w_ss <- dmat[grp == "Schizophrenia", grp == "Schizophrenia"]
cat("mean distance: within control", round(mean(w_cc[upper.tri(w_cc)]), 1),
    "| within schizophrenia", round(mean(w_ss[upper.tri(w_ss)]), 1),
    "| between groups", round(mean(dmat[grp == "Control", grp == "Schizophrenia"]), 1), "\n")
gb <- data.frame(pos = seq_len(n_all), Group = grp[rownames(dm)])
s2b <- ggplot(dl, aes(as.integer(S1), as.integer(S2), fill = d)) +   # S2 levels are already reversed: first sample on top
    geom_tile(colour = "white", linewidth = 0.12) +
    ## group bars (top and left), same navy / dark red as everywhere else
    geom_tile(data = gb, aes(x = pos, y = n_all + 1.2, fill = NULL, colour = NULL), fill = group_cols[as.character(gb$Group)],
              height = 0.9, inherit.aes = FALSE) +
    geom_tile(data = gb, aes(x = -0.2, y = n_all + 1 - pos, fill = NULL, colour = NULL), fill = group_cols[as.character(gb$Group)],
              width = 0.9, inherit.aes = FALSE) +
    ## white lines separating the control and schizophrenia blocks
    annotate("segment", x = n_ctl + 0.5, xend = n_ctl + 0.5, y = 0.5, yend = n_all + 0.5, colour = "white", linewidth = 1) +
    annotate("segment", x = 0.5, xend = n_all + 0.5, y = n_all - n_ctl + 0.5, yend = n_all - n_ctl + 0.5, colour = "white", linewidth = 1) +
    annotate("text", x = n_ctl / 2 + 0.5, y = n_all + 2.3, label = "Control", size = 2.1, fontface = "bold", colour = group_cols[["Control"]]) +
    annotate("text", x = n_ctl + (n_all - n_ctl) / 2 + 0.5, y = n_all + 2.3, label = "Schizophrenia", size = 2.1,
             fontface = "bold", colour = group_cols[["Schizophrenia"]]) +
    scale_fill_gradientn(colours = heat_cols, limits = d_lim, oob = scales::squish, name = "Euclidean distance",
                         guide = guide_colourbar(barwidth = unit(3, "cm"), barheight = unit(0.22, "cm"), title.vjust = 0.8)) +
    scale_x_continuous(breaks = seq_len(n_all), labels = rownames(dm), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_len(n_all), labels = rev(rownames(dm)), expand = c(0, 0)) +
    coord_fixed(clip = "off", xlim = c(-0.7, n_all + 0.5), ylim = c(0.5, n_all + 2.8)) +
    labs(title = "Sample-to-sample distances (n = 27)", x = NULL, y = NULL) + th +
    theme(axis.text.x = element_text(size = 4.6, angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = 4.6), axis.ticks = element_blank(), axis.line = element_blank(),
          legend.position = "bottom", legend.title = element_text(size = 6, face = "bold"),
          plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 3)),
          plot.title.position = "panel")
stopifnot(all(dl$d[as.integer(dl$S1) == (n_all + 1 - as.integer(dl$S2))] == 0))   # diagonal runs top-left to bottom-right

s2 <- (s2a + labs(tag = "A") + tag_th | wrap_elements(full = s2b) + labs(tag = "B") + tag_th) + plot_layout(widths = c(1, 1.1))
ggsave(op("FigureS2_QC.png"),  s2, width = 7.2, height = 3.9, dpi = 300, bg = "white")

## ======================= S3: GO networks =======================
ent <- function(x) unique(suppressMessages(suppressWarnings(bitr(sub("\\..*", "", x), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))$ENTREZID)
uni <- ent(rownames(res))
gl  <- list(Decreased = ent(rownames(sig)[sig$log2FoldChange < 0]), Increased = ent(rownames(sig)[sig$log2FoldChange > 0]))
cc  <- compareCluster(gl, fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05)
cc  <- setReadable(cc, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
go  <- as.data.frame(cc)
## log2 fold change per gene symbol: symbols from org.Hs.eg.db (the symbols setReadable() puts in geneID),
## falling back to the GENCODE name; largest |log2FC| if a symbol maps to several genes
sym <- suppressMessages(suppressWarnings(bitr(sub("\\..*", "", res$gene_id), "ENSEMBL", "SYMBOL", org.Hs.eg.db)))
fc <- rbind(data.frame(gene_name = sym$SYMBOL, log2FoldChange = res$log2FoldChange[match(sym$ENSEMBL, sub("\\..*", "", res$gene_id))]),
            data.frame(gene_name = res$gene_name, log2FoldChange = res$log2FoldChange)) %>%
    filter(!is.na(gene_name), !is.na(log2FoldChange)) %>% group_by(gene_name) %>%
    slice_max(abs(log2FoldChange), n = 1, with_ties = FALSE) %>% ungroup()
top5_counts <- unlist(lapply(c("Decreased", "Increased"), function(d) head(go$Count[go$Cluster == d][order(go$p.adjust[go$Cluster == d])], 5)))
size_lim <- range(top5_counts)

go_net <- function(direction, title, n_cat = 5) {
    df <- go %>% filter(Cluster == direction) %>% arrange(p.adjust) %>% head(n_cat)
    gs <- setNames(lapply(strsplit(df$geneID, "/"), unique), df$Description)
    ## order terms so that terms sharing the most genes are neighbours on the circle
    jac <- outer(seq_along(gs), seq_along(gs), Vectorize(function(i, j)
        length(intersect(gs[[i]], gs[[j]])) / length(union(gs[[i]], gs[[j]]))))
    ord_t <- 1
    while (length(ord_t) < length(gs)) {
        left <- setdiff(seq_along(gs), ord_t)
        ord_t <- c(ord_t, left[which.max(jac[tail(ord_t, 1), left])])
    }
    gs <- gs[ord_t]
    df <- df[ord_t, ]
    nt <- length(gs)
    R <- 10
    ang <- pi / 2 - 2 * pi * (seq_len(nt) - 1) / nt
    tn <- data.frame(name = names(gs), x = R * cos(ang), y = R * sin(ang), Count = df$Count)
    ## genes grouped by the exact set of terms they belong to; each group is drawn as a compact disc
    ## (sunflower packing, largest |log2FC| in the centre). Genes in one term sit just outside that term;
    ## genes shared by several terms sit between those terms.
    memb <- stack(gs)
    names(memb) <- c("gene", "term")
    key <- tapply(as.character(memb$term), memb$gene, function(v) paste(sort(match(v, names(gs))), collapse = "-"))
    gn <- data.frame(name = names(key), key = as.vector(key))
    gn$lfc <- fc$log2FoldChange[match(gn$name, fc$gene_name)]
    sp <- 0.62
    golden <- pi * (3 - sqrt(5))
    pos <- do.call(rbind, lapply(split(gn, gn$key), function(d) {
        tt <- as.integer(strsplit(d$key[1], "-")[[1]])
        d <- d[order(-abs(d$lfc)), ]
        k <- seq_len(nrow(d)) - 1
        rad <- sp * sqrt(k + 0.5)
        disc_r <- sp * sqrt(nrow(d))
        if (length(tt) == 1) {      # outward from its term
            ux <- cos(ang[tt])
            uy <- sin(ang[tt])
            cx <- tn$x[tt] + ux * (disc_r + 1.6)
            cy <- tn$y[tt] + uy * (disc_r + 1.6)
        } else {                    # between its terms, pulled slightly toward the centre
            cx <- mean(tn$x[tt]) * 0.78
            cy <- mean(tn$y[tt]) * 0.78
        }
        data.frame(d, x = cx + rad * cos(k * golden), y = cy + rad * sin(k * golden), cx = cx, cy = cy)
    }))
    ## shared-gene discs that land on top of each other are pushed apart
    cen <- unique(pos[, c("key", "cx", "cy")])
    cen$r <- sp * sqrt(table(pos$key)[cen$key]) + 0.5
    for (it in 1:200) for (i in seq_len(nrow(cen))) for (j in seq_len(nrow(cen))) if (i < j) {
        dx <- cen$cx[j] - cen$cx[i]
        dy <- cen$cy[j] - cen$cy[i]
        dd <- sqrt(dx^2 + dy^2)
        need <- cen$r[i] + cen$r[j]
        if (dd < need) { if (dd < 1e-6) { dx <- 1
                dy <- 0
                dd <- 1 }
            sh <- (need - dd) / 2
            cen$cx[i] <- cen$cx[i] - sh * dx / dd
            cen$cy[i] <- cen$cy[i] - sh * dy / dd
            cen$cx[j] <- cen$cx[j] + sh * dx / dd
            cen$cy[j] <- cen$cy[j] + sh * dy / dd }
    }
    m <- match(pos$key, cen$key)
    pos$x <- pos$x - pos$cx + cen$cx[m]
    pos$y <- pos$y - pos$cy + cen$cy[m]
    e <- merge(memb, pos[, c("name", "x", "y")], by.x = "gene", by.y = "name")
    e$xend <- tn$x[match(e$term, tn$name)]
    e$yend <- tn$y[match(e$term, tn$name)]
    ## labels: term names pushed outward; the three genes with the largest |log2FC| per term;
    ## every other gene gets an empty label so labels stay off the dots
    top_fc <- unique(unlist(lapply(gs, function(v) head(v[order(-abs(fc$log2FoldChange[match(v, fc$gene_name)]))], 3))))
    named <- pos$name %in% top_fc
    tn$label <- sapply(tn$name, function(z) paste(strwrap(z, 24), collapse = "\n"))
    labs_all <- rbind(
        data.frame(x = tn$x, y = tn$y, label = tn$label, face = "bold", nx = -2.2 * cos(ang), ny = -2.2 * sin(ang)),
        data.frame(x = pos$x[named], y = pos$y[named], label = pos$name[named], face = "italic", nx = 0, ny = 0),
        data.frame(x = pos$x[!named], y = pos$y[!named], label = "", face = "plain", nx = 0, ny = 0))
    ggplot() +
        geom_curve(data = e, aes(x, y, xend = xend, yend = yend), colour = "grey45", alpha = 0.3,
                   linewidth = 0.2, curvature = 0.12) +
        geom_point(data = pos, aes(x, y, fill = lfc), shape = 21, colour = "grey15", stroke = 0.25, size = 2.1) +
        geom_point(data = tn, aes(x, y, size = Count), shape = 21, fill = "#C99A4B", colour = "grey15", stroke = 0.4) +
        geom_text_repel(data = labs_all, aes(x, y, label = label, fontface = face), size = 1.9, lineheight = 0.85,
                        colour = "grey10", nudge_x = labs_all$nx, nudge_y = labs_all$ny, bg.color = "white",
                        bg.r = 0.12, box.padding = 0.22, point.padding = 0.12, max.overlaps = Inf,
                        min.segment.length = 0, segment.size = 0.2, segment.colour = "grey40", force = 2,
                        max.time = 3, max.iter = 50000, seed = 1) +
        ## saturated from small changes upward: every differentially expressed gene is clearly blue or orange
        scale_fill_gradientn(colours = c("#162F7A", col_dec, "#8FA6E6", "#EDEDED", "#F5A26B", col_inc, "#9E2F06"),
                             values = scales::rescale(c(-1.25, -0.6, -0.15, 0, 0.15, 0.6, 1.25)), limits = c(-1.25, 1.25),
                             breaks = c(-1, 0, 1), oob = scales::squish,   # values beyond +/-1.25 shown at the end colour
                             name = expression(log[2]*" fold change")) +
        scale_size_continuous(range = c(3, 7), limits = size_lim, name = "Genes in term") +
        coord_equal(clip = "off") +
        scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.1)) +
        labs(title = title) + theme_void(base_size = 7) +
        theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 3)),
              legend.title = element_text(size = 6, face = "bold"), legend.text = element_text(size = 6),
              legend.key.size = unit(0.25, "cm"), plot.margin = margin(4, 6, 4, 4))
}
s3 <- (go_net("Decreased", "Decreased in schizophrenia") + labs(tag = "A") + tag_th |
       go_net("Increased", "Increased in schizophrenia") + labs(tag = "B") + tag_th) +
      plot_layout(guides = "collect") & theme(legend.position = "bottom") &
      guides(fill = guide_colourbar(barwidth = unit(3, "cm"), barheight = unit(0.25, "cm"), title.vjust = 0.8))
ggsave(op("FigureS3_GO_networks.png"),  s3, width = 7.2, height = 4.4, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), op("sessionInfo_supplementary_figures.txt"))
cat("\nDONE. Supplementary figures are in", out_dir, "\n")

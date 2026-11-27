## ============================================================
## FIGURES 2-10 (run in a fresh R session)
## One figure per gene group in the manuscript (Figure 2 = KCNAB1/SPRN/GPR75, ..., Figure 10 = POLD1).
## Each row is one gene; four columns:
##   1. donor column: log2 normalized count in every donor of this cohort (navy = control,
##      dark red = schizophrenia), boxes = median and IQR, whiskers = most
##      extreme values within 1.5 x IQR of the box, shrunken log2FC and padj from the primary DESeq2 model printed above the
##      panel; bracket and asterisks give the same padj
##      (* < 0.05, ** < 0.01, *** < 0.001, **** < 0.0001)
##   2. Tran et al. (2021) single-nucleus amygdala: logcounts per cell type, points colored by donor
##   3. BrainSpan, six regions: donor-averaged log2(RPKM + 1) with a linear fit per region
##   4. BrainSpan amygdala: LOESS fit with 95% confidence band
## Dashed line in columns 3-4 = birth (280 post-conception days).
## APBA1 is not plotted (withdrawn as a quantification artifact).
## Output: ~/Desktop/Figures_2_to_10/  (PNG, 180 mm wide, 300 dpi; TIFF made with png_to_tiff.R)
## Runtime: ~5 min (DESeq2 + loading the single-nucleus file)
## ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(ggplot2)
    library(dplyr)
    library(SingleCellExperiment)
    library(patchwork)
})

set.seed(1)   # makes the jittered points identical on every run
out_dir <- path.expand("~/Desktop/Figures_2_to_10")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------- figure list (matches the manuscript) ----------------
figures <- list(
    list(num = 2,  name = "Neuronal_ion_signaling",   genes = c("KCNAB1", "SPRN", "GPR75")),
    list(num = 3,  name = "Cell_adhesion_ECM",        genes = c("HAPLN1", "PCDHGC5", "PCDHGB5", "PCDHGA1")),
    list(num = 4,  name = "Growth_factor_regulation", genes = c("PAPPA2")),
    list(num = 5,  name = "Cytoskeleton",             genes = c("FLNA", "PDLIM1", "TUBB2A")),
    list(num = 6,  name = "Immune",                   genes = c("CD160")),
    list(num = 7,  name = "Liver_heart_associated",   genes = c("F9", "MYL7")),
    list(num = 8,  name = "Metabolic",                genes = c("APOA1", "NNMT")),
    list(num = 9,  name = "Developmental_WNT",        genes = c("FOXH1", "PLEKHA4")),
    list(num = 10, name = "DNA_replication",          genes = c("POLD1"))
)

## ---------------- 1. primary DESeq2 model (n = 27) ----------------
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
res$gene_name <- nm$gene_name[match(rownames(res), nm$gene_id)]
norm <- counts(dds, normalized = TRUE)
cat("genes tested:", nrow(res), "(reported: 27943)\n")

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
th_base <- theme_classic(base_size = 7, base_family = "sans") + theme(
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

## ---------------- 2. BrainSpan ----------------
unzip_dir <- "~/Desktop/CSVs/genes_matrix_csv"
expr      <- read.csv(file.path(unzip_dir, "expression_matrix.csv"), header = FALSE)
rows_meta <- read.csv(file.path(unzip_dir, "rows_metadata.csv"))
cols_meta <- read.csv(file.path(unzip_dir, "columns_metadata.csv"))
expr <- expr[, -1]
colnames(expr) <- cols_meta$column_num
expr$gene_symbol <- rows_meta$gene_symbol

age_to_pcd <- function(a) { n <- as.numeric(gsub("[^0-9.]", "", a))
    if (grepl("pcw", a)) return(n * 7)
    if (grepl("mos", a)) return(280 + n * 30.44)
    if (grepl("yrs", a)) return(280 + n * 365.25)
    NA }
region_map <- c(
    "occipital neocortex"="NCX","parietal neocortex"="NCX","temporal neocortex"="NCX",
    "primary motor-sensory cortex (samples)"="NCX","dorsolateral prefrontal cortex"="NCX",
    "ventrolateral prefrontal cortex"="NCX","orbital frontal cortex"="NCX",
    "anterior (rostral) cingulate (medial prefrontal) cortex"="NCX",
    "primary motor cortex (area M1, area 4)"="NCX",
    "primary somatosensory cortex (area S1, areas 3,1,2)"="NCX",
    "primary visual cortex (striate cortex, area V1/17)"="NCX","primary auditory cortex (core)"="NCX",
    "posterior (caudal) superior temporal cortex (area 22c)"="NCX",
    "inferolateral temporal cortex (area TEv, area 20)"="NCX",
    "posteroventral (inferior) parietal cortex"="NCX",
    "hippocampus (hippocampal formation)"="HIPPO","striatum"="STR",
    "mediodorsal nucleus of thalamus"="MD","dorsal thalamus"="MD",
    "amygdaloid complex"="AMY","cerebellar cortex"="CBC","cerebellum"="CBC")
region_full <- c(AMY = "Amygdala", CBC = "Cerebellar cortex", HIPPO = "Hippocampus",
                 MD = "Mediodorsal thalamus", NCX = "Neocortex", STR = "Striatum")
## BrainSpan regions: ggplot default palette
region_cols <- c(Amygdala = "#F8766D", "Cerebellar cortex" = "#B79F00", Hippocampus = "#00BA38",
                 "Mediodorsal thalamus" = "#00BFC4", Neocortex = "#619CFF", Striatum = "#F564E3")
region_lty  <- setNames(rep("solid", 6), names(region_cols))
cols_meta$region <- region_map[cols_meta$structure_name]
cols_meta$pcd    <- sapply(cols_meta$age, age_to_pcd)
meta_region <- cols_meta[!is.na(cols_meta$region), ]
meta_region$region_full <- factor(region_full[meta_region$region], levels = region_full)
meta_amy <- cols_meta[cols_meta$structure_name == "amygdaloid complex", ]
bs_vals <- function(g, cn) colMeans(expr[expr$gene_symbol == g, as.character(cn), drop = FALSE])

## ---------------- 3. Tran et al. single-nucleus amygdala ----------------
sce_file <- "~/SCE_AMY-n5_tran-etal.rda"
if (!file.exists(sce_file)) { options(timeout = 1200)
    download.file("https://libd-snrnaseq-pilot.s3.us-east-2.amazonaws.com/SCE_AMY-n5_tran-etal.rda",
                  sce_file, mode = "wb", method = "libcurl") }
sce <- get(load(sce_file)[1])
sce <- sce[, !(as.character(sce$cellType) %in% c("drop.lowNTx_A", "drop.lowNTx_B"))]
sce$cellType <- droplevels(factor(sce$cellType))
sce$donor <- factor(sce$donor)
n_nuclei <- ncol(sce)
donor_cols <- setNames(c("#377EB8", "#FF7F00", "#4DAF4A", "#E41A1C", "#984EA3")[seq_len(nlevels(sce$donor))],
                       levels(sce$donor))
cat("nuclei:", n_nuclei, "(reported: 14039) | cell types:", nlevels(sce$cellType), "(reported: 19)\n")

## ---------------- 4. panels ----------------
x_lab <- expression("Post-conception days ("*log[10]*" scale)")
y_bs  <- expression(log[2]*"(RPKM + 1)")
pcd_breaks <- c(100, 280, 1000, 3000, 10000)
pcd_scale  <- scale_x_log10(breaks = pcd_breaks,
    labels = ifelse(pcd_breaks == 280, "Birth", ifelse(pcd_breaks >= 1000, paste0(pcd_breaks / 1000, "k"), pcd_breaks)))
th <- th_base + theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 2)),
                      axis.text.x = element_text(angle = 45, hjust = 1))
## panel title: gene name in bold italic, the rest in bold
ttl <- function(g, s = "") if (s == "") bquote(bolditalic(.(g))) else bquote(bolditalic(.(g)) * bold(.(s)))

msg_panel <- function(title, msg) ggplot() + annotate("text", x = .5, y = .5, label = msg, size = 2.2, colour = "grey30") +
    xlim(0, 1) + ylim(0, 1) + labs(title = title, x = NULL, y = NULL) + th +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())

fmt_p <- function(p) if (p < 0.01) sprintf("%.1e", p) else sprintf("%.3f", p)

## significance stars from the primary-model padj (DESeq2 Wald test, Benjamini-Hochberg)
p_stars <- function(p) if (is.na(p)) "n.s." else if (p < 1e-4) "****" else if (p < 1e-3) "***" else
    if (p < 0.01) "**" else if (p < 0.05) "*" else "n.s."

donor_panel <- function(g) {
    gid <- rownames(res)[which(res$gene_name == g)][1]
    df <- data.frame(y = log2(norm[gid, ] + 1),
                     Group = factor(ifelse(colnames(norm) %in% scz, "Schizophrenia", "Control"), names(group_cols)))
    ## bracket between the two groups, just above the highest point
    rng <- diff(range(df$y))
    top <- max(df$y)
    y_bar <- top + 0.08 * rng
    tick <- 0.04 * rng
    ggplot(df, aes(Group, y)) +
        ## whisker caps; whiskers reach the most extreme values within 1.5 x IQR of the box
        stat_boxplot(geom = "errorbar", width = 0.2, linewidth = 0.3, colour = "grey45") +
        geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3, fill = NA, colour = "grey45") +
        geom_jitter(aes(fill = Group), width = 0.1, height = 0, size = 1.2, shape = 21, colour = "black",
                    stroke = 0.2, alpha = 0.95) +
        annotate("segment", x = 1, xend = 2, y = y_bar, yend = y_bar, linewidth = 0.3, colour = "grey15") +
        annotate("segment", x = c(1, 2), xend = c(1, 2), y = y_bar, yend = y_bar - tick, linewidth = 0.3, colour = "grey15") +
        annotate("text", x = 1.5, y = y_bar + 0.025 * rng, label = p_stars(res[gid, "padj"]),
                 vjust = 0.2, size = 5, colour = "grey15") +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
        scale_fill_manual(values = group_cols, guide = "none") +
        scale_x_discrete(labels = c(paste0("Ctrl\n(n=", sum(df$Group == "Control"), ")"),
                                    paste0("SCZ\n(n=", sum(df$Group == "Schizophrenia"), ")"))) +
        labs(title = ttl(g), subtitle = paste0("log2FC ", sprintf("%.2f", res[gid, "log2FoldChange"]),
                                          "\npadj ", fmt_p(res[gid, "padj"])),
             x = NULL, y = expression(log[2]*" normalized count")) +
        th + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
}

violin_panel <- function(g) {
    if (!(g %in% rownames(sce))) return(msg_panel(ttl(g, ", amygdala nuclei"), "Not in Tran et al.\ndataset"))
    v <- as.numeric(logcounts(sce)[g, ])
    if (sum(counts(sce)[g, ]) == 0) return(msg_panel(ttl(g, ", amygdala nuclei"),
        paste0("Not detected\n(0 counts in all\n", format(n_nuclei, big.mark = ","), " nuclei)")))
    df <- data.frame(y = v, cellType = sce$cellType, Donor = sce$donor)
    ggplot(df, aes(cellType, y)) +
        geom_violin(scale = "width", fill = NA, colour = "grey45", linewidth = 0.3) +
        geom_jitter(aes(colour = Donor), width = 0.25, height = 0, size = 0.25, alpha = 0.55, shape = 16) +
        scale_colour_manual(values = donor_cols) +
        guides(colour = guide_legend(nrow = 1, title.position = "top", override.aes = list(size = 2, alpha = 1))) +
        labs(title = ttl(g, ", amygdala nuclei"), x = NULL, y = "Expression (logcounts)") +
        th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5))
}

region_panel <- function(g) {
    if (!(g %in% expr$gene_symbol)) return(msg_panel(ttl(g, ", all regions"), "Not in BrainSpan\nannotation"))
    df <- data.frame(y = log2(bs_vals(g, meta_region$column_num) + 1), donor = meta_region$donor_id,
                     Region = meta_region$region_full, pcd = meta_region$pcd) %>%
        group_by(donor, Region) %>% summarise(y = mean(y), pcd = dplyr::first(pcd), .groups = "drop")
    ggplot(df, aes(pcd, y, colour = Region, linetype = Region)) +
        geom_vline(xintercept = 280, linetype = "22", linewidth = 0.25, colour = "grey60") +
        geom_point(alpha = 0.45, size = 0.5, shape = 16, show.legend = FALSE) +
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) +
        scale_colour_manual(values = region_cols, name = "Brain region") +
        scale_linetype_manual(values = region_lty, name = "Brain region") + pcd_scale +
        guides(colour   = guide_legend(nrow = 1, title.position = "left", override.aes = list(linewidth = 0.9)),
               linetype = guide_legend(nrow = 1, title.position = "left")) +   # merged with the colour legend
        ## log2(RPKM + 1) cannot be negative: fitted values below 0 are drawn at 0
        scale_y_continuous(limits = c(0, NA), oob = scales::squish) +
        labs(title = ttl(g, ", all regions"), x = x_lab, y = y_bs) + th + theme(legend.key.width = unit(0.45, "cm"), legend.spacing.x = unit(1.5, "pt"))
}

amygdala_panel <- function(g) {
    if (!(g %in% expr$gene_symbol)) return(msg_panel(ttl(g, ", amygdala"), "Not in BrainSpan\nannotation"))
    df <- data.frame(RPKM = bs_vals(g, meta_amy$column_num), pcd = meta_amy$pcd)
    ggplot(df, aes(pcd, log2(RPKM + 1))) +
        geom_vline(xintercept = 280, linetype = "22", linewidth = 0.25, colour = "grey60") +
        geom_point(alpha = 0.75, colour = "#4A6FA5", size = 0.8, shape = 16) +
        geom_smooth(method = "loess", formula = y ~ x, se = TRUE, linewidth = 0.7,
                    colour = "#8B0000", fill = "#8B0000", alpha = 0.15) +
        ## log2(RPKM + 1) cannot be negative: the LOESS curve and band are not drawn below 0
        scale_y_continuous(limits = c(0, NA), oob = scales::squish) +
        pcd_scale + labs(title = ttl(g, ", amygdala"), x = x_lab, y = y_bs) + th
}

## ---------------- 5. build figures ----------------
has_violin <- function(g) g %in% rownames(sce) && sum(counts(sce)[g, ]) > 0
in_bs      <- function(g) g %in% expr$gene_symbol
widths     <- c(1.0, 2.0, 2.1, 2.1)

stopifnot(all(unlist(lapply(figures, `[[`, "genes")) %in% res$gene_name))
cat("donors:", sum(!ids %in% scz), "control +", sum(ids %in% scz), "schizophrenia (reported: 17 + 10)\n")
for (f in figures) {
    panels <- list()
    i <- 1
    for (g in f$genes) for (p in list(donor_panel(g), violin_panel(g), region_panel(g), amygdala_panel(g))) {
        panels[[i]] <- p + labs(tag = LETTERS[i]) +
            theme(plot.tag = element_text(size = 9, face = "bold", family = "sans"))
        i <- i + 1
    }
    n_rows <- length(f$genes)   # number of gene rows
    ## patchwork collects the donor and brain-region legends (identical in every row) into one
    ## area at the bottom, stacked vertically so they never overlap
    fig <- wrap_plots(panels, ncol = 4, widths = widths) +
        plot_layout(guides = "collect") &
        theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
              legend.margin = margin(1, 0, 1, 0))
    h <- n_rows * 2.3 + 1.0
    stem <- file.path(out_dir, paste0("Figure", f$num, "_", f$name))
    ggsave(paste0(stem, ".png"),  fig, width = 7.2, height = h, dpi = 300, bg = "white")
    cat("Saved Figure", f$num, "\n")
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_figures_2_to_10.txt"))
cat("\nDONE. Figures are in", out_dir, "\n")

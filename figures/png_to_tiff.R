## ============================================================
## FIGURE TIFFs: convert the figure PNGs to LZW-compressed TIFFs (300 dpi)
## Run after Figure1.R, Figures2_to_10.R and Supplementary_Figures_S1_S3.R.
## Reads every Figure*.png in the three figure output folders and writes a
## .tiff with the same name next to it. The PNGs are not changed.
## ============================================================
if (!requireNamespace("magick", quietly = TRUE)) install.packages("magick")
library(magick)

dirs <- path.expand(c("~/Desktop/Figure1",
                      "~/Desktop/Supplementary_Figures",
                      "~/Desktop/Figures_2_to_10"))

for (d in dirs) {
    if (!dir.exists(d)) { cat("Folder not found, skipped:", d, "\n")
        next }
    ## full figures only (Figure1.png, FigureS1_PCA.png, Figure2_....png, ...), not single panels
    pngs <- list.files(d, pattern = "^Figure.*\\.png$", full.names = TRUE)
    for (p in pngs) {
        img <- image_read(p)
        img <- image_flatten(image_background(img, "white"))   # remove any transparency
        out <- sub("\\.png$", ".tiff", p)
        image_write(img, path = out, format = "tiff", compression = "LZW", density = "300x300")
        cat(sprintf("%-45s %6.1f MB\n", basename(out), file.size(out) / 1e6))
    }
}
cat("\nDONE\n")

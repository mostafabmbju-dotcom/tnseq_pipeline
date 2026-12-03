library(ggplot2)

# ---- Settings ----
tool   <- "edgeR"     # "edgeR" or "DESeq2"
stress <- "Acid"      # "Acid" or "LowIron"
label  <- if (stress == "Acid") "Acid_Stress" else stress
disp   <- gsub("_", " ", label)

# Genes to label: locus_tag = gene name (shown in italics)
# Empty list = no labels
acid_genes <- c(
  "A1S_0061" = "itrA",
  "A1S_0062" = "galU",
  "A1S_0574" = "gacS",
  "A1S_2735" = "adeI",
  "A1S_2736" = "adeJ",
  "A1S_2737" = "adeK"
)
iron_genes <- c()

label_genes <- if (stress == "Acid") acid_genes else iron_genes

# ---- Data ----
if (tool == "edgeR") {
  res <- read.csv(file.path("tnseq_result/edgeR", paste0(label, "_vs_Control.csv")))
  res$lfc <- res$logFC
  res$fdr <- res$FDR
} else {
  res <- read.csv(file.path("tnseq_result", paste0("DESeq2_", label, "_vs_Control.csv")))
  res$lfc <- res$log2FoldChange
  res$fdr <- res$padj
}
res <- res[!is.na(res$fdr) & !is.na(res$lfc), ]

# FDR of exactly 0 cannot be log-transformed: cap at the smallest non-zero value
res$fdr[res$fdr == 0] <- min(res$fdr[res$fdr > 0])
res$y <- -log10(res$fdr)

res$status <- "Not significant"
res$status[res$fdr < 0.05 & res$lfc <= -1] <- "Depleted"
res$status[res$fdr < 0.05 & res$lfc >=  1] <- "Enriched"

n <- table(factor(res$status, levels = c("Depleted", "Enriched", "Not significant")))
legend_labels <- c(
  "Depleted"        = paste0("Depleted (", n["Depleted"], ")"),
  "Enriched"        = paste0("Enriched (", n["Enriched"], ")"),
  "Not significant" = "Not significant"
)

if (length(label_genes) > 0) {
  lab <- res[res$locus_tag %in% names(label_genes), ]
  lab$label <- paste0("italic('", label_genes[lab$locus_tag], "')")
  missing <- setdiff(names(label_genes), lab$locus_tag)
  if (length(missing) > 0) message("Not in results (filtered out?): ", paste(missing, collapse = ", "))
} else {
  lab <- res[0, ]
  lab$label <- character(0)
}

# ---- Plot ----
p <- ggplot(res, aes(lfc, y)) +
  geom_point(data = subset(res, status == "Not significant"),
             colour = "#c8c8c8", size = 1.2) +
  geom_point(data = subset(res, status != "Not significant"),
             aes(colour = status), size = 1.8) +
  geom_point(data = lab, aes(fill = status), shape = 21, colour = "#1a1a1a",
             size = 3, stroke = 0.6, show.legend = FALSE) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
  scale_colour_manual(values = c("Depleted" = "#257de0", "Enriched" = "#ec4647"),
                      labels = legend_labels, name = NULL) +
  scale_fill_manual(values = c("Depleted" = "#257de0", "Enriched" = "#ec4647",
                               "Not significant" = "#c8c8c8")) +
  labs(x = bquote(log[2]~"fold change (" * .(disp) ~ "/ Control)"),
       y = expression(-log[10]~"FDR"),
       title = paste0(disp, " vs Control (", tool, ")")) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        axis.line = element_line(colour = "#6b6b6b", linewidth = 0.4),
        axis.ticks = element_line(colour = "#6b6b6b", linewidth = 0.4),
        text = element_text(colour = "#1a1a1a"))

if (nrow(lab) == 0) {
  # no labels
} else if (requireNamespace("ggrepel", quietly = TRUE)) {
  p <- p + ggrepel::geom_text_repel(data = lab, aes(label = label), parse = TRUE, size = 3.4,
                                    colour = "#1a1a1a", box.padding = 0.5,
                                    min.segment.length = 0, segment.colour = "#6b6b6b",
                                    max.overlaps = Inf)
} else {
  message("Install ggrepel for non-overlapping labels: install.packages('ggrepel')")
  p <- p + geom_text(data = lab, aes(label = label), parse = TRUE, size = 3.4, colour = "#1a1a1a",
                     vjust = -1)
}

# ---- Save ----
out <- file.path("tnseq_result", tool)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
name <- file.path(out, paste0("volcano_", label, "_vs_Control"))
ggsave(paste0(name, ".png"), p, width = 7, height = 6, dpi = 300)
print(p)
cat("Saved:", paste0(name, ".png"), "\n")

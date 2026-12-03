library(ggplot2)
library(ggrepel)

stress <- "Acid_Stress"

genes <- c(
  "A1S_0060" = "amsE",
  "A1S_0061" = "itrA",
  "A1S_0062" = "galU",
  "A1S_0065" = "galE",
  "A1S_0574" = "gacS",
  "A1S_0579" = "relA",
  "A1S_2317" = "rlpA",
  "A1S_2735" = "adeI",
  "A1S_2736" = "adeJ",
  "A1S_2737" = "adeK"
)

res <- read.csv(file.path("q30/edgeR", paste0(stress, "_vs_Control.csv")))
res$y <- -log10(res$FDR)

res$status <- "Not significant"
res$status[res$FDR < 0.05 & res$logFC <= -1] <- "Depleted"
res$status[res$FDR < 0.05 & res$logFC >=  1] <- "Enriched"

lab <- res[res$locus_tag %in% names(genes), ]
lab$label <- paste0("italic('", genes[lab$locus_tag], "')")

p <- ggplot(res, aes(logFC, y)) +
  geom_point(data = subset(res, status == "Not significant"),
             colour = "#c8c8c8", size = 1.2) +
  geom_point(data = subset(res, status != "Not significant"),
             aes(colour = status), size = 1.8) +
  geom_point(data = lab, aes(fill = status), shape = 21, colour = "#1a1a1a",
             size = 3, stroke = 0.6, show.legend = FALSE) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#9a9a9a", linewidth = 0.4) +
  geom_text_repel(data = lab, aes(label = label), parse = TRUE, size = 3.4,
                  colour = "#1a1a1a", box.padding = 0.8, point.padding = 0.5,
                  min.segment.length = 0, segment.colour = "#6b6b6b",
                  max.overlaps = Inf, seed = 1) +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  scale_colour_manual(values = c("Depleted" = "#257de0", "Enriched" = "#ec4647"), name = NULL) +
  scale_fill_manual(values = c("Depleted" = "#257de0", "Enriched" = "#ec4647")) +
  labs(x = expression(log[2]~"fold change"),
       y = expression(-log[10]~"FDR"),
       title = paste0(gsub("_", " ", stress), " vs Control")) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "top",
        axis.line = element_line(colour = "#6b6b6b", linewidth = 0.4),
        axis.ticks = element_line(colour = "#6b6b6b", linewidth = 0.4),
        text = element_text(colour = "#1a1a1a"))

name <- file.path("q30/edgeR", paste0("volcano_", stress, "_vs_Control"))
ggsave(paste0(name, ".png"), p, width = 7, height = 6, dpi = 300)
cat("Saved:", paste0(name, ".png"), "\n")

library(DESeq2)

counts <- read.delim("tnseq_result/gene_reads.tsv", row.names = 1, check.names = FALSE)

info <- read.delim("results/genes_full/1_S1_genes.tsv")[, c("locus_tag", "gene", "product")]
info <- info[!duplicated(info$locus_tag), ]

condition <- factor(rep(c("Control", "Acid", "LowIron"), each = 3),
                    levels = c("Control", "Acid", "LowIron"))
coldata <- data.frame(condition, row.names = colnames(counts))

dds <- DESeqDataSetFromMatrix(counts, coldata, ~ condition)
dds <- DESeq(dds)

for (stress in c("Acid", "LowIron")) {
  label <- if (stress == "Acid") "Acid_Stress" else stress

  res <- as.data.frame(results(dds, contrast = c("condition", stress, "Control"), alpha = 0.05))
  res$locus_tag <- rownames(res)
  res <- merge(info, res, by = "locus_tag", all.y = TRUE)

  sig <- !is.na(res$padj) & res$padj < 0.05
  res$status <- "not significant"
  res$status[sig & res$log2FoldChange <= -1] <- "depleted"
  res$status[sig & res$log2FoldChange >= 1]  <- "enriched"

  res <- res[order(res$padj), ]
  name <- paste0("tnseq_result/DESeq2_", label, "_vs_Control")
  write.csv(res, paste0(name, ".csv"), row.names = FALSE)
  write.csv(res[res$status == "depleted", ], paste0(name, "_depleted.csv"), row.names = FALSE)
  write.csv(res[res$status == "enriched", ], paste0(name, "_enriched.csv"), row.names = FALSE)

  cat(label, ": depleted =", sum(res$status == "depleted"),
      "| enriched =", sum(res$status == "enriched"), "\n")
}

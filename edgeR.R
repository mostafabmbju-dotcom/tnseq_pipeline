library(edgeR)

out <- "tnseq_result/edgeR"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

counts <- read.delim("tnseq_result/gene_reads.tsv", row.names = 1, check.names = FALSE)

info <- read.delim("results/genes_full/1_S1_genes.tsv")[, c("locus_tag", "gene", "product")]
info <- info[!duplicated(info$locus_tag), ]

group <- factor(rep(c("Control", "Acid", "LowIron"), each = 3),
                levels = c("Control", "Acid", "LowIron"))

y <- DGEList(counts, group = group)
y <- y[filterByExpr(y, group = group), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

stress <- "Acid"            # condition in the design
label  <- "Acid_Stress"     # name used for the output files

con <- makeContrasts(contrasts = paste(stress, "- Control"), levels = design)
res <- topTags(glmQLFTest(fit, contrast = con), n = Inf)$table
res$locus_tag <- rownames(res)
res <- merge(info, res, by = "locus_tag", all.y = TRUE)

res$status <- "not significant"
res$status[res$FDR < 0.05 & res$logFC <= -1] <- "depleted"
res$status[res$FDR < 0.05 & res$logFC >= 1]  <- "enriched"

res <- res[order(res$FDR), ]
name <- file.path(out, paste0(label, "_vs_Control"))
write.csv(res, paste0(name, ".csv"), row.names = FALSE)
write.csv(res[res$status == "depleted", ], paste0(name, "_depleted.csv"), row.names = FALSE)
write.csv(res[res$status == "enriched", ], paste0(name, "_enriched.csv"), row.names = FALSE)

cat("Acid Stress: depleted =", sum(res$status == "depleted"),
    "| enriched =", sum(res$status == "enriched"), "\n")

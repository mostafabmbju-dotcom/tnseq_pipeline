# Strand check: do + strand and - strand reads tell the same story?
# Run after check_strands.sh

library(edgeR)

out   <- "tnseq_result/strand_check"
plus  <- read.delim(file.path(out, "gene_reads_plus.tsv"),  row.names = 1, check.names = FALSE)
minus <- read.delim(file.path(out, "gene_reads_minus.tsv"), row.names = 1, check.names = FALSE)
both  <- plus + minus

group <- factor(rep(c("Control", "Acid", "LowIron"), each = 3),
                levels = c("Control", "Acid", "LowIron"))

# ---- Test A: + vs - reads per gene, each sample ----
testA <- sapply(colnames(plus), function(s) {
  keep <- plus[[s]] + minus[[s]] > 0
  cor(log2(plus[keep, s] + 1), log2(minus[keep, s] + 1))
})
cat("\nTest A: correlation of + and - reads per gene (log scale)\n")
print(round(testA, 3))

pdf(file.path(out, "testA_plus_vs_minus_S1.pdf"))
plot(log2(plus[[1]] + 1), log2(minus[[1]] + 1), pch = 16, cex = 0.4, col = "#257de0",
     xlab = "log2(+ strand reads + 1)", ylab = "log2(- strand reads + 1)",
     main = paste0("S1: reads per gene, r = ", round(testA[1], 2)))
abline(0, 1, col = "grey40", lty = 2)
dev.off()

# ---- edgeR on one count table ----
run_edger <- function(counts, stress) {
  y <- DGEList(counts, group = group)
  y <- y[filterByExpr(y, group = group), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~ 0 + group); colnames(design) <- levels(group)
  fit <- glmQLFit(estimateDisp(y, design), design)
  con <- makeContrasts(contrasts = paste(stress, "- Control"), levels = design)
  topTags(glmQLFTest(fit, contrast = con), n = Inf)$table
}
hits <- function(r) rownames(r)[r$FDR < 0.05 & abs(r$logFC) >= 1]

summary_rows <- list()
for (stress in c("Acid", "LowIron")) {
  rp <- run_edger(plus,  stress)
  rm <- run_edger(minus, stress)
  rb <- run_edger(both,  stress)

  # ---- Test B: fold changes from + only vs - only ----
  g <- intersect(rownames(rp), rownames(rm))
  rB <- cor(rp[g, "logFC"], rm[g, "logFC"])
  pdf(file.path(out, paste0("testB_logFC_plus_vs_minus_", stress, ".pdf")))
  plot(rp[g, "logFC"], rm[g, "logFC"], pch = 16, cex = 0.4, col = "#257de0",
       xlab = "logFC from + strand reads", ylab = "logFC from - strand reads",
       main = paste0(stress, " vs Control, r = ", round(rB, 2)))
  abline(0, 1, col = "grey40", lty = 2)
  dev.off()

  # ---- Test C: hit lists ----
  hp <- hits(rp); hm <- hits(rm); hb <- hits(rb)
  summary_rows[[stress]] <- data.frame(
    comparison = paste(stress, "vs Control"),
    logFC_correlation_plus_minus = round(rB, 3),
    hits_both_strands = length(hb),
    hits_plus_only = length(hp),
    hits_minus_only = length(hm),
    both_hits_found_by_plus = sum(hb %in% hp),
    both_hits_found_by_minus = sum(hb %in% hm),
    plus_hits_not_in_both = sum(!hp %in% hb))
}

res <- do.call(rbind, summary_rows)
cat("\nTests B and C\n"); print(res, row.names = FALSE)
write.table(res, file.path(out, "strand_check_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(sample = names(testA), r_plus_minus = round(testA, 3)),
            file.path(out, "testA_correlations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nSaved in", out, "\n")

# Strand check 2: is the low + / - correlation a bug or jackpots?
# Run after check_strands.sh

out <- "tnseq_result/strand_check"
genes <- read.delim("genes.tsv")
samples <- paste0(1:9, "_S", 1:9)

# unique insertion sites and reads per gene, per strand
count_gene <- function(s, strand) {
  x <- read.delim(file.path(out, paste0(s, ".strand_sites.txt")), header = FALSE,
                  col.names = c("chrom", "pos", "strand", "reads"))
  x <- x[x$strand == strand, ]
  sapply(seq_len(nrow(genes)), function(i) {
    k <- x$pos >= genes$start[i] & x$pos <= genes$end[i]
    c(ins = sum(k), reads = sum(x$reads[k]))
  })
}

res <- list()
for (s in samples[1:3]) {               # control samples
  p <- count_gene(s, "+"); m <- count_gene(s, "-")
  res[[s]] <- data.frame(
    sample = s,
    insertions_all_genes   = round(cor(p["ins", ], m["ins", ], method = "spearman"), 3),
    reads_all_genes        = round(cor(p["reads", ], m["reads", ], method = "spearman"), 3),
    zero_both  = sum(p["ins", ] == 0 & m["ins", ] == 0),
    zero_plus_only  = sum(p["ins", ] == 0 & m["ins", ] > 0),
    zero_minus_only = sum(p["ins", ] > 0 & m["ins", ] == 0))
}
cat("\nControl samples: + vs - per gene (Spearman)\n")
print(do.call(rbind, res), row.names = FALSE)

# baseline: same strand, two replicates
p1 <- count_gene("1_S1", "+"); p2 <- count_gene("2_S2", "+")
cat("\nBaseline, + strand S1 vs + strand S2 (Spearman)\n")
cat("  insertions:", round(cor(p1["ins", ], p2["ins", ], method = "spearman"), 3),
    "| reads:", round(cor(p1["reads", ], p2["reads", ], method = "spearman"), 3), "\n")

# reads per gene concentrated in one site? (jackpot check, S1 both strands)
x <- read.delim(file.path(out, "1_S1.strand_sites.txt"), header = FALSE,
                col.names = c("chrom", "pos", "strand", "reads"))
top <- sapply(seq_len(nrow(genes)), function(i) {
  r <- x$reads[x$pos >= genes$start[i] & x$pos <= genes$end[i]]
  if (length(r) < 3) NA else max(r) / sum(r)
})
cat("\nS1, genes with >= 3 sites: median share of reads from the single biggest site:",
    round(median(top, na.rm = TRUE), 2), "\n")

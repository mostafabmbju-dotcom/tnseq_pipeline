# Final strand check: do + and - insertions follow the gene's own direction?
# Needs: genes.tsv, results/genes_full/1_S1_genes.tsv (strand column),
#        tnseq_result/strand_check/<sample>.strand_sites.txt (from check_strands.sh)

genes  <- read.delim("genes.tsv")
gstr   <- read.delim("results/genes_full/1_S1_genes.tsv")[, c("locus_tag", "strand")]
genes$gene_strand <- gstr$strand[match(genes$locus_tag, gstr$locus_tag)]

for (s in c("1_S1", "2_S2", "3_S3")) {
  x <- read.delim(file.path("tnseq_result/strand_check", paste0(s, ".strand_sites.txt")),
                  header = FALSE, col.names = c("chrom", "pos", "strand", "reads"))
  ins <- t(sapply(seq_len(nrow(genes)), function(i) {
    k <- x$pos >= genes$start[i] & x$pos <= genes$end[i]
    c(plus = sum(k & x$strand == "+"), minus = sum(k & x$strand == "-"))
  }))
  d <- cbind(genes, ins)
  d <- d[d$plus + d$minus >= 5, ]
  d$same <- ifelse(d$gene_strand == "+", d$plus, d$minus) / (d$plus + d$minus)

  cat("\n==", s, "==  genes with >= 5 insertions:", nrow(d), "\n")
  cat("Share of insertions in the SAME orientation as the gene\n")
  cat("  median:", round(median(d$same), 2), "\n")
  cat("  genes mostly same (> 0.9):", sum(d$same > 0.9),
      "| mostly opposite (< 0.1):", sum(d$same < 0.1),
      "| mixed (0.3-0.7):", sum(d$same >= 0.3 & d$same <= 0.7), "\n")
  cat("Share of + insertions, by gene strand:\n")
  print(round(tapply(d$plus / (d$plus + d$minus), d$gene_strand, median), 2))
}

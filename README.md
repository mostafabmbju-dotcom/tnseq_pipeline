# TnSeq pipeline

Pipeline for TnSeq / TraDIS data (Tn5) in *Acinetobacter baumannii* ATCC 17978: read trimming, mapping, insertion-site calling, gene counts, and fitness analysis with edgeR and DESeq2.

## Steps

| Script | What it does |
|---|---|
| `tnseq_short.sh` | Trims Read 1 in two rounds (cutadapt), maps with BWA-MEM, keeps MAPQ ≥ 20, calls junctions from both strands, keeps sites with CPM ≥ 1, counts reads and insertions per gene |
| `edgeR_short.R` | edgeR: `filterByExpr`, TMM, quasi-likelihood F-test; depleted / enriched genes (FDR < 0.05, \|logFC\| ≥ 1) |
| `deseq2_short.R` | DESeq2 with default settings, same cut-offs (confirmation) |
| `volcano_plot.R` | Volcano plot with chosen genes labelled |

## Requirements

cutadapt, bwa, samtools, python3, R with edgeR, DESeq2, ggplot2 (ggrepel optional).

## Input

In the working folder:

- `reference.fasta`: ATCC 17978 genome
- `<i>_S<i>_R1_001.fastq.gz` for samples 1–9 (1–3 Control, 4–6 Acid, 7–9 LowIron)
- `genes.tsv`: locus_tag, chrom, start, end
- `results/genes_full/1_S1_genes.tsv`: gene annotation (locus_tag, gene, product), used by the R scripts

## Run

```bash
bash tnseq_short.sh
Rscript edgeR_short.R
Rscript deseq2_short.R
Rscript volcano_plot.R
```

All output goes to `tnseq_result/` (edgeR results in `tnseq_result/edgeR/`).

## Method

Trimming and the CPM ≥ 1 filter follow Kyono et al. 2024, *Sci Rep* 14:6756. Changes: the second trim is anchored and reads < 20 bp are dropped; alignments with MAPQ < 20 are removed; junctions are called from both strands (leftmost base for + strand reads, rightmost base for − strand reads).

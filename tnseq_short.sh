#!/usr/bin/env bash
# TnSeq pipeline (short)
set -euo pipefail

T=8
[ -f reference.fasta.bwt ] || bwa index reference.fasta
mkdir -p tnseq_result

for i in {1..9}; do
  S=${i}_S${i}

  cutadapt -j $T -g GAGCATTACGCTGACTTGACGGGAAGATGTGTA -e 0.1 --discard-untrimmed \
    -o tnseq_result/$S.t1.fq.gz ${S}_R1_001.fastq.gz

  cutadapt -j $T -g ^TAAGAGACAG -e 0 --discard-untrimmed -m 20 \
    -o tnseq_result/$S.t2.fq.gz tnseq_result/$S.t1.fq.gz

  bwa mem -t $T reference.fasta tnseq_result/$S.t2.fq.gz | samtools sort -@ $T -o tnseq_result/$S.bam -
  samtools index tnseq_result/$S.bam

  # junctions from both strands, MAPQ >= 20
  samtools view -q 20 -F 0x904 tnseq_result/$S.bam | awk '{
      if (int($2/16) % 2 == 0) { if ($6 ~ /^[0-9]+S/) next; pos = $4 }
      else {
        if ($6 ~ /[0-9]+S$/) next
        len = 0; c = $6
        while (match(c, /[0-9]+[MDN=X]/)) { len += substr(c, RSTART, RLENGTH-1); c = substr(c, RSTART+RLENGTH) }
        pos = $4 + len - 1
      }
      print $3 "\t" pos }' | sort | uniq -c > tnseq_result/$S.junctions.txt

  # CPM >= 1 (per million mapped reads)
  MAPPED=$(samtools view -c -q 20 -F 0x904 tnseq_result/$S.bam)
  awk -v m=$MAPPED '$1 / m * 1e6 >= 1 {print $2 "\t" $3 "\t" $1}' tnseq_result/$S.junctions.txt > tnseq_result/$S.true_junctions.txt
done

# reads and insertions per gene (genes.tsv: locus_tag, chrom, start, end)
python3 - <<'EOF'
import bisect
genes = [l.split()[:4] for l in open("genes.tsv")][1:]
samples = [f"{i}_S{i}" for i in range(1, 10)]
reads = {g[0]: [] for g in genes}
ins = {g[0]: [] for g in genes}
for s in samples:
    sites = {}
    for l in open(f"tnseq_result/{s}.true_junctions.txt"):
        c, p, r = l.split()
        sites.setdefault(c.split(".")[0], []).append((int(p), int(r)))
    for c in sites:
        sites[c].sort()
    for tag, chrom, start, end in genes:
        pos = sites.get(chrom.split(".")[0], [])
        i = bisect.bisect_left(pos, (int(start), -1))
        n = r = 0
        while i < len(pos) and pos[i][0] <= int(end):
            n += 1; r += pos[i][1]; i += 1
        reads[tag].append(r); ins[tag].append(n)
for name, d in (("reads", reads), ("insertions", ins)):
    with open(f"tnseq_result/gene_{name}.tsv", "w") as out:
        out.write("locus_tag\t" + "\t".join(samples) + "\n")
        for tag, v in d.items():
            out.write(tag + "\t" + "\t".join(map(str, v)) + "\n")
EOF

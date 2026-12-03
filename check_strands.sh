#!/usr/bin/env bash
# Strand check: gene read counts from + strand reads and - strand reads separately
# Uses the BAM files from tnseq.sh
# bash check_strands.sh
set -euo pipefail

OUT=tnseq_result/strand_check
mkdir -p $OUT

for i in {1..9}; do
  S=${i}_S${i}
  BAM=tnseq_result/$S.bam
  MAPPED=$(samtools view -c -q 20 -F 0x904 $BAM)

  # junctions with strand, same rules as tnseq.sh
  samtools view -q 20 -F 0x904 $BAM | awk '{
      if (int($2/16) % 2 == 0) { if ($6 ~ /^[0-9]+S/) next; pos = $4; s = "+" }
      else {
        if ($6 ~ /[0-9]+S$/) next
        len = 0; c = $6
        while (match(c, /[0-9]+[MDN=X]/)) { len += substr(c, RSTART, RLENGTH-1); c = substr(c, RSTART+RLENGTH) }
        pos = $4 + len - 1; s = "-"
      }
      print $3 "\t" pos "\t" s }' | sort | uniq -c \
    | awk -v m=$MAPPED '$1 / m * 1e6 >= 1 {print $2 "\t" $3 "\t" $4 "\t" $1}' > $OUT/$S.strand_sites.txt
  echo "$S done"
done

# reads per gene, + and - separately (genes.tsv: locus_tag, chrom, start, end)
python3 - <<'EOF'
import bisect
out = "tnseq_result/strand_check"
genes = [l.split()[:4] for l in open("genes.tsv")][1:]
samples = [f"{i}_S{i}" for i in range(1, 10)]
counts = {"+": {g[0]: [] for g in genes}, "-": {g[0]: [] for g in genes}}
for s in samples:
    sites = {"+": {}, "-": {}}
    for l in open(f"{out}/{s}.strand_sites.txt"):
        c, p, strand, r = l.split()
        sites[strand].setdefault(c.split(".")[0], []).append((int(p), int(r)))
    for strand in sites:
        for c in sites[strand]:
            sites[strand][c].sort()
    for tag, chrom, start, end in genes:
        for strand in ("+", "-"):
            pos = sites[strand].get(chrom.split(".")[0], [])
            i = bisect.bisect_left(pos, (int(start), -1))
            r = 0
            while i < len(pos) and pos[i][0] <= int(end):
                r += pos[i][1]; i += 1
            counts[strand][tag].append(r)
for strand, name in (("+", "plus"), ("-", "minus")):
    with open(f"{out}/gene_reads_{name}.tsv", "w") as f:
        f.write("locus_tag\t" + "\t".join(samples) + "\n")
        for tag, v in counts[strand].items():
            f.write(tag + "\t" + "\t".join(map(str, v)) + "\n")
print("Done:", out)
EOF

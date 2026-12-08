#!/bin/bash
# Query every Tiara-bacterial contig from the freshwater co-assembly against the
# GTDB R232 BBSketch TaxServer on :3068, one contig at a time (mode=sequence),
# in chunks of 100,000 contigs. Chunks are deleted once answered to save disk.
set -euo pipefail
cd ~/PROJECTS/freshwater_gtdb_screen
CP=~/databases/bbtools-39.91-patched/current
N=100000
mkdir -p chunks out

if [ ! -e chunks/.split_done ]; then
  echo "$(date +%T) splitting into chunks of $N contigs"
  zcat bacterial_contigs.fa.gz | awk -v n=$N '/^>/{if(c%n==0){if(f)close(f); f=sprintf("chunks/chunk_%03d.fa",int(c/n))} c++} {print > f}'
  touch chunks/.split_done
fi

for f in $(ls chunks/chunk_*.fa 2>/dev/null); do
  b=$(basename "$f" .fa)
  [ -s "out/$b.txt" ] && { rm -f "$f"; continue; }
  echo "$(date +%T) $b: $(grep -c '^>' "$f") contigs"
  java -da -Xmx10g -cp $CP sketch.SendSketch in="$f" address=http://localhost:3068/sketch \
    mode=sequence k=32,24 format=2 printtaxa=t color=f records=1 out="out/$b.txt.tmp" 2> "out/$b.log"
  mv "out/$b.txt.tmp" "out/$b.txt"
  rm -f "$f"
  echo "$(date +%T) $b done ($(grep -c '^Query:' "out/$b.txt") answered)"
done

cat out/chunk_*.txt > all_vs_gtdb_r232.txt
python3 -I parse_sendsketch.py all_vs_gtdb_r232.txt > bacterial_contigs_vs_gtdb_r232.tsv
echo "finished $(date)"
wc -l bacterial_contigs_vs_gtdb_r232.tsv

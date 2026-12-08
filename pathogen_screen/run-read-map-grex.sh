#!/bin/bash
# Map raw Oxford Nanopore reads from all freshwater samples (input_freshwater)
# against the zooplankton pathogen reference set (genomes + markers).
#
# Designed to run on Grex (genoa partition, 96 CPUs, 192 GB RAM).
# Keeps compact filtered alignments per sample and summarizes per-taxon and
# per-sample read counts + reference genome breadth of coverage.
#
#SBATCH --job-name=zoopath-readmap
#SBATCH --account=def-rec3141
#SBATCH --partition=genoa
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --mem=192G
#SBATCH --output=/home/rec3141/scratch/project_nanopore/logs/zoopath-readmap-%j.out
#SBATCH --error=/home/rec3141/scratch/project_nanopore/logs/zoopath-readmap-%j.err

set -euo pipefail

P=/home/rec3141/scratch/project_nanopore
S=$P/pathogen_screen
OUT=$S/read_map
IN=$P/input_freshwater
REFS=$S/refs/zoopath_refs.fa.gz
SIF=/home/rec3141/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif

export PATH=/opt/singularity-ce-4.4.1/bin:$PATH
export APPTAINER_CACHEDIR=/home/rec3141/scratch/apptainer_cache
export APPTAINER_TMPDIR=/home/rec3141/scratch/apptainer_cache/tmp
mkdir -p "$APPTAINER_TMPDIR" "$OUT/per_sample"

SCRATCH_REAL=$(readlink -f /home/rec3141/scratch)
export APPTAINER_BINDPATH="${SCRATCH_REAL}"
export SINGULARITY_BIND="${SCRATCH_REAL}"

echo "[$(date)] Starting zoopath raw-read mapping on $(hostname) (${SLURM_CPUS_PER_TASK} CPUs)"

# 1. Build minimap2 index and reference length table
MMI=$OUT/zoopath_refs.mmi
REFLENS=$OUT/ref_lengths.tsv

if [ ! -s "$REFLENS" ]; then
    echo "[$(date)] Building reference length table..."
    zcat "$REFS" | awk '
      /^>/ {
        if (name != "") print name "\t" len
        name = substr($1, 2); len = 0; next
      }
      { len += length($0) }
      END { if (name != "") print name "\t" len }
    ' > "$REFLENS.tmp" && mv "$REFLENS.tmp" "$REFLENS"
fi

if [ ! -s "$MMI" ]; then
    echo "[$(date)] Building minimap2 map-ont index..."
    apptainer exec "$SIF" bash -c "source /opt/conda/etc/profile.d/conda.sh && \
      conda activate /opt/conda/envs/dana-mag-assembly && \
      minimap2 --version && \
      minimap2 -t 32 -x map-ont -d '$MMI.tmp' '$REFS'"
    mv "$MMI.tmp" "$MMI"
fi

# 2. Discover all barcode directories under input_freshwater, sorted largest-first
MANIFEST=$OUT/sample_dirs.tsv
echo "[$(date)] Indexing barcode directories under $IN..."
python3 - "$IN" "$MANIFEST" <<'PYEOF'
import os, sys, glob

in_dir, out_tsv = sys.argv[1], sys.argv[2]
rows = []
for run_name in sorted(os.listdir(in_dir)):
    fp = os.path.join(in_dir, run_name, "fastq_pass")
    if not os.path.isdir(fp):
        continue
    parts = run_name.split("_")
    flowcell = parts[3] if len(parts) >= 4 else run_name
    for bc in sorted(os.listdir(fp)):
        bc_dir = os.path.join(fp, bc)
        if not os.path.isdir(bc_dir) or not bc.startswith("barcode"):
            continue
        fqs = [f for f in glob.glob(os.path.join(bc_dir, "*.fastq.gz")) if os.path.exists(f)]
        if not fqs:
            continue
        tot_bytes = sum(os.path.getsize(f) for f in fqs)
        rows.append((tot_bytes, run_name, bc, f"{flowcell}_{bc}", len(fqs), bc_dir))

# Largest first for optimal parallel load balancing
rows.sort(key=lambda x: -x[0])
with open(out_tsv + ".tmp", "w") as out:
    out.write("run\tbarcode\tflowcell_bc\tbytes\tn_files\tdir_path\n")
    for b, run_name, bc, fbc, nf, d in rows:
        out.write(f"{run_name}\t{bc}\t{fbc}\t{b}\t{nf}\t{d}\n")
os.replace(out_tsv + ".tmp", out_tsv)
print(f"Found {len(rows)} barcode dirs, {sum(r[4] for r in rows)} fastq.gz files, {sum(r[0] for r in rows)/1e9:.2f} GB")
PYEOF

# 3. Map all barcode directories in parallel inside a single container invocation
# 24 workers x 4 minimap2 threads = 96 CPUs (~35-45 GB total RSS)
WORKERS=24
THREADS=4
WORKER_SCRIPT=$OUT/map_one_sample.sh
cat > "$WORKER_SCRIPT" <<'WEOF'
#!/bin/bash
set -euo pipefail
IFS=$'\t' read -r run bc fbc bytes nfiles dir_path <<< "$1"
out_gz="$OUT/per_sample/${run}__${bc}.tsv.gz"
if [ -s "$out_gz" ]; then
    exit 0
fi

# Collect readable fastq.gz files safely (handles dirs with hundreds of files)
shopt -s nullglob
fqs=()
for f in "$dir_path"/*.fastq.gz; do
    [ -r "$f" ] && fqs+=("$f")
done
if [ ${#fqs[@]} -eq 0 ]; then
    exit 0
fi

minimap2 -t "$THREADS" -x map-ont -c -N 5 --secondary=yes "$MMI" "${fqs[@]}" 2>/dev/null \
  | awk -F'\t' -v OFS='\t' -v run="$run" -v fbc="$fbc" '
    {
      tp = "U"; de = -1.0;
      for (i = 13; i <= NF; i++) {
        if (substr($i, 1, 5) == "tp:A:") tp = substr($i, 6);
        else if (substr($i, 1, 5) == "de:f:") de = substr($i, 6) + 0.0;
      }
      raw_id = ($11 > 0) ? ($10 / $11) : 0.0;
      ident = (de >= 0.0) ? (1.0 - de) : raw_id;
      is_g = (substr($6, 1, 2) == "G|");
      min_len = is_g ? 500 : 300;
      if ($11 >= min_len && ident >= 0.85 && raw_id >= 0.78) {
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.4f\n",
               run, fbc, $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12, tp, ident;
      }
    }' \
  | gzip -1 > "$out_gz.tmp"
mv "$out_gz.tmp" "$out_gz"
WEOF
chmod +x "$WORKER_SCRIPT"

echo "[$(date)] Mapping all samples with $WORKERS parallel workers x $THREADS threads..."
export OUT MMI THREADS
apptainer exec "$SIF" bash -c "source /opt/conda/etc/profile.d/conda.sh && \
  conda activate /opt/conda/envs/dana-mag-assembly && \
  tail -n +2 '$MANIFEST' | xargs -P '$WORKERS' -d '\n' -I {} '$WORKER_SCRIPT' {}"
echo "[$(date)] Mapping complete!"

# 4. Summarize results across all samples and compute genome breadth of coverage
echo "[$(date)] Summarizing read hits and genome breadth..."
python3 "$S/summarize_read_map.py" \
  --per-sample-dir "$OUT/per_sample" \
  --ref-lengths "$REFLENS" \
  --sample-dirs "$MANIFEST" \
  --group-tsv "$P/group_freshwater.tsv" \
  --out-dir "$OUT"

echo "[$(date)] All done!"
ls -lh "$OUT"/reads_*.tsv

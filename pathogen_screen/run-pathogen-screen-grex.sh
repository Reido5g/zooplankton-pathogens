#!/bin/bash
# Map every mag_freshwater contig against zooplankton pathogen references
# (NCBI genomes + rRNA/marker sequences, built in Reido5g/zooplankton-pathogens).
#SBATCH --job-name=zoopath-screen
#SBATCH --account=def-rec3141
#SBATCH --partition=skylake
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=/home/rec3141/scratch/project_nanopore/logs/zoopath-screen-%j.out
#SBATCH --error=/home/rec3141/scratch/project_nanopore/logs/zoopath-screen-%j.err

set -euo pipefail
P=/home/rec3141/scratch/project_nanopore
S=$P/pathogen_screen
SIF=/home/rec3141/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif
ASM=$P/mag_freshwater/assembly/assembly.fasta

# Same container setup as run-freshwater-grex.sh: name the binary dir and bind
# the real /project path that ~/scratch symlinks into.
export PATH=/opt/singularity-ce-4.4.1/bin:$PATH
export APPTAINER_CACHEDIR=/home/rec3141/scratch/apptainer_cache
export APPTAINER_TMPDIR=/home/rec3141/scratch/apptainer_cache/tmp
SCRATCH_REAL=$(readlink -f /home/rec3141/scratch)
export APPTAINER_BINDPATH="${SCRATCH_REAL}"
export SINGULARITY_BIND="${SCRATCH_REAL}"

cd "$S"
echo "start $(date)"
apptainer exec "$SIF" bash -c "source /opt/conda/etc/profile.d/conda.sh && conda activate /opt/conda/envs/dana-mag-assembly && \
  minimap2 --version && \
  minimap2 -t ${SLURM_CPUS_PER_TASK} -c -x asm20 -N 5 --secondary=yes \
    $S/refs/zoopath_refs.fa.gz $ASM > $S/contigs_vs_zoopath.paf"
echo "minimap2 done $(date)"

# Summary: alignments >= 300 bp. Identity = matching bases / alignment block length.
# Target names are G|taxon|assembly|seqid (genomes) or M|accession|taxon|marker|host|country (markers).
awk -F'\t' 'BEGIN{OFS="\t"} $11>=300 {
  split($6,t,"|"); type=t[1]; taxon=(type=="G")?t[2]:t[3]; marker=(type=="G")?"genome":t[4];
  print $1,$2,$3,$4,$6,type,taxon,marker,$10,$11,sprintf("%.4f",$10/$11),$12
}' contigs_vs_zoopath.paf | sort -t$'\t' -k1,1 -k9,9nr > hits_ge300bp.tsv
sed -i '1i contig\tcontig_len\tq_start\tq_end\tref\tref_type\ttaxon\tmarker\tmatches\taln_len\tidentity\tmapq' hits_ge300bp.tsv

# Per taxon: number of distinct contigs hit, total aligned bp, best identity, contigs at >=90% identity.
awk -F'\t' 'NR>1 {k=$7"\t"$6; if(!((k,$1) in seen)){seen[k,$1]=1; n[k]++}
  bp[k]+=$10; if($11>best[k]) best[k]=$11; if($11>=0.90 && !((k,$1) in s90)){s90[k,$1]=1; n90[k]++}}
  END{OFS="\t"; print "taxon","ref_type","contigs","aligned_bp","best_identity","contigs_ge90pct";
      for(k in n) print k,n[k],bp[k],best[k],n90[k]+0}' hits_ge300bp.tsv | { read -r h; echo "$h"; sort -t$'\t' -k3,3nr; } > summary_by_taxon.tsv
echo "done $(date)"
wc -l contigs_vs_zoopath.paf hits_ge300bp.tsv summary_by_taxon.tsv

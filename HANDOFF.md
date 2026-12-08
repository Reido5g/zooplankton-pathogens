# Handoff — freshwater nanopore metagenomics + zooplankton pathogens

Written 2026-12-08 by a Claude Code session working in `/data/project_reid` on the
GridION (GXB04653). Everything below is reproducible from this repo; paths on
remote machines are named explicitly.

## 1. Infrastructure: how to reach the machines

**Grex (HPC, holds the assemblies).** Reached through the host `concentration`,
which keeps the authenticated Grex ControlMaster. Direct ssh from this box has no
live master.

```bash
ssh -o BatchMode=yes concentration 'ssh -O check grex'          # must say "Master running"
ssh -o BatchMode=yes concentration 'ssh -o BatchMode=yes grex "<command>"'
```

Grex needs 2FA. **Never let a loop open a fresh login** — every polling ssh starts
with `ssh -O check grex || exit 1` and uses `BatchMode=yes`; exit 255 ends the loop
with no retry. Failed 2FA attempts from one IP get the address banned (this
happened on 2026-11-04). If the master is down, ask the user to log in; do not probe.
Use `/opt/slurm/bin/squeue` / `sacct` by full path (a login-shell banner pollutes stdout).

**ratnakara (GTDB sketch server).** Plain key auth, no 2FA, LAN host, user `nakha`.
Runs two long-lived BBSketch `TaxServer` instances as systemd user services:

- `:3068` — GTDB **R232** + taxonomy tree, 85 GB heap (up ~14 days)
- `:3069` — merged MAG sketches, 40 GB heap (up ~32 days)

These are **shared services belonging to someone else's work. Do not restart or kill
them.** The box has 125 GB RAM and they hold ~114 GB, leaving ~11 GB. Any sketch
client must stay well under that: if the kernel OOM-kills, it picks the 86 GB server.
`SendSketch` streams results to disk, so a 100k-contig chunk peaks near 2.4 GB — safe,
but keep a guard on it.

## 2. Data

**Assembly (Grex):** `~/scratch/project_nanopore/mag_freshwater/` — a danaSeq
`mag_analysis` run from Oct 2026, co-assembled with Flye.
Note the path is `~/scratch/project_nanopore`, **not** `/scratch/project_nanopore`.

- `assembly/assembly.fasta` — 11.9 Gbp, 1,489,348 contigs
- `eukaryotic/tiara/tiara_output.tsv` — 808,907 bacteria, 304,260 eukarya, 42,768 archaea, 25,302 unknown, 15,011 prokarya, 14,051 organelle
- `eukaryotic/whokaryote/`, `binning/` (binette, magscot, derep, metabat, semibin, vamb, …), `taxonomy/`, `metabolism/`, `mge/`

Sibling runs not yet examined: `mag_freshwater_hq`, `mag_freshwater_metamdbg`,
`mag_chesterfield_freshwater`.

**Container:** `/home/rec3141/GENICE/danaSeq/mag_analysis/.danaseq-mag-analysis.sif`.
Always activate the per-stage conda env inside it; never call `/opt/conda/envs/<env>/bin/<tool>`
by bare path, or helper binaries go missing:

```bash
apptainer exec $SIF bash -c "source /opt/conda/etc/profile.d/conda.sh && conda activate /opt/conda/envs/dana-mag-assembly && minimap2 ..."
```

On Grex add `export PATH=/opt/singularity-ce-4.4.1/bin:$PATH` and bind the real
scratch path (`APPTAINER_BINDPATH=$(readlink -f ~/scratch)`), because `~/scratch` is a
symlink into `/project`, which Apptainer does not mount by default. See
`pathogen_screen/run-pathogen-screen-grex.sh` for a working job.

**Never create conda envs or pip-install on Grex** (disk and inode waste).

## 3. What has been done

### a. Literature review → published page

`zooplankton_pathogen_lit/index.html`, a self-contained page with 67 PubMed papers
(retrieved 2026-12-08), an evidence map, a pathogen field guide, epidemic drivers,
gaps, the screen results, and a filterable bibliography.

- Public site: <https://reido5g.github.io/zooplankton-pathogens/>
- Private claude.ai artifact: <https://claude.ai/artifact/KTvAJ8Kz2EwJKZSkGEVG88>
  (owner-only; republish with `base_version` = the live version from `get_artifact`)
- GitHub: `Reido5g/zooplankton-pathogens`. **Pushing needs `gh auth switch -u Reido5g`**,
  then switch back to `rec3141`, which is the default account on this box.
  Pages needs `.nojekyll` (already committed) or the build fails.

Substantive finding from the literature: the field is overwhelmingly *Daphnia dentifera*
and its yeast in Michigan/Indiana/Wisconsin lakes. No North American work on copepod or
rotifer pathogens, no zooplankton viruses, nothing from Canada or the Great Lakes.
The *Daphnia* yeast was redescribed in 2025 as *Australozyma monospora*, so GenBank
records under *Metschnikowia bicuspidata* may be either organism.

### b. Pathogen reference set — `pathogen_refs/`

32 genome assemblies and 1,139 deduplicated marker/virus sequences from NCBI.
FASTA and genomes are **gitignored**; rebuild with:

```bash
python3 -I pathogen_refs/scripts/collect.py /data/project_reid/pathogen_refs
python3 -I pathogen_refs/scripts/genomes.py ...   # then finalize.py
```

Committed: `manifest.tsv`, `summary_counts.tsv`, `north_american_records.tsv`,
`taxonomy_check.tsv`, `queries.tsv` (every exact query + hit count), `README.md`.

No public sequence exists for *Polycaryum laeve* (not even in NCBI Taxonomy), the
white bacterial disease agent, or white fat cell disease. Several references are
genus-level (*Catenaria*, *Coelomomyces*, *Amoebidium*) and include soil/nematode
isolates — they generate background hits.

### c. Pathogen screen of the co-assembly — `pathogen_screen/`

All 1,489,348 contigs vs. the reference set, minimap2 2.31 `-c -x asm20 -N 5
--secondary=yes`, Grex job 8232039, 36 s wall on 32 cores.
Outputs: `summary_by_taxon.tsv`, `candidate_contigs.tsv`, `hits_ge300bp.tsv`,
`ref_coords.tsv` (reference coordinates), `contigs_vs_zoopath.paf`.

**The key result, and a correction worth carrying forward.** From the contig side the
hits look strong: 610 contigs match something, 131 at ≥50% of their length and ≥90%
identity; 21 contigs align over nearly their whole length to *Spirobacillus cienkowskii*,
the best at 96.9% across 15.2 kb. From the **reference** side the same alignments cover
very little:

| Reference | Length | Blocks | Reference covered | Mean identity |
|---|---|---|---|---|
| *Metschnikowia* type material | 5.39 Mb | 44 | 13.2% | 94.2% |
| *Metschnikowia* other strain | 3.80 Mb | 12 | 6.8% | 92.9% |
| *Spirobacillus cienkowskii* | 2.81 Mb | 32 | 4.5% | 89.4% |
| *Pasteuria ramosa* | 1.87 Mb | 6 | 0.6% | 82.2% |
| *Ordospora pajunii* | 0.11 Mb | 1 | 3.2% | 99.1% |
| *Hamiltosporidium tvaerminnensis* | 2.68 Mb | 1 | 0.06% | 98.5% |

**No pathogen genome is substantially recovered.** An earlier draft of the page called
*Spirobacillus* "the most convincing hit"; that was overstated and has been corrected.
Scattered partial coverage at 85–99% fits a *relative* of the reference, or a tiny
fraction of a rare genome, better than the pathogen being present and assembled.
The *Pasteuria* signal (100 contigs, 0.2–6% of each, ~82%) is shared gene content only.

### d. GTDB screen of the bacterial contigs — `gtdb_screen/`

808,907 Tiara-bacterial contigs (extracted on Grex, job 8232045) queried one contig at
a time against the R232 server, 9 chunks of 100,000, ~16 min each, finished 12:53 EST.

| | contigs |
|---|---|
| queried | 808,906 |
| with a GTDB hit | 253,101 (31%) |
| **no hit at all** | **555,805 (69%)** |
| ANI ≥ 95% | 133,572 |
| ANI ≥ 99% | 15,804 |

Top phyla: Pseudomonadota 86,961 · Bacteroidota 66,752 · Actinomycetota 29,021 ·
Verrucomicrobiota 15,767 · Planctomycetota 13,965 · Cyanobacteriota 13,888 ·
Bacillota 6,274 · Desulfobacterota 4,423. Full table in `summary_by_phylum.tsv`.

Caveat on the 69% no-hit figure: these are **unbinned contigs**, many of them short, and
a short contig can miss simply because its sketch is too small. Weight by length and
re-check against bins before treating it as a novelty estimate.

## 4. Open work, roughly in priority order

1. **Add the GTDB results to the page.** Not done. Results are in `gtdb_screen/`;
   follow the pattern of the existing screen section (data in a JS array, SVG drawn at
   real pixel size with a `ResizeObserver`). Publish the artifact *and* push to GitHub.
2. **Resolve the pathogen hits.** For each candidate in `pathogen_screen/candidate_contigs.tsv`:
   map reads back for per-base coverage, check whether the contigs land in one bin
   (`mag_freshwater/binning/derep/`), and inspect what lies between the aligned blocks.
   A real rare genome gives sparse but consistent coverage along the whole reference;
   a relative gives blocks that stop at conserved genes.
3. **Screen the eukaryotic contigs.** The yeast, microsporidia, oomycetes and chytrid are
   eukaryotes; only Tiara-bacterial contigs went to GTDB. The 304,260 eukaryotic contigs
   have not been screened against anything.
4. **Check the no-hit fraction properly.** Length-weight it, and compare against the MAG
   set on `:3069` rather than GTDB alone.
5. **The other assemblies.** `mag_freshwater_hq` and `mag_freshwater_metamdbg` are
   untouched; comparing them would show how much of this is assembler-dependent.

## 5. Conventions this project follows

- Scratch work goes in a session scratchpad, not `/tmp`, and not in the repo.
- Large or regenerable sequence data is gitignored; scripts and manifests are committed.
- Commits are authored as Reido5g with the GitHub noreply address — **no personal email
  in commits or in any outbound request**.
- Claims on the page cite the paper or data they come from, and caveats sit beside the
  numbers rather than in a footnote. If a number turns out to be weaker than first
  stated, correct the page rather than leaving it.

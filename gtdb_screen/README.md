# GTDB screen of the bacterial contigs

808,907 contigs that Tiara classified as bacteria, taken from the freshwater
nanopore co-assembly and queried one at a time (`mode=sequence`) against a
BBSketch `TaxServer` holding **GTDB R232** on ratnakara port 3068.
Run 2026-12-08, nine chunks of 100,000 contigs, about 16 minutes each.

| File | Contents |
|---|---|
| `bacterial_contigs_vs_gtdb_r232.tsv.gz` | One row per contig: ANI, WKID, completeness, contamination, taxid and the GTDB lineage split domain→species. `NA` in `taxname` means no hit. |
| `summary_by_phylum.tsv` | Contigs, total bp and contigs at ANI>=95 per phylum |
| `run_gtdb_sketch.sh` | The query script (chunking, heap, server address) |
| `parse_sendsketch.py` | Converts `SendSketch format=2 printtaxa=t` output to TSV |
| `run.log` | Run log |

## Results

| | contigs |
|---|---|
| queried | 808,906 |
| with a GTDB hit | 253,101 (31%) |
| no hit | 555,805 (69%) |
| ANI >= 95% | 133,572 |
| ANI >= 99% | 15,804 |

Top phyla: Pseudomonadota 86,961; Bacteroidota 66,752; Actinomycetota 29,021;
Verrucomicrobiota 15,767; Planctomycetota 13,965; Cyanobacteriota 13,888.

## Caveats

- **Unbinned contigs.** Each contig is sketched alone, so a short contig can miss
  for want of hashes rather than for want of a relative in GTDB. Do not read the
  69% no-hit figure as a novelty estimate without length-weighting it and
  re-checking against bins.
- **Only the bacterial fraction.** The 304,260 Tiara-eukaryotic contigs were not queried.
- **Shared server.** Port 3068 is a long-running service on ratnakara belonging to other
  work. Do not restart it; keep any client's heap well under the free memory
  (~11 GB of 125 GB), or the OOM killer will take the 86 GB server instead.

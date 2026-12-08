# Pathogen screen of the freshwater nanopore co-assembly

All 1,489,348 contigs (11.9 Gbp) of a freshwater Oxford Nanopore co-assembly
(danaSeq `mag_analysis`, Flye) mapped against the pathogen reference set in
`../pathogen_refs/` with minimap2 2.31 (`-c -x asm20 -N 5 --secondary=yes`).
Run on 2026-12-08; see `run-pathogen-screen-grex.sh` for the exact job.

Reference FASTA headers are tagged so hits can be traced:
`G|taxon|assembly|seqid` for genome contigs, `M|accession|taxon|marker|host|country` for markers.

| File | Contents |
|---|---|
| `summary_by_taxon.tsv` | Per taxon and reference type: contigs hit, aligned bp, best identity, contigs at >=90% identity |
| `candidate_contigs.tsv` | Contigs at least 50% covered at >=90% identity against a pathogen genome |
| `hits_ge300bp.tsv` | Every alignment of >=300 bp, with contig, reference, taxon, identity |
| `contigs_vs_zoopath.paf` | Raw minimap2 output |

## Reading the results

Strong evidence is a long contig aligning over nearly its whole length at high
identity to a genome. Treat with care:

- **Short marker-only hits.** An rRNA match at 85% usually means a relative, not the pathogen.
- **Genus-level references.** *Catenaria*, *Coelomomyces* and *Amoebidium* were collected at
  genus level and include soil, nematode and other non-zooplankton isolates.
- **Shared gene content.** *Pasteuria ramosa* drew 100 contigs, but each over only 0.2-6% of its
  length at about 82% identity, on contigs up to 3.5 Mbp. That is not the parasite.
- **Yeast naming.** The large *Metschnikowia bicuspidata* signal (about 1.7 Mbp) is against the type
  material and crab/shrimp strains, while the *Australozyma monospora* reference (the actual
  *Daphnia* parasite) draws only 10 contigs at 78-90%. This looks like a *Metschnikowia* relative
  in the lake, not the *Daphnia* pathogen.
- **Coverage over 100%.** Repeats matching a reference several times.

These are unbinned co-assembly contigs. Binning and per-sample read coverage are
needed before calling any pathogen present.

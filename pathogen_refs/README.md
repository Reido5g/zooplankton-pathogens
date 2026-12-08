# Reference set: pathogens and parasites of freshwater zooplankton

Built 2026-12-08 from NCBI (E-utilities nuccore/taxonomy, Datasets v2 genomes, NCBI Virus host-lineage export), tool=zoopath_refs.
Purpose: screening nanopore MAGs/contigs for zooplankton pathogens. Scripts are in `scripts/`; all are re-runnable
(`python3 -I scripts/collect.py <dir>`, `genomes.py`, `finalize.py`). Raw GenBank flat files are cached in `raw/`.

## Files
- `genomes/<taxon>/*.fna.gz` - 32 assemblies (FASTA only, gzipped, ~98 MB).
- `fasta/<group>/<taxon>_<marker>.fasta` - marker / viral sequences. Header: `>ACCESSION organism|marker|host|country`.
  Groups: bacteria, yeast, microsporidia, oomycetes, chytrids_fungi, ichthyosporea, other_protists, viruses.
- `all_markers.fasta` - all 1139 marker/viral nucleotide records concatenated (does NOT contain the assemblies; for those use `genomes/`).
- `manifest.tsv` - one row per genome or sequence: taxon, ncbi_taxid, accession, type, marker, length, host, country,
  collection_date, isolation_source, title_reference (GenBank DEFINITION || first published reference title; for genomes, assembly notes), file, organism.
  Host/country/date/isolation_source come from GenBank source qualifiers (country = /geo_loc_name or /country) or BioSample attributes for genomes.
- `summary_counts.tsv`, `north_american_records.tsv`, `taxonomy_check.tsv` (name verification + synonyms + lineage),
  `queries.tsv` (every exact Entrez query with its hit count and NCBI query translation), `dropped_counts.tsv` (duplicates / over-cap removed).

## Method
1. Names checked in NCBI Taxonomy (`"<name>"[All Names]`); see taxonomy_check.tsv.
2. Per taxon (taxid), two nuccore searches, merged:
   - `txid<T>[Organism:exp] NOT wgs[filter] NOT tsa[filter] AND 100:60000[SLEN] AND (biomol_genomic[PROP] OR biomol_rrna[PROP])`
   - `txid<T>[Organism:exp] NOT wgs[filter] NOT tsa[filter] AND 100:60000[SLEN] AND (rRNA OR ribosomal OR "internal transcribed spacer" OR ITS1 OR ITS2 OR 16S OR 18S OR 28S OR 26S OR 5.8S OR SSU OR LSU OR "small subunit" OR "large subunit")`
   Records that were mRNA, RefSeq XM_/XR_/NM_, or patents were discarded (this removes the hundreds of genome-derived ribosomal-protein mRNAs for Ordospora/Mitosporidium).
3. Host-based sweeps for unnamed/other parasites: `txid<group>[Organism:exp] AND (Daphnia OR Ceriodaphnia OR Simocephalus OR Bosmina OR Moina OR Chydorus OR cladoceran* OR Cladocera OR copepod* OR Copepoda OR Cyclops OR Mesocyclops OR Macrocyclops OR Acanthocyclops OR Diaptomus OR Leptodiaptomus OR Skistodiaptomus OR Eudiaptomus OR Eurytemora OR rotifer* OR Rotifera OR Brachionus OR Keratella OR Asplanchna OR Philodina OR Adineta OR zooplankton OR Holopedium OR Bythotrephes) NOT wgs[filter] NOT tsa[filter] AND 100:60000[SLEN]`
   for Microsporidia (6029), Oomycota (4762), Fungi (4751), Syndiniales (88547). Hits were then kept only if the /host qualifier names a zooplankter
   (or, when no /host exists, for microsporidia/oomycetes/syndinians, the source/note/definition/reference title does; for fungi a /host is required).
   Uncultured/environmental/TLS records were excluded. Such taxa are labelled `<organism>_ex_zooplankton`.
4. Viruses: NCBI Virus (vvsearch2) export of all virus nucleotide records whose host lineage is Cladocera (6665), Copepoda (6830) or Rotifera (10190);
   81 accessions, minus 13 with host "Sida", a plant genus homonym of the cladoceran Sida (begomoviruses). Plus DIV-1 by taxid.
   The Datasets virus API host filter only matches exact host names, so it was not used.
5. Marker classification from DEFINITION + rRNA/gene/CDS products: 16S/18S (SSU), ITS (ITS1/5.8S/ITS2), 23S/28S (LSU), rRNA_operon (SSU+LSU in one record),
   combined labels (18S-ITS, ITS-28S), gene markers (gyrB, recA, EF1a, EF2, RPB1/2, tubulins, actin, HSP70, COI, ...), viral_complete_genome / viral_partial, other.
   Microsporidian SSU (often titled "16S") is labelled 18S.
6. Exact duplicate sequences removed within taxon+marker. Cap 200 per taxon: only Catenaria hit it (45 dropped; priority rRNA operon > SSU/LSU/ITS > others, then North American, then length).
7. Genomes: NCBI Datasets v2 (GENOME_FASTA only). RefSeq (GCF) used where paired; all distinct non-redundant assemblies of target taxa kept.

## Counts per taxon
North American = country qualifier begins with USA, Canada or Mexico (genomes and sequences both counted).

| taxon (file label) | genomes | marker seqs | N. American (country qualifier) | marker breakdown |
|---|---|---|---|---|
| Pasteuria_ramosa | 5 | 69 | 2 | collagen-like:51, other:9, sporulation_gene:5, 16S:1, rRNA_operon:1, ATP_synthase:1, recA:1 |
| Spirobacillus_cienkowskii | 2 | 13 | 5 | 16S:12, gyrB:1 |
| Australozyma_monospora | 1 | 14 | 0 | 18S:9, rRNA_operon:3, 28S:2 |
| Metschnikowia_bicuspidata_type_material | 1 | 29 | 0 | 28S:5, EF1a:5, RPB2:4, actin:4, EF2:3, MCM7:2, other:2, rRNA_operon:1, 18S:1, 18S-ITS:1, RPB1:1 |
| Metschnikowia_bicuspidata_other | 4 | 124 | 10 | 28S:66, 18S:18, ITS:15, ITS-28S:10, rRNA_operon:7, 18S-ITS:6, other:2 |
| Ordospora_pajunii | 1 | 2 | 2 | rRNA_operon:1, 18S:1 |
| Ordospora_colligata | 5 | 1 | 0 | rRNA_operon:1 |
| Hamiltosporidium_tvaerminnensis | 2 | 5 | 0 | 18S:1, EF2:1, HSP70:1, alpha-tubulin:1, beta-tubulin:1 |
| Hamiltosporidium_magnivora | 2 | 7 | 0 | 18S:2, rRNA_operon:1, EF2:1, HSP70:1, alpha-tubulin:1, beta-tubulin:1 |
| Conglomerata_obtusa | 1 | 7 | 0 | rRNA_operon:4, 18S:2, 18S-ITS:1 |
| Gurleya_vavrai | 1 | 1 | 0 | rRNA_operon:1 |
| Glugoides_intestinalis | 1 | 4 | 0 | rRNA_operon:3, 18S-ITS:1 |
| Mitosporidium_daphniae | 2 | 2 | 0 | rRNA_operon:1, COI:1 |
| Binucleata_daphniae | 1 | 1 | 0 | rRNA_operon:1 |
| Catenaria | 1 | 200 | 15 | 28S:106, 18S:61, rRNA_operon:20, ITS-28S:4, ITS:3, beta-tubulin:2, 18S-ITS:1, RPB1:1, RPB2:1, EF2:1 |
| Coelomomyces | 1 | 13 | 1 | 18S:4, RPB1:2, RPB2:2, 28S:1, ITS:1, MCM7:1, TSR1:1, EF1a:1 |
| Daphnia_iridescent_virus_1 | 1 | 1 | 0 | viral_complete_genome:1 |
| Metschnikowia_bicuspidata_Daphnia-derived | 0 | 20 | 0 | 18S:11, rRNA_operon:8, 28S:1 |
| Gurleya_other | 0 | 1 | 0 | rRNA_operon:1 |
| Berwaldia_schaefernai | 0 | 14 | 0 | rRNA_operon:9, 18S-ITS:3, 18S:2 |
| Berwaldia_other | 0 | 81 | 0 | rRNA_operon:71, 18S:10 |
| Agglomerata | 0 | 1 | 0 | 18S:1 |
| Marssoniella_elegans | 0 | 1 | 0 | 18S:1 |
| Daphniaspora | 0 | 1 | 0 | 18S:1 |
| Hyalinocysta_chapmani | 0 | 1 | 0 | 18S:1 |
| Amblyospora | 0 | 56 | 1 | 18S:55, 28S:1 |
| Microsporidium_sp._ex_zooplankton | 0 | 2 | 1 | 18S:2 |
| Microsporidia_sp._WMQ-2019a_ex_zooplankton | 0 | 2 | 0 | 18S-ITS:1, 18S:1 |
| Pseudoberwaldia_daphniae_ex_zooplankton | 0 | 3 | 0 | 18S:3 |
| Lanatospora_costata_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._MIC1_ex_zooplankton | 0 | 15 | 0 | 18S-ITS:13, rRNA_operon:2 |
| Alfvenia_sibirica_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Globulispora_mitoportans_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._Mic6_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._Mic5_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._Mic4_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._MSCLHCY01_ex_zooplankton | 0 | 1 | 1 | 18S:1 |
| Facilispora_margolisi_ex_zooplankton | 0 | 4 | 4 | 18S:4 |
| Desmozoon_lepeophtherii_ex_zooplankton | 0 | 2 | 1 | 18S:1, rRNA_operon:1 |
| Mrazekia_macrocyclopis_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._Turtle_Lake_ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Microsporidium_sp._Ripley_Pond_II_ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Microsporidium_sp._Ripley_Pond_I_ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Microsporidium_sp._Lulu_Lake_ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Microsporidium_sp._Lake_George_ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Microsporidium_sp._Angskars-klubben_126_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Microsporidium_sp._Angskars-klubben_115_117_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Microsporidium_sp._Angskar_21_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Microsporidium_sp._Angskar_16_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Microsporidium_sp._Fribourg_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Trichoctosporea_pygopellita_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Microsporidium_sp._DP-1-19_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Paranucleospora_theridion_ex_zooplankton | 0 | 5 | 0 | 18S:5 |
| Microsporidium_sp._MIC3_ex_zooplankton | 0 | 9 | 0 | 18S:8, rRNA_operon:1 |
| Microsporidium_sp._MIC2_ex_zooplankton | 0 | 10 | 0 | 18S:10 |
| Trichotuzetia_guttata_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Blastulidium_paedophthorum | 0 | 4 | 0 | 18S:2, ITS-28S:1, 28S:1 |
| Sommerstorffia | 0 | 11 | 4 | ITS-28S:7, COI:4 |
| Aquastella_attenuata_ex_zooplankton | 0 | 1 | 0 | 18S:1 |
| Pythium_sp._WM_5_ex_zooplankton | 0 | 2 | 2 | rRNA_operon:1, 28S:1 |
| Saprolegnia_sp._WM_3_ex_zooplankton | 0 | 2 | 2 | rRNA_operon:1, 28S:1 |
| Saprolegnia_sp._WM_1_ex_zooplankton | 0 | 2 | 2 | rRNA_operon:1, 28S:1 |
| Saprolegnia_sp._WM_2_ex_zooplankton | 0 | 2 | 2 | rRNA_operon:1, 28S:1 |
| Pythiaceae_sp._PHY2_ex_zooplankton | 0 | 11 | 0 | 18S:6, rRNA_operon:5 |
| Pythiaceae_sp._PHY1_ex_zooplankton | 0 | 3 | 0 | rRNA_operon:3 |
| Saprolegnia_sp._SAP1_ex_zooplankton | 0 | 7 | 0 | rRNA_operon:5, 18S:2 |
| Saprolegnia_sp._SAP4_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Saprolegnia_sp._SAP3_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Saprolegnia_sp._SAP2_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Aphanomyces_sp._APH3_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Aphanomyces_sp._APH2_ex_zooplankton | 0 | 1 | 0 | rRNA_operon:1 |
| Aphanomyces_sp._APH1_ex_zooplankton | 0 | 12 | 0 | rRNA_operon:11, 18S:1 |
| Pythium_sp._SHT-2010a_ex_zooplankton | 0 | 3 | 0 | 18S:1, ITS-28S:1, 28S:1 |
| Rotiferophthora | 0 | 32 | 0 | EF1a:6, RPB2:5, rRNA_operon:4, 28S:4, beta-tubulin:3, RPB1:3, 18S:2, other:2, 18S-ITS:1, ATP_synthase:1, ITS:1 |
| fungal_sp._ex_zooplankton | 0 | 2 | 2 | ITS:2 |
| Blastocladiales_sp._ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Rozellomycota_sp._ex_zooplankton | 0 | 1 | 1 | rRNA_operon:1 |
| Catenariaceae_sp._ex_zooplankton | 0 | 2 | 2 | rRNA_operon:2 |
| Caullerya_mesnili | 0 | 85 | 0 | rRNA_operon:47, 18S:20, 18S-ITS:18 |
| Amoebidium_parasiticum | 0 | 29 | 4 | 28S:6, 18S:4, mt_genome:4, HSP70:3, mt_rRNA:2, ATP_synthase:2, rRNA_operon:1, COI:1, cytb:1, COII:1, actin:1, EF1a:1, ITS:1, other:1 |
| Ellobiopsidae | 0 | 7 | 0 | 18S:7 |
| Blastodinium | 0 | 109 | 0 | rRNA_operon:49, 18S:43, actin:11, 18S-ITS:4, ITS-28S:1, 28S:1 |
| Syndinium_sp._ex_Corycaeus_sp._ex_zooplankton | 0 | 1 | 0 | 18S-ITS:1 |
| Syndinium_turbo_ex_zooplankton | 0 | 3 | 0 | 18S-ITS:3 |
| Daphnia_mendotae-associated_RNA-DNA_hybrid_virus | 0 | 1 | 1 | viral_complete_genome:1 |
| Daphnia_mendotae-associated_satellite_virus | 0 | 1 | 1 | viral_complete_genome:1 |
| Daphnia_mendotae-associated_circovirus | 0 | 1 | 1 | viral_partial:1 |
| Culex_flavivirus | 0 | 1 | 1 | viral_partial:1 |
| Drellivirus_93C3 | 0 | 1 | 1 | viral_partial:1 |
| Quarivirus_93C4 | 0 | 1 | 1 | viral_partial:1 |
| Daphnia_pulex_virus_1 | 0 | 1 | 1 | viral_partial:1 |
| Daphnia_pulex_virus_2 | 0 | 1 | 1 | viral_partial:1 |
| Tigriopus_californicus_mitovirus_1 | 0 | 1 | 0 | viral_partial:1 |
| Adintovirus_calanus15736 | 0 | 1 | 0 | viral_partial:1 |
| Eurytemora_affinis_nidovirus | 0 | 1 | 0 | viral_partial:1 |
| Labidocera_aestiva_circovirus | 0 | 1 | 1 | viral_complete_genome:1 |
| Acartia_tonsa_copepod_circovirus | 0 | 1 | 1 | viral_complete_genome:1 |
| Lepeophtheirus_salmonis_rhabdovirus_9 | 0 | 1 | 0 | viral_partial:1 |
| Lepeophtheirus_salmonis_rhabdovirus_127 | 0 | 1 | 0 | viral_partial:1 |
| Calanoida_sp._copepod_associated_circular_virus | 0 | 1 | 0 | viral_complete_genome:1 |
| Caligus_rogercresseyi_rhabdovirus | 0 | 1 | 0 | viral_partial:1 |
| Picornavirales-like_virus_1 | 0 | 1 | 0 | viral_complete_genome:1 |
| Picornavirales-like_virus_2 | 0 | 1 | 0 | viral_complete_genome:1 |
| Togaviridae_sp._PSNE-Toga | 0 | 1 | 0 | viral_complete_genome:1 |
| Hexartovirus_lepeophtheiri | 0 | 1 | 0 | viral_complete_genome:1 |
| Picornavirales_sp. | 0 | 14 | 8 | viral_partial:14 |
| Hexartovirus_caligi | 0 | 1 | 1 | viral_partial:1 |
| Mononegavirales_sp. | 0 | 3 | 3 | viral_partial:3 |
| Totiviridae_sp. | 0 | 3 | 2 | viral_partial:3 |
| Endornaviridae_sp. | 0 | 3 | 3 | viral_partial:3 |
| Partitiviridae_sp. | 0 | 6 | 3 | viral_partial:6 |
| Elliovirales_sp. | 0 | 3 | 0 | viral_partial:3 |
| Tymovirales_sp. | 0 | 2 | 0 | viral_partial:2 |
| Nodaviridae_sp. | 0 | 1 | 0 | viral_partial:1 |
| Lepeophtheirus_virus_LS24 | 0 | 1 | 0 | viral_complete_genome:1 |
| Rotifer_birnavirus_strain_Palavas | 0 | 2 | 0 | viral_partial:2 |

## No public sequences found (searches returned 0)
- **Polycaryum laeve**: not in NCBI Taxonomy; `Polycaryum[Organism]` and `"Polycaryum laeve"` 0 hits (text "Polycaryum" only matches *Paramecium polycaryum*).
- **White bacterial disease (WBD) agent**: `"white bacterial disease"` 0 nuccore hits (2 PubMed papers only). The agent has not been sequenced/identified.
- **White fat cell disease virus**: `"white fat cell"` 0 nuccore hits; the only Daphnia iridovirus sequence is DIV-1 (LS484712 / GCF_900473875.1, Switzerland, D. magna).
- **Aphanomyces daphniae** is not an NCBI name; Daphnia-derived Aphanomyces are only "Aphanomyces sp. APH1-3" (Wolinska et al., European lakes).
- No genomes exist for Blastulidium, Caullerya, Berwaldia, Polycaryum, Amoebidium parasiticum (only *A. appalachense*, GCA_963693365.1, 199 Mb; not downloaded), Ellobiopsidae, Blastodinium.
- Freshwater copepod dinoflagellate parasites and freshwater ellobiopsids: none found. All Blastodinium, Syndinium and Ellobiopsidae records are marine hosts.
- Rotifer parasites: very little. Rotifer birnavirus (Brachionus plicatilis, France), a few chytrid/Blastocladiales/Rozellomycota/fungal sp. 18S from "unidentified rotifer" hosts,
  *Aquastella attenuata* (oomycete in Keratella), Rotiferophthora (rotifer-endoparasitic fungus) and Sommerstorffia (rotifer-trapping oomycete).
- Rotifer-trapping fungi (Zoophagus, Lecophagus, Hyalorbilia) were seen but are excluded because they are predators with no zooplankton /host qualifier.

## Naming caveats
- **Australozyma monospora vs Metschnikowia bicuspidata.** NCBI now has *Australozyma monospora* Lachance 2025 (taxid 3459182; includes "Metschnikowia sp. JJW-2009a";
  type material Baker2002 / MICH 346683). The Daphnia-yeast genome GCA_003614695.1 (strain Baker2002, assembly name "Metbi_SCcomb", sequenced as M. bicuspidata) is now filed under A. monospora.
  *M. bicuspidata* (taxid 27322) remains in Metschnikowia. Files are split:
  - `Australozyma_monospora` - records filed under taxid 3459182 (mostly European D. longispina-complex hosts, plus one D. dentifera).
  - `Metschnikowia_bicuspidata_Daphnia-derived` - records still filed as M. bicuspidata but from Daphnia (19 with host D. dentifera, e.g. KF658207-17 isolates from US lakes; country qualifier missing). These are almost certainly A. monospora.
  - `Metschnikowia_bicuspidata_type_material` - CBS 5575 = NRRL YB-4993 (type of var. bicuspidata), plus records with /type_material (var. californica CBS 6010, var. chathamia CBS 5980); genome GCF_001664035.1.
  - `Metschnikowia_bicuspidata_other` - marine/aquaculture isolates (crab/shrimp pathogens, China) and environmental strains; genomes of var. californica, var. chathamia, MQ2101, LNES0119.
- *Larssonia obtusa* = NCBI **Conglomerata obtusa** (synonyms Larssonia obtusa, Microsporidium obtusum).
- *Hamiltosporidium tvaerminnensis* has NCBI synonym *H. tvaerminnense*. *H. magnivora* = *Flabelliforma magnivora* / *Neoflabelliforma magnivora*.
- *Glugoides intestinalis* = *Pleistophora intestinalis*. *Berwaldia schaefernai* = *Pleistophora schaefernai*. *Marssoniella elegans* = *Gurleya elegans*.
- **"Candidatus Spirobacillus cienkowskii" is not an NCBI name**; NCBI uses *Spirobacillus cienkowskii* (taxid 495820, genus 495819). Genomes: GCF_037081835.1 (FI-SP1, complete, D. magna, Finland; Microbial Genomics 2025) and GCA_003339605.1 (binning01 draft MAG from D. dentifera; MRA 2018).
  Note: 5 of its 16S records (Spirobacillus sp. BFE*, KM186996 etc.) come from bullfrog (*Rana catesbeiana*) hosts in the USA, and others are uncultured/branchiopod-derived. These are the "North American" Spirobacillus records, not from Daphnia.
- Berwaldia_other = "Berwaldia sp. JJW-2009a" (European Daphnia longispina complex; Wolinska lab).
- Catenaria, Coelomomyces, Amblyospora, Hyalinocysta are genus-level/alternate-host groups (Catenaria mostly nematode/soil isolates; Coelomomyces and Amblyospora/Hyalinocysta use copepods as intermediate hosts with mosquitoes). Expect hits from non-zooplankton contexts.
- Marine taxa included for completeness and flagged: Blastodinium, Syndinium, Ellobiopsidae (Ellobiopsis, Thalassomyces), sea-lice microsporidia (Desmozoon, Paranucleospora, Facilispora, Microsporidium MSCLHCY01), marine copepod viruses (Caligus, Lepeophtheirus, calanoid hosts), rotifer birnavirus.
- Virus labels are NCBI organism names. "Culex flavivirus" and "Togaviridae sp." appear because NCBI Virus lists a copepod host for them. Treat them with caution.
- The Pasteuria ramosa marker set is mostly collagen-like (Pcl) genes and sporulation genes; only 1 16S and 1 rRNA operon record exist outside the genomes. Use the 5 complete genomes for rRNA.
- Ordospora/Mitosporidium/Hamiltosporidium have few marker records because their data are in genomes (see genomes/).

## North American records (country qualifier)
See north_american_records.tsv (100 rows). Highlights:
- Pasteuria ramosa: genome GCF_056494905.1 (strain G18, D. dentifera, Midland Lake, Indiana) and OQ753223.1 (D. dentifera, Indiana).
- Ordospora pajunii: OQ754180.1, OQ754181.1 (D. dentifera, Michigan).
- Daphnia-host microsporidia from Wisconsin lakes (Binucleata study): Microsporidium sp. Lake George, Lulu Lake, Ripley Pond I/II, Turtle Lake; Microsporidium sp. ex D. dentifera (USA).
- Oomycetes from Daphnia (USA): Saprolegnia sp. WM_1-3, Pythium sp. WM_5.
- Viruses from Daphnia mendotae (USA; circovirus, satellite, RNA-DNA hybrid virus) and Daphnia pulex (USA; Daphnia pulex virus 1, 2), Cladocera viruses Drellivirus/Quarivirus 93C (USA),
  plus marine copepod viruses (Salish Sea Caligus/Eucalanus picorna-like, Acartia tonsa and Labidocera aestiva circoviruses).
- Sommerstorffia spinosa COI (USA: AL, FL, CT); Metschnikowia bicuspidata_other (Canada: Newfoundland; USA: CA, NH; genomes of var. californica/chathamia have geo_loc "USA: Madison, Wisconsin", which probably records where they were sequenced, not their origin);
  Coelomomyces lativittatus genome (Anopheles, Virginia); Amblyospora (Culex salinarius, Connecticut); Catenaria (15, mostly CZEUM/soil, not zooplankton).
- **Probably North American but no country qualifier** (host is a North American Daphnia, e.g. D. dentifera / D. retrocurva): Metschnikowia_bicuspidata_Daphnia-derived (19), Blastulidium paedophthorum (all 4: D. dentifera, D. retrocurva),
  Australozyma monospora (1), Spirobacillus draft genome GCA_003339605.1 (D. dentifera). These are NOT counted in the North American column.

## Size
Total ~175 MB: genomes 98 MB, raw GenBank cache 72 MB (can be deleted), fasta 2.4 MB.

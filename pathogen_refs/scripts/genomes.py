"""Download genome assemblies (FASTA only) via NCBI Datasets v2 and write manifest_genomes.tsv.

Usage: python3 -I genomes.py <outdir>
Each zip is saved into its own empty temp directory; only the *.fna member is read and re-written gzipped.
"""
import sys, os, json, zipfile, gzip, shutil, tempfile, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eutil

OUT = os.path.abspath(sys.argv[1])
G = os.path.join(OUT, "genomes")

# label, accession, note
GENOMES = [
    ("Pasteuria_ramosa", "GCF_056496785.1", "strain P21, RefSeq reference"),
    ("Pasteuria_ramosa", "GCF_056494905.1", "strain G18"),
    ("Pasteuria_ramosa", "GCF_056494145.1", "strain P10"),
    ("Pasteuria_ramosa", "GCF_056494135.1", "strain P54"),
    ("Pasteuria_ramosa", "GCF_056496825.1", "strain C1"),
    ("Spirobacillus_cienkowskii", "GCF_037081835.1", "strain FI-SP1 complete genome (Microb Genom 2025)"),
    ("Spirobacillus_cienkowskii", "GCA_003339605.1", "isolate binning01 draft MAG (MRA 2018)"),
    ("Australozyma_monospora", "GCA_003614695.1", "strain Baker2002 = type; Daphnia-derived 'M. bicuspidata'"),
    ("Metschnikowia_bicuspidata_type_material", "GCF_001664035.1", "var. bicuspidata NRRL YB-4993 (=CBS 5575, type)"),
    ("Metschnikowia_bicuspidata_other", "GCA_030555835.1", "var. californica NRRL Y-17916"),
    ("Metschnikowia_bicuspidata_other", "GCA_030556055.1", "var. chathamia NRRL Y-17917"),
    ("Metschnikowia_bicuspidata_other", "GCA_030463115.1", "strain MQ2101"),
    ("Metschnikowia_bicuspidata_other", "GCA_022575955.1", "strain LNES0119"),
    ("Ordospora_pajunii", "GCF_021821965.1", "strain FI-F-10"),
    ("Ordospora_colligata", "GCF_000803265.1", "strain OC4"),
    ("Ordospora_colligata", "GCA_052575955.1", "strain GB-LK1-1"),
    ("Ordospora_colligata", "GCA_004324935.1", "isolate GB-EP-1"),
    ("Ordospora_colligata", "GCA_004325055.1", "isolate FI-SK-17-1"),
    ("Ordospora_colligata", "GCA_004324945.1", "isolate NO-V-7"),
    ("Hamiltosporidium_tvaerminnensis", "GCA_022605425.2", "FI-OER-3-3 chromosome-level"),
    ("Hamiltosporidium_tvaerminnensis", "GCA_004325075.1", "isolate IL-G-3"),
    ("Hamiltosporidium_magnivora", "GCA_004325065.1", "isolate BE-OM-2"),
    ("Hamiltosporidium_magnivora", "GCA_004325035.1", "isolate IL-BN-2"),
    ("Conglomerata_obtusa", "GCA_052575995.1", "strain FI-SK-39 (syn. Larssonia obtusa)"),
    ("Gurleya_vavrai", "GCA_052575965.1", "strain CH-H"),
    ("Glugoides_intestinalis", "GCA_052576065.1", "strain KZ-23-1"),
    ("Mitosporidium_daphniae", "GCF_000760515.2", "strain UGP3"),
    ("Mitosporidium_daphniae", "GCA_052576055.1", "strain CH-H"),
    ("Binucleata_daphniae", "GCA_052576015.1", "strain BE-OM-3"),
    ("Catenaria", "GCA_002102555.1", "strain PL171 (nematode parasite; Blastocladiales reference)"),
    ("Coelomomyces", "GCA_026937265.1", "CIRM-AVA-1-Meiospore (mosquito/copepod alternating host)"),
    ("Daphnia_iridescent_virus_1", "GCF_900473875.1", "DIV-1 complete genome"),
]

def biosample_attr(rep, *keys):
    attrs = {a.get("name"): a.get("value") for a in rep.get("assembly_info", {}).get("biosample", {}).get("attributes", [])}
    for k in keys:
        if attrs.get(k):
            return attrs[k]
    return ""

def main():
    rows = []
    for label, acc, note in GENOMES:
        d = os.path.join(G, label); os.makedirs(d, exist_ok=True)
        rep = eutil.datasets(f"genome/accession/{acc}/dataset_report")["reports"][0]
        asm = rep["assembly_info"]; st = rep.get("assembly_stats", {})
        dest = os.path.join(d, f"{acc}_{re.sub(r'[^A-Za-z0-9._-]+', '_', asm.get('assembly_name',''))}.fna.gz")
        if not os.path.exists(dest):
            tmp = tempfile.mkdtemp(prefix="dl_", dir=os.path.join(OUT, "raw"))
            zp = os.path.join(tmp, "pkg.zip")
            with open(zp, "wb") as fh:
                fh.write(eutil.get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA"))
            with zipfile.ZipFile(zp) as z:
                members = [m for m in z.namelist() if m.endswith((".fna", ".fasta", ".fa"))]
                assert members, f"no fasta in {acc}"
                with gzip.open(dest, "wb") as out:
                    for m in members:
                        with z.open(m) as src:
                            shutil.copyfileobj(src, out)
            shutil.rmtree(tmp)
        pub = ""
        rows.append([label, rep["organism"].get("tax_id"), acc, "genome", asm.get("assembly_level"),
                     st.get("total_sequence_length"),
                     biosample_attr(rep, "host"), biosample_attr(rep, "geo_loc_name", "country"),
                     biosample_attr(rep, "collection_date"), biosample_attr(rep, "isolation_source"),
                     f"{rep['organism'].get('organism_name')} {asm.get('assembly_name')} ({note}; {asm.get('refseq_category','') or 'non-reference'}; contigN50={st.get('contig_n50')}; released {asm.get('release_date')})",
                     os.path.relpath(dest, OUT), rep["organism"].get("organism_name")])
        print(acc, "ok", file=sys.stderr)
    with open(os.path.join(OUT, "manifest_genomes.tsv"), "w") as fh:
        for r in rows:
            fh.write("\t".join(str(x if x is not None else "").replace("\t", " ") for x in r) + "\n")

if __name__ == "__main__":
    main()

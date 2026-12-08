"""Verify names in NCBI Taxonomy; write taxonomy_check.tsv. Usage: python3 -I taxcheck.py names.txt out.tsv"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eutil, xml.etree.ElementTree as ET
names = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
out = open(sys.argv[2], 'w')
out.write("query\tn_hits\ttaxid\tscientific_name\trank\tsynonyms_othernames\tlineage\tnuccore_count\tassembly_count\n")
for q in names:
    n, ids, _ = eutil.esearch("taxonomy", f'"{q}"[All Names]')
    if not ids:
        out.write(f"{q}\t0\t\t\t\t\t\t\t\n"); print(q, "NOT FOUND"); continue
    x = ET.fromstring(eutil.efetch("taxonomy", ids, "xml", "xml"))
    for t in x.findall("Taxon"):
        tid = t.findtext("TaxId"); sci = t.findtext("ScientificName"); rank = t.findtext("Rank")
        lin = t.findtext("Lineage") or ""
        on = []
        o = t.find("OtherNames")
        if o is not None:
            for c in o:
                if c.tag in ("Synonym","GenbankSynonym","EquivalentName","Includes","Anamorph","Teleomorph","GenbankAnamorph","Misspelling","Misnomer","Inpart","Acronym","CommonName","GenbankCommonName"):
                    on.append(f"{c.tag}:{c.text}")
                elif c.tag == "Name":
                    on.append(f"{c.findtext('ClassCDE')}:{c.findtext('DispName')}")
        nc, _, _ = eutil.esearch("nuccore", f"txid{tid}[Organism:exp]", retmax=0)
        na, _, _ = eutil.esearch("assembly", f"txid{tid}[Organism:exp]", retmax=0)
        out.write(f"{q}\t{n}\t{tid}\t{sci}\t{rank}\t{'; '.join(on)}\t{lin}\t{nc}\t{na}\n")
        print(q, tid, sci, rank, nc, na, '|', '; '.join(on)[:150])
out.close()

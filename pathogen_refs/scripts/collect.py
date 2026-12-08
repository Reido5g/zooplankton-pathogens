"""Collect marker / viral nucleotide records for zooplankton pathogens from NCBI nuccore.

Usage: python3 -I collect.py <outdir>
Writes raw GenBank to <outdir>/raw/, per-taxon FASTA to <outdir>/fasta/<group>/,
marker rows to <outdir>/manifest_markers.tsv and query log to <outdir>/queries.tsv.
Downloaded data are only parsed as text, never executed.
"""
import sys, os, re, json, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eutil

OUT = os.path.abspath(sys.argv[1])
RAW = os.path.join(OUT, "raw")
os.makedirs(RAW, exist_ok=True)
CAP = 200

NOWGS = "NOT wgs[filter] NOT tsa[filter] AND 100:60000[SLEN]"
MARK = ('(rRNA OR ribosomal OR "internal transcribed spacer" OR ITS1 OR ITS2 OR 16S OR 18S OR 28S OR 26S '
        'OR 5.8S OR SSU OR LSU OR "small subunit" OR "large subunit")')
HOSTQ = ('(Daphnia OR Ceriodaphnia OR Simocephalus OR Bosmina OR Moina OR Chydorus OR cladoceran* OR Cladocera '
         'OR copepod* OR Copepoda OR Cyclops OR Mesocyclops OR Macrocyclops OR Acanthocyclops OR Diaptomus '
         'OR Leptodiaptomus OR Skistodiaptomus OR Eudiaptomus OR Eurytemora OR rotifer* OR Rotifera OR Brachionus '
         'OR Keratella OR Asplanchna OR Philodina OR Adineta OR zooplankton OR Holopedium OR Bythotrephes)')
HOSTRE = re.compile(r'daphni|ceriodaphnia|simocephalus|bosmina|moina|chydorus|cladocer|copepod|diaptom|'
                    r'eurytemora|calanoid|rotifer|brachionus|keratella|asplanchna|philodina|adineta|'
                    r'zooplankton|holopedium|bythotrephes|harpacticoid', re.I)


CYCLO = re.compile(r"\bCyclops\b|cyclopoid|Megacyclops|Macrocyclops|Acanthocyclops|Mesocyclops|Eucyclops|Orthocyclops|Paracyclops|Diacyclops|Thermocyclops|Tropocyclops")
PARCOP = re.compile(r"Lepeophtheirus|Caligus|Lernaea|Ergasilus|Tigriopus|Calanus|Pseudocalanus|Paracalanus|Temora|Oithona|Centropages|Corycaeus|Acartia|Eurytemora|Limnocalanus|Epischura", re.I)

def zoo(text):
    """True if text names a zooplankton host (case-sensitive for Cyclops; ignores plant 'Acacia cyclops' etc.)."""
    t = re.sub(r"Acacia cyclops|Amanita[^|]*cyclops", " ", text, flags=re.I)
    return bool(HOSTRE.search(t) or CYCLO.search(t) or PARCOP.search(t))

def std(tid, extra=""):
    """Standard marker query for a taxid: non-WGS/TSA genomic or rRNA records, plus any marker-keyword hit."""
    return [f"txid{tid}[Organism:exp] {extra} {NOWGS} AND (biomol_genomic[PROP] OR biomol_rrna[PROP])",
            f"txid{tid}[Organism:exp] {extra} {NOWGS} AND {MARK}"]

# label, group, taxid, queries, mode
#   mode: 'taxon'  - all hits go to label
#         'host'   - keep only hits with a zooplankton host/source; label = organism name
#         'mbic'   - M. bicuspidata split (Daphnia-derived / type / other)
#         'virus'  - viral record; label = organism name
TAXA = [
    ("Pasteuria_ramosa", "bacteria", 225322, std(225322), "taxon"),
    ("Spirobacillus_cienkowskii", "bacteria", 495819, std(495819), "taxon"),
    ("white_bacterial_disease_agent", "bacteria", "", ['"white bacterial disease"', 'Bacteria[Organism] AND "white bacterial"'], "taxon"),
    ("Australozyma_monospora", "yeast", 3459182, std(3459182), "taxon"),
    ("Metschnikowia_bicuspidata", "yeast", 27322,
     std(27322) + ['(Metschnikowia[Organism] OR Australozyma[Organism]) AND ' + HOSTQ + ' ' + NOWGS], "mbic"),
    ("Ordospora_pajunii", "microsporidia", 3039483, std(3039483), "taxon"),
    ("Ordospora_colligata", "microsporidia", 174685, std(174685), "taxon"),
    ("Ordospora_other", "microsporidia", 174684, std(174684, "NOT txid3039483[Organism:exp] NOT txid174685[Organism:exp]"), "taxon"),
    ("Hamiltosporidium_tvaerminnensis", "microsporidia", 1176355, std(1176355), "taxon"),
    ("Hamiltosporidium_magnivora", "microsporidia", 148818, std(148818), "taxon"),
    ("Hamiltosporidium_other", "microsporidia", 1176354, std(1176354, "NOT txid1176355[Organism:exp] NOT txid148818[Organism:exp]"), "taxon"),
    ("Conglomerata_obtusa", "microsporidia", 2483382, std(2483382), "taxon"),
    ("Gurleya_vavrai", "microsporidia", 174688, std(174688), "taxon"),
    ("Gurleya_other", "microsporidia", 174687, std(174687, "NOT txid174688[Organism:exp]"), "taxon"),
    ("Berwaldia_schaefernai", "microsporidia", 191602, std(191602), "taxon"),
    ("Berwaldia_other", "microsporidia", 191601, std(191601, "NOT txid191602[Organism:exp]"), "taxon"),
    ("Glugoides_intestinalis", "microsporidia", 174680, std(174680), "taxon"),
    ("Mitosporidium_daphniae", "microsporidia", 1485682, std(1485682), "taxon"),
    ("Binucleata_daphniae", "microsporidia", 478975, std(478975), "taxon"),
    ("Agglomerata", "microsporidia", 1818887, std(1818887), "taxon"),
    ("Marssoniella_elegans", "microsporidia", 257491, std(257491), "taxon"),
    ("Daphniaspora", "microsporidia", 3611057, std(3611057), "taxon"),
    ("Hyalinocysta_chapmani", "microsporidia", 200885, std(200885), "taxon"),
    ("Amblyospora", "microsporidia", 33687, std(33687), "taxon"),
    ("HOST:Microsporidia", "microsporidia", 6029, [f"txid6029[Organism:exp] AND {HOSTQ} {NOWGS}"], "host"),
    ("Blastulidium_paedophthorum", "oomycetes", 1672053, std(1672053), "taxon"),
    ("Sommerstorffia", "oomycetes", 3126143, std(3126143), "taxon"),
    ("HOST:Oomycota", "oomycetes", 4762, [f"txid4762[Organism:exp] AND {HOSTQ} {NOWGS}"], "host"),
    ("Polycaryum_laeve", "chytrids_fungi", "", ['Polycaryum[Organism]', '"Polycaryum laeve"'], "taxon"),
    ("Catenaria", "chytrids_fungi", 109875, std(109875), "taxon"),
    ("Coelomomyces", "chytrids_fungi", 143959, std(143959), "taxon"),
    ("Rotiferophthora", "chytrids_fungi", 132150, std(132150), "taxon"),
    ("HOST:Fungi", "chytrids_fungi", 4751, [f"txid4751[Organism:exp] AND {HOSTQ} {NOWGS}"], "host"),
    ("Caullerya_mesnili", "ichthyosporea", 2547588, std(2547588), "taxon"),
    ("Amoebidium_parasiticum", "ichthyosporea", 4881, [f"txid4881[Organism:exp] {NOWGS} AND {MARK}",
                                                      f"txid4881[Organism:exp] {NOWGS} AND biomol_genomic[PROP]"], "taxon"),
    ("Ellobiopsidae", "other_protists", 3095336, std(3095336), "taxon"),
    ("Blastodinium", "other_protists", 363324, std(363324), "taxon"),
    ("HOST:Syndiniales", "other_protists", 88547, [f"txid88547[Organism:exp] AND {HOSTQ} {NOWGS}"], "host"),
    ("Daphnia_iridescent_virus_1", "viruses", 2849721, ["txid2849721[Organism:exp]"], "taxon"),
    ("white_fat_cell_disease", "viruses", "", ['"white fat cell"', '"Daphnia iridescent"'], "taxon"),
]
VIRUS_HOST_FILES = ["vv_6665.csv", "vv_6830.csv", "vv_10190.csv"]  # NCBI Virus exports (host lineage Cladocera/Copepoda/Rotifera)

# ---------------- GenBank parsing ----------------
def parse_gb(text):
    for chunk in text.split("\n//"):
        if "LOCUS" not in chunk:
            continue
        r = {"quals": collections.defaultdict(list), "feat": [], "refs": []}
        lines = chunk.strip("\n").split("\n")
        sec = None; seq = []; curfeat = None; curq = None; deflines = []
        for ln in lines:
            if ln.startswith("LOCUS"):
                p = ln.split(); r["locus"] = p[1]; r["div"] = p[-2] if len(p) > 5 else ""; r["moltype"] = ln
                sec = "LOCUS"
            elif ln.startswith("DEFINITION"):
                deflines = [ln[12:].strip()]; sec = "DEF"
            elif ln.startswith("VERSION"):
                r["acc"] = ln.split()[1]; sec = None
            elif ln.startswith("  ORGANISM"):
                r["organism"] = ln[12:].strip(); sec = "ORG"
            elif ln.startswith("  TITLE"):
                r["refs"].append(ln[12:].strip()); sec = "TITLE"
            elif ln.startswith("FEATURES"):
                sec = "FEAT"
            elif ln.startswith("ORIGIN"):
                sec = "SEQ"
            elif sec == "SEQ":
                seq.append(re.sub(r"[^A-Za-z]", "", ln))
            elif ln.startswith("            ") and sec == "DEF":
                deflines.append(ln.strip())
            elif ln.startswith("            ") and sec == "TITLE":
                r["refs"][-1] += " " + ln.strip()
            elif sec == "FEAT":
                if len(ln) > 5 and ln[5] != " " and ln.startswith("     "):
                    curfeat = {"type": ln[5:21].strip(), "loc": ln[21:].strip(), "q": collections.defaultdict(list)}
                    r["feat"].append(curfeat); curq = None
                elif ln.startswith("                     /"):
                    m = re.match(r"\s+/([^=]+)=?(.*)", ln)
                    curq = m.group(1); v = m.group(2).strip('"')
                    curfeat["q"][curq].append(v)
                elif ln.startswith("                     ") and curq:
                    sep = "" if curq == "translation" else " "
                    curfeat["q"][curq][-1] = (curfeat["q"][curq][-1] + sep + ln.strip()).strip('"')
            elif not ln.startswith(" "):
                sec = None
        r["definition"] = " ".join(deflines).rstrip(".")
        r["seq"] = "".join(seq).upper()
        src = next((f for f in r["feat"] if f["type"] == "source"), None)
        if src:
            r["quals"] = src["q"]
        yield r

def q1(r, k):
    v = r["quals"].get(k)
    return v[0] if v else ""

def country(r):
    return q1(r, "geo_loc_name") or q1(r, "country")

def is_na(c):
    return bool(re.match(r"\s*(USA|Canada|Mexico)\b", c or ""))

# ---------------- marker classification ----------------
GENES = [
    ("gyrB", r"\bgyrB\b|gyrase subunit B"), ("rpoB", r"\brpoB\b|RNA polymerase subunit beta\b"),
    ("recA", r"\brecA\b"), ("EF1a", r"elongation factor 1[- ]?alpha|\bTEF1?\b|\bEF1a\b|\btef1"),
    ("EF-Tu", r"\btuf\b|elongation factor Tu"), ("RPB1", r"\bRPB1\b|polymerase II largest"),
    ("RPB2", r"\bRPB2\b|polymerase II second largest"), ("beta-tubulin", r"beta[- ]tubulin|\btub2\b|\bTUB2\b|\bbtub"),
    ("alpha-tubulin", r"alpha[- ]tubulin"), ("actin", r"\bactin\b"), ("HSP70", r"heat shock protein 70|\bhsp70\b"),
    ("HSP90", r"\bhsp90\b|heat shock protein 90"), ("COI", r"\bCOI\b|\bcox1\b|cytochrome (c )?oxidase subunit (1|I)\b"),
    ("COII", r"\bcox2\b|\bCOII\b|cytochrome (c )?oxidase subunit (2|II)\b"), ("cytb", r"\bcytb\b|cytochrome b\b"),
    ("EF2", r"elongation factor 2\b|\bEF-?2\b"), ("MCM7", r"\bMCM7\b"), ("TSR1", r"\bTSR1\b"),
    ("collagen-like", r"collagen"), ("sporulation_gene", r"\bspo|\bsig[EFGK]\b|sporulation"),
    ("ATP_synthase", r"ATP synthase|\batp[0-9A-H]"), ("mt_genome", r"mitochondrial chromosome|mitochondrion, complete genome"),
    ("COIII", r"\bcox3\b|oxidase subunit (3|III)\b"),
    ("MCP", r"major capsid protein"), ("PTP", r"polar tube protein"), ("SWP", r"spore wall protein"),
]

def classify(r, kingdom):
    texts = [r["definition"]]
    for f in r["feat"]:
        if f["type"] in ("rRNA", "misc_RNA", "gene", "CDS", "misc_feature"):
            texts += f["q"].get("product", []) + f["q"].get("gene", []) + f["q"].get("note", [])
    t = " | ".join(texts)
    t = re.sub(r"(small|large)?[ -]?(subunit )?ribosomal protein[^|]*", " ", t, flags=re.I)
    t = re.sub(r"\b(40S|60S|30S|50S)\b", " ", t)
    if kingdom == "virus":
        return "viral_complete_genome" if (len(r["seq"]) > 100000 or re.search(r"complete genome|complete sequence|genome assembly|segment.*complete", r["definition"], re.I)) else "viral_partial"
    mito = bool(re.search(r"mitochondri", t, re.I))
    ssu = re.search(r"\b16S\b|\b18S\b|small subunit ribosomal|\bSSU\b|small subunit rRNA|RNA small subunit", t, re.I)
    lsu = re.search(r"\b23S\b|\b28S\b|\b26S\b|\b25S\b|large subunit ribosomal|\bLSU\b|large subunit rRNA|RNA large subunit", t, re.I)
    its = re.search(r"internal transcribed spacer|\bITS[12]?\b|5\.8S|intergenic spacer|\bIGS\b", t, re.I)
    if mito and (ssu or lsu) and not its and not re.search(r"\b18S\b|\b28S\b|\b16S\b(?!.*mitochondri)", r["definition"]):
        return "mt_rRNA"
    if ssu or lsu or its:
        s = ("16S" if kingdom == "bacteria" else "18S") if ssu else None
        l = ("23S" if kingdom == "bacteria" else "28S") if lsu else None
        i = "ITS" if its else None
        parts = [p for p in (s, i, l) if p]
        if s and l:
            return "rRNA_operon"
        return "-".join(parts)
    for name, rx in GENES:
        if re.search(rx, t, re.I):
            return name
    return "other"

PRIO = {"rRNA_operon": 0, "16S": 1, "18S": 1, "18S-ITS": 1, "ITS-28S": 1, "16S-ITS": 1, "ITS-23S": 1, "ITS": 2, "28S": 2, "23S": 2,
        "viral_complete_genome": 0, "viral_partial": 3}

def safe(s):
    return re.sub(r"[^A-Za-z0-9.\-]+", "_", s).strip("_")

def kingdom_of(group):
    return {"bacteria": "bacteria", "viruses": "virus"}.get(group, "euk")

# ---------------- main ----------------
def fetch_ids(ids, cachefile):
    if os.path.exists(cachefile):
        return open(cachefile).read()
    txt = eutil.efetch("nuccore", ids, "gb", batch=100) if ids else ""
    with open(cachefile, "w") as fh:
        fh.write(txt)
    return txt

def main():
    qlog = open(os.path.join(OUT, "queries.tsv"), "w")
    qlog.write("label\tquery\tquery_translation\tn_hits\n")
    seen = set()
    rows = []  # (label, group, taxid, rec, marker)
    for label, group, tid, queries, mode in TAXA:
        ids = []
        for q in queries:
            n, got, qt = eutil.esearch("nuccore", q, retmax=10000)
            qlog.write(f"{label}\t{q}\t{qt}\t{n}\n"); qlog.flush()
            print(f"{label}: {n} hits for {q[:90]}", file=sys.stderr)
            ids += [i for i in got if i not in ids]
        txt = fetch_ids(ids, os.path.join(RAW, safe(label) + ".gb"))
        kg = kingdom_of(group)
        for r in parse_gb(txt):
            if r["acc"] in seen or not r["seq"] or r["div"] == "PAT" or (group != "viruses" and re.search(r"\bmRNA\b", r.get("moltype", ""))) or r["acc"][:3] in ("XM_", "XR_", "NM_"):
                continue
            ctx = " ".join([q1(r, "host"), q1(r, "isolation_source"), " ".join(r["quals"].get("note", [])), r["definition"]] + r["refs"])
            org = r.get("organism", "")
            lab = label
            if mode == "host":
                host = q1(r, "host")
                if host:   # explicit host qualifier must be a zooplankter
                    ok = bool(zoo(host))
                elif group == "chytrids_fungi":   # fungi: require explicit host (drops free-living yeasts/moulds isolated from plankton)
                    ok = False
                else:      # microsporidia/oomycetes/syndinians often lack /host: use source, note, definition, reference titles
                    ok = bool(zoo(" ".join([q1(r, "isolation_source"), " ".join(r["quals"].get("note", [])),
                                            r["definition"].replace(org, " ")] + r["refs"])))
                if not ok or re.search(r"uncultured|environmental|metagenome", org, re.I) or r["definition"].startswith("TLS:"):
                    continue
                lab = safe(org) + "_ex_zooplankton"
            elif mode == "mbic":
                strain = " ".join(r["quals"].get("strain", []) + r["quals"].get("culture_collection", []) + r["quals"].get("isolate", []) + r["quals"].get("type_material", []))
                if re.search(r"CBS[ :]?5575\b|YB-4993", strain) or r["quals"].get("type_material"):
                    lab = "Metschnikowia_bicuspidata_type_material"
                elif zoo(ctx):
                    lab = "Metschnikowia_bicuspidata_Daphnia-derived"
                elif "Metschnikowia bicuspidata" in org:
                    lab = "Metschnikowia_bicuspidata_other"
                else:
                    continue
            seen.add(r["acc"])
            rows.append((lab, group, tid, r, classify(r, kg)))
        print(f"  -> parsed; running total {len(rows)}", file=sys.stderr)

    # viruses with zooplankton host lineage (NCBI Virus export)
    vacc = []
    for fn in VIRUS_HOST_FILES:
        with open(os.path.join(OUT, "raw", fn)) as fh:
            for d in csv.DictReader(fh):
                if d["Host_s"].startswith("Sida"):  # Sida = plant genus homonym (begomovirus hosts), not the cladoceran
                    continue
                vacc.append(d["AccVer_s"])
    qlog.write("viruses_by_host\tNCBI Virus HostLineageId_ss:(6665|6830|10190), excluding host 'Sida' (plant homonym)\t\t%d\n" % len(vacc))
    txt = fetch_ids(vacc, os.path.join(RAW, "viruses_by_host.gb"))
    for r in parse_gb(txt):
        if r["acc"] in seen:
            continue
        seen.add(r["acc"])
        rows.append((safe(r["organism"]), "viruses", "", r, classify(r, "virus")))
    qlog.close()

    # dedupe identical sequences within label+marker, cap per label
    bylab = collections.defaultdict(list)
    for row in rows:
        bylab[row[0]].append(row)
    dropped = collections.Counter(); kept = []
    for lab, lst in bylab.items():
        lst.sort(key=lambda x: (not is_na(country(x[3])), PRIO.get(x[4], 2 if x[4] != "other" else 5), -len(x[3]["seq"])))
        uniq = {}; out = []
        for row in lst:
            key = (row[4], row[3]["seq"])
            if key in uniq:
                dropped[(lab, "duplicate")] += 1; continue
            uniq[key] = 1; out.append(row)
        if len(out) > CAP:
            out.sort(key=lambda x: (PRIO.get(x[4], 2 if x[4] != "other" else 5), not is_na(country(x[3])), -len(x[3]["seq"])))
            dropped[(lab, "over_cap")] += len(out) - CAP
            out = out[:CAP]
        kept += out

    mf = open(os.path.join(OUT, "manifest_markers.tsv"), "w")
    handles = {}
    for lab, group, tid, r, marker in kept:
        taxid = next((x.split(":")[1] for x in r["quals"].get("db_xref", []) if x.startswith("taxon:")), tid)
        rel = os.path.join("fasta", group, f"{safe(lab)}_{marker}.fasta")
        if rel not in handles:
            os.makedirs(os.path.join(OUT, "fasta", group), exist_ok=True)
            handles[rel] = open(os.path.join(OUT, rel), "w")
        host = q1(r, "host") or "NA"; c = country(r) or "NA"
        hdr = f">{r['acc']} {safe(r.get('organism',''))}|{marker}|{safe(host)}|{safe(c)}"
        handles[rel].write(hdr + "\n" + "\n".join(r["seq"][i:i+80] for i in range(0, len(r["seq"]), 80)) + "\n")
        ref = r["refs"][0] if r["refs"] and r["refs"][0] != "Direct Submission" else (r["refs"][1] if len(r["refs"]) > 1 else (r["refs"][0] if r["refs"] else ""))
        mf.write("\t".join(str(x).replace("\t", " ") for x in [
            lab, taxid, r["acc"], "genome" if marker == "viral_complete_genome" else "marker", marker, len(r["seq"]), q1(r, "host"), country(r),
            q1(r, "collection_date"), q1(r, "isolation_source"), (r["definition"] + " || " + ref), rel, r.get("organism", "")]) + "\n")
    for h in handles.values():
        h.close()
    mf.close()
    with open(os.path.join(OUT, "dropped_counts.tsv"), "w") as fh:
        for (lab, why), n in sorted(dropped.items()):
            fh.write(f"{lab}\t{why}\t{n}\n")
    print("kept", len(kept), "dropped", sum(dropped.values()), file=sys.stderr)

if __name__ == "__main__":
    main()

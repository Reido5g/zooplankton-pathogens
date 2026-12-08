"""Merge manifests, build all_markers.fasta and a per-taxon summary. Usage: python3 -I finalize.py <outdir>"""
import sys, os, re, glob, collections

OUT = os.path.abspath(sys.argv[1])
HDR = ["taxon", "ncbi_taxid", "accession", "type", "marker", "length", "host", "country", "collection_date",
       "isolation_source", "title_reference", "file", "organism"]
rows = []
for fn in ("manifest_genomes.tsv", "manifest_markers.tsv"):
    for ln in open(os.path.join(OUT, fn)):
        rows.append(ln.rstrip("\n").split("\t"))
with open(os.path.join(OUT, "manifest.tsv"), "w") as fh:
    fh.write("\t".join(HDR) + "\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

# combined marker FASTA (includes viral nucleotide records; excludes assemblies in genomes/)
n = 0
with open(os.path.join(OUT, "all_markers.fasta"), "w") as out:
    for fn in sorted(glob.glob(os.path.join(OUT, "fasta", "*", "*.fasta"))):
        for ln in open(fn):
            if ln.startswith(">"):
                n += 1
            out.write(ln)
print("all_markers.fasta records:", n)

na = lambda c: bool(re.match(r"\s*(USA|Canada|Mexico)\b", c or ""))
S = collections.OrderedDict()
for r in rows:
    d = dict(zip(HDR, r))
    group = d["file"].split("/")[1] if d["file"].startswith("fasta/") else "genome"
    s = S.setdefault(d["taxon"], {"genomes": 0, "markers": 0, "na": 0, "markers_list": collections.Counter(), "na_acc": []})
    if d["file"].startswith("genomes/"):
        s["genomes"] += 1
    else:
        s["markers"] += 1; s["markers_list"][d["marker"]] += 1
    if na(d["country"]):
        s["na"] += 1; s["na_acc"].append(f'{d["accession"]} ({d["country"]}; host {d["host"] or "NA"})')
with open(os.path.join(OUT, "summary_counts.tsv"), "w") as fh:
    fh.write("taxon\tgenomes\tmarker_seqs\tnorth_american_records\tmarkers_breakdown\n")
    for t, s in S.items():
        fh.write(f'{t}\t{s["genomes"]}\t{s["markers"]}\t{s["na"]}\t{", ".join(f"{k}:{v}" for k, v in s["markers_list"].most_common())}\n')
with open(os.path.join(OUT, "north_american_records.tsv"), "w") as fh:
    fh.write("taxon\trecords\n")
    for t, s in S.items():
        for a in s["na_acc"]:
            fh.write(f"{t}\t{a}\n")

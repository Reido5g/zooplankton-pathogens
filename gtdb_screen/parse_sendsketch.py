"""Convert BBSketch SendSketch format=2 printtaxa=t records=1 output to TSV."""
import sys
out = sys.stdout
cols = ["contig", "contig_bp", "contig_gc", "WKID", "KID", "ANI", "SSU", "complt", "contam",
        "matches", "taxid", "ref_genome_size", "taxname", "domain", "phylum", "class",
        "order", "family", "genus", "species"]
out.write("\t".join(cols) + "\n")
q = None
for line in open(sys.argv[1]):
    line = line.rstrip("\n")
    if line.startswith("Query:"):
        if q and not q.get("hit"):
            out.write("\t".join([q["id"], q["bp"], q["gc"]] + ["NA"] * (len(cols) - 3)) + "\n")
        f = dict(x.split(":", 1) for x in line.split("\t") if ":" in x)
        q = {"id": f["Query"].strip(), "bp": f.get("Bases", "").strip(), "gc": f.get("GC", "").strip(), "hit": False}
    elif q and line and not line.startswith("WKID") and not line.startswith("No hits"):
        p = line.split("\t")
        if len(p) < 13:
            continue
        rank = {k: "" for k in "dpcofgs"}
        for t in p[12].split(";"):
            if ":" in t:
                k, v = t.split(":", 1)
                rank[k] = v
        out.write("\t".join([q["id"], q["bp"], q["gc"], p[0].rstrip("%"), p[1].rstrip("%"), p[2].rstrip("%"),
                             p[3].rstrip("%"), p[4].rstrip("%"), p[5].rstrip("%"), p[6], p[8], p[9], p[11]]
                            + [rank[k] for k in "dpcofgs"]) + "\n")
        q["hit"] = True
if q and not q.get("hit"):
    out.write("\t".join([q["id"], q["bp"], q["gc"]] + ["NA"] * (len(cols) - 3)) + "\n")

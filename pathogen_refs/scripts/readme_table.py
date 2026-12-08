import sys
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
print("| taxon (file label) | genomes | marker seqs | N. American (country qualifier) | marker breakdown |")
print("|---|---|---|---|---|")
for r in rows: print(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} |")

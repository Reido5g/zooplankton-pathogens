#!/usr/bin/env python3
"""Summarize per-sample raw-read alignments against zooplankton pathogen references.

Reads compact gzipped TSVs from run-read-map-grex.sh and writes:
  - reads_summary_by_taxon.tsv       : pooled per-taxon + best-assembly breadth of coverage
  - reads_by_assembly.tsv            : pooled per-assembly breadth, depth, and 10-kb window spread
  - reads_by_sample_taxon.tsv        : per-sample (flowcell_bc) x taxon counts and genome breadth
  - reads_top_samples_detail.tsv     : per-sample x assembly breakdown for top genome hits
"""

import argparse
import glob
import gzip
import os
from collections import defaultdict


def merge_intervals_and_windows(intervals, win_size=10000):
    """Return (covered_bp, n_windows_hit) for a list of (start, end) intervals."""
    if not intervals:
        return 0, 0
    intervals.sort()
    cov = 0
    cur_s, cur_e = intervals[0]
    wins = set()
    for s, e in intervals[1:]:
        if s <= cur_e:
            if e > cur_e:
                cur_e = e
        else:
            cov += cur_e - cur_s
            for w in range(cur_s // win_size, (cur_e - 1) // win_size + 1):
                wins.add(w)
            cur_s, cur_e = s, e
    cov += cur_e - cur_s
    for w in range(cur_s // win_size, (cur_e - 1) // win_size + 1):
        wins.add(w)
    return cov, len(wins)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-sample-dir", required=True)
    ap.add_argument("--ref-lengths", required=True)
    ap.add_argument("--sample-dirs", required=True)
    ap.add_argument("--group-tsv", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    # 1. Parse reference lengths -> total length & 10-kb window count per (taxon, assembly)
    asm_len = defaultdict(int)
    asm_wins = defaultdict(int)
    asm_to_taxon = {}
    with open(args.ref_lengths) as f:
        for line in f:
            tname, length = line.rstrip("\n").split("\t")
            length = int(length)
            parts = tname.split("|")
            if parts[0] == "G" and len(parts) >= 4:
                taxon, asm = parts[1], parts[2]
                asm_len[(taxon, asm)] += length
                asm_wins[(taxon, asm)] += (length + 9999) // 10000
                asm_to_taxon[asm] = taxon

    # 2. Sample metadata (bytes + project + habitat) aggregated by flowcell_bc
    run_bc_meta = {}
    if os.path.exists(args.group_tsv):
        with open(args.group_tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 4:
                    run_bc_meta[(p[0], p[1])] = (p[2], p[3])

    fbc_bytes = defaultdict(int)
    fbc_projects = defaultdict(set)
    fbc_habitats = defaultdict(set)
    fbc_runs = defaultdict(int)
    with open(args.sample_dirs) as f:
        hdr = f.readline()
        for line in f:
            run, bc, fbc, b, nf, _ = line.rstrip("\n").split("\t")
            fbc_bytes[fbc] += int(b)
            fbc_runs[fbc] += 1
            proj, hab = run_bc_meta.get((run, bc), ("?", "?"))
            fbc_projects[fbc].add(proj)
            fbc_habitats[fbc].add(hab)

    # 3. Accumulators
    # Primary read stats: keyed by (taxon, ref_type) and (fbc, taxon, ref_type)
    # Strict criteria:
    #   genome (G): aln_len >= 1000 and ident >= 0.90
    #   marker (M): aln_len >= 400 and ident >= 0.90
    pooled_taxon = defaultdict(lambda: [0, 0, 0, 0.0, 0.0])  # [n_rel, n_str, bp_rel, sum_id_str, best_id]
    sample_taxon = defaultdict(lambda: [0, 0, 0, 0.0, 0.0])

    # Pooled intervals per (taxon, asm, seqid) for breadth of coverage (all P+S hits)
    pooled_ivs_rel = defaultdict(list)
    pooled_ivs_str = defaultdict(list)
    pooled_asm_reads = defaultdict(lambda: [0, 0, 0])  # [n_rel_any, n_str_any, bp_str_any]

    # Per-sample intervals for strict genome hits: (fbc, taxon, asm, seqid) -> [(s,e)]
    # Only store strict genome alignments to keep memory tiny!
    sample_ivs_str = defaultdict(list)
    sample_asm_str_counts = defaultdict(lambda: [0, 0])  # [n_str_any, bp_str_any]

    # Track unique samples per taxon
    taxon_samples_str = defaultdict(set)
    taxon_samples_rel = defaultdict(set)

    files = sorted(glob.glob(os.path.join(args.per_sample_dir, "*.tsv.gz")))
    print(f"Reading {len(files)} per-sample alignment files...")

    for idx, path in enumerate(files, 1):
        with gzip.open(path, "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 16:
                    continue
                fbc = p[1]
                tname = p[7]
                tstart = int(p[9])
                tend = int(p[10])
                aln_len = int(p[12])
                tp = p[14]
                ident = float(p[15])

                tparts = tname.split("|")
                rtype = tparts[0]
                if rtype == "G":
                    taxon = tparts[1]
                    asm = tparts[2]
                    seqid = tparts[3]
                    is_strict = (aln_len >= 1000 and ident >= 0.90)
                else:
                    taxon = tparts[2] if len(tparts) > 2 else "unknown"
                    asm = ""
                    seqid = tparts[1] if len(tparts) > 1 else tname
                    is_strict = (aln_len >= 400 and ident >= 0.90)

                # Primary alignments count each read once
                if tp == "P":
                    tk = (taxon, rtype)
                    st = pooled_taxon[tk]
                    st[0] += 1
                    st[2] += aln_len
                    if ident > st[4]:
                        st[4] = ident
                    taxon_samples_rel[tk].add(fbc)

                    sk = (fbc, taxon, rtype)
                    sst = sample_taxon[sk]
                    sst[0] += 1
                    sst[2] += aln_len
                    if ident > sst[4]:
                        sst[4] = ident

                    if is_strict:
                        st[1] += 1
                        st[3] += ident
                        sst[1] += 1
                        sst[3] += ident
                        taxon_samples_str[tk].add(fbc)

                # Breadth intervals on genome assemblies use P + S so strain-sharing reads aren't lost
                if rtype == "G":
                    ak = (taxon, asm)
                    pooled_ivs_rel[(taxon, asm, seqid)].append((tstart, tend))
                    pa = pooled_asm_reads[ak]
                    pa[0] += 1
                    if is_strict:
                        pooled_ivs_str[(taxon, asm, seqid)].append((tstart, tend))
                        pa[1] += 1
                        pa[2] += aln_len
                        sample_ivs_str[(fbc, taxon, asm, seqid)].append((tstart, tend))
                        sa = sample_asm_str_counts[(fbc, taxon, asm)]
                        sa[0] += 1
                        sa[1] += aln_len

        if idx % 100 == 0 or idx == len(files):
            print(f"  parsed {idx}/{len(files)} files")

    # 4. Compute pooled breadth per assembly
    asm_cov_rel = defaultdict(lambda: [0, 0])  # [bp, wins]
    for (taxon, asm, seqid), ivs in pooled_ivs_rel.items():
        bp, w = merge_intervals_and_windows(ivs)
        asm_cov_rel[(taxon, asm)][0] += bp
        asm_cov_rel[(taxon, asm)][1] += w

    asm_cov_str = defaultdict(lambda: [0, 0])
    for (taxon, asm, seqid), ivs in pooled_ivs_str.items():
        bp, w = merge_intervals_and_windows(ivs)
        asm_cov_str[(taxon, asm)][0] += bp
        asm_cov_str[(taxon, asm)][1] += w

    # Write reads_by_assembly.tsv
    asm_rows = []
    for (taxon, asm), glen in asm_len.items():
        n_rel, n_str, bp_str = pooled_asm_reads.get((taxon, asm), [0, 0, 0])
        rel_bp, rel_w = asm_cov_rel.get((taxon, asm), [0, 0])
        str_bp, str_w = asm_cov_str.get((taxon, asm), [0, 0])
        tot_w = asm_wins[(taxon, asm)]
        asm_rows.append((
            100.0 * str_bp / glen if glen else 0.0,
            n_str,
            taxon, asm, glen, n_rel, n_str, bp_str,
            rel_bp, 100.0 * rel_bp / glen if glen else 0.0, rel_w,
            str_bp, 100.0 * str_bp / glen if glen else 0.0, str_w, tot_w,
            bp_str / glen if glen else 0.0
        ))
    asm_rows.sort(key=lambda x: (-x[0], -x[1]))

    best_asm_for_taxon = {}
    with open(os.path.join(args.out_dir, "reads_by_assembly.tsv"), "w") as out:
        out.write(
            "taxon\tassembly\tgenome_len\talns_relaxed\talns_strict\taligned_bp_strict\t"
            "cov_bp_relaxed\tcov_pct_relaxed\twins10k_relaxed\t"
            "cov_bp_strict\tcov_pct_strict\twins10k_strict\ttotal_wins10k\tmean_depth_strict\n"
        )
        for r in asm_rows:
            (_, _, taxon, asm, glen, n_rel, n_str, bp_str,
             rel_bp, rel_pct, rel_w, str_bp, str_pct, str_w, tot_w, mdepth) = r
            out.write(
                f"{taxon}\t{asm}\t{glen}\t{n_rel}\t{n_str}\t{bp_str}\t"
                f"{rel_bp}\t{rel_pct:.3f}\t{rel_w}\t"
                f"{str_bp}\t{str_pct:.3f}\t{str_w}\t{tot_w}\t{mdepth:.4f}\n"
            )
            if taxon not in best_asm_for_taxon:
                best_asm_for_taxon[taxon] = (asm, glen, str_bp, str_pct, str_w, tot_w, rel_pct)

    # 5. Compute per-sample x assembly strict breadth
    samp_asm_cov = defaultdict(lambda: [0, 0])
    for (fbc, taxon, asm, seqid), ivs in sample_ivs_str.items():
        bp, w = merge_intervals_and_windows(ivs)
        samp_asm_cov[(fbc, taxon, asm)][0] += bp
        samp_asm_cov[(fbc, taxon, asm)][1] += w

    # Best assembly per (fbc, taxon)
    samp_best_asm = {}
    for (fbc, taxon, asm), (bp, w) in samp_asm_cov.items():
        glen = asm_len[(taxon, asm)]
        pct = 100.0 * bp / glen if glen else 0.0
        prev = samp_best_asm.get((fbc, taxon))
        if prev is None or pct > prev[3]:
            samp_best_asm[(fbc, taxon)] = (asm, glen, bp, pct, w, asm_wins[(taxon, asm)])

    # Find top sample per (taxon, rtype)
    top_sample_for_taxon = {}
    for (fbc, taxon, rtype), st in sample_taxon.items():
        key = (taxon, rtype)
        score = (st[1], st[0])
        prev = top_sample_for_taxon.get(key)
        if prev is None or score > prev[0]:
            top_sample_for_taxon[key] = (score, fbc, st[1], st[0])

    # Write reads_summary_by_taxon.tsv
    tax_rows = []
    for (taxon, rtype), st in pooled_taxon.items():
        n_rel, n_str, bp_rel, sum_id_str, best_id = st
        mean_id_str = (sum_id_str / n_str) if n_str > 0 else 0.0
        n_samp_rel = len(taxon_samples_rel[(taxon, rtype)])
        n_samp_str = len(taxon_samples_str[(taxon, rtype)])
        top_info = top_sample_for_taxon.get((taxon, rtype))
        top_fbc = top_info[1] if top_info else "NA"
        top_str = top_info[2] if top_info else 0
        top_rel = top_info[3] if top_info else 0
        if rtype == "G" and taxon in best_asm_for_taxon:
            asm, glen, sbp, spct, sw, tw, rpct = best_asm_for_taxon[taxon]
        else:
            asm, glen, sbp, spct, sw, tw, rpct = ("NA", 0, 0, 0.0, 0, 0, 0.0)
        tax_rows.append((
            rtype == "G", spct, n_str, n_rel,
            taxon, rtype, n_rel, n_str, bp_rel, mean_id_str, best_id,
            n_samp_rel, n_samp_str, top_fbc, top_str, top_rel,
            asm, glen, sbp, spct, sw, tw, rpct
        ))
    tax_rows.sort(key=lambda x: (-int(x[0]), -x[1], -x[2], -x[3]))

    with open(os.path.join(args.out_dir, "reads_summary_by_taxon.tsv"), "w") as out:
        out.write(
            "taxon\tref_type\treads_relaxed\treads_strict\taligned_bp_relaxed\t"
            "mean_ident_strict\tbest_ident\tsamples_relaxed\tsamples_strict\t"
            "top_sample\ttop_sample_strict\ttop_sample_relaxed\t"
            "best_assembly\tgenome_len\tcov_bp_strict\tcov_pct_strict\t"
            "wins10k_strict\ttotal_wins10k\tcov_pct_relaxed\n"
        )
        for r in tax_rows:
            (_, _, _, _, taxon, rtype, n_rel, n_str, bp_rel, mid, bid,
             nsr, nss, tfbc, tstr, trel, asm, glen, sbp, spct, sw, tw, rpct) = r
            out.write(
                f"{taxon}\t{rtype}\t{n_rel}\t{n_str}\t{bp_rel}\t"
                f"{mid:.4f}\t{bid:.4f}\t{nsr}\t{nss}\t"
                f"{tfbc}\t{tstr}\t{trel}\t"
                f"{asm}\t{glen}\t{sbp}\t{spct:.3f}\t{sw}\t{tw}\t{rpct:.3f}\n"
            )

    # Write reads_by_sample_taxon.tsv (all pairs with >=2 relaxed reads or >=1 strict read)
    st_rows = []
    for (fbc, taxon, rtype), st in sample_taxon.items():
        n_rel, n_str, bp_rel, sum_id_str, best_id = st
        if n_rel < 2 and n_str < 1:
            continue
        mid = (sum_id_str / n_str) if n_str > 0 else 0.0
        gb = fbc_bytes.get(fbc, 0) / 1e9
        rpgb = (n_str / gb) if gb > 0 else 0.0
        proj = ",".join(sorted(fbc_projects.get(fbc, {"?"})))
        hab = ",".join(sorted(fbc_habitats.get(fbc, {"?"})))
        if rtype == "G" and (fbc, taxon) in samp_best_asm:
            asm, glen, sbp, spct, sw, tw = samp_best_asm[(fbc, taxon)]
        else:
            asm, glen, sbp, spct, sw, tw = ("NA", 0, 0, 0.0, 0, 0)
        st_rows.append((
            taxon, rtype, -spct, -n_str, -n_rel,
            fbc, proj, hab, gb, n_rel, n_str, bp_rel, mid, best_id, rpgb,
            asm, glen, sbp, spct, sw, tw
        ))
    st_rows.sort()

    with open(os.path.join(args.out_dir, "reads_by_sample_taxon.tsv"), "w") as out:
        out.write(
            "taxon\tref_type\tflowcell_bc\tproject\thabitat\tfastq_gb\t"
            "reads_relaxed\treads_strict\taligned_bp_relaxed\tmean_ident_strict\tbest_ident\t"
            "strict_reads_per_gb\tbest_assembly\tgenome_len\tcov_bp_strict\tcov_pct_strict\t"
            "wins10k_strict\ttotal_wins10k\n"
        )
        for r in st_rows:
            (taxon, rtype, _, _, _, fbc, proj, hab, gb, n_rel, n_str, bp_rel, mid, bid, rpgb,
             asm, glen, sbp, spct, sw, tw) = r
            out.write(
                f"{taxon}\t{rtype}\t{fbc}\t{proj}\t{hab}\t{gb:.3f}\t"
                f"{n_rel}\t{n_str}\t{bp_rel}\t{mid:.4f}\t{bid:.4f}\t{rpgb:.2f}\t"
                f"{asm}\t{glen}\t{sbp}\t{spct:.3f}\t{sw}\t{tw}\n"
            )

    print("Wrote reads_summary_by_taxon.tsv, reads_by_assembly.tsv, reads_by_sample_taxon.tsv")


if __name__ == "__main__":
    main()

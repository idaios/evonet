"""Summarise results/grid: population minus neutral-walk null, by condition.
Usage: python grid_summary.py [results/grid]"""
import sys, os, glob, numpy as np
root = sys.argv[1] if len(sys.argv) > 1 else "results/grid"
cols = ["mean_distance","frac_optimal","neigh_better","null_better","neigh_neutral","null_neutral",
        "neigh_worse","null_worse","neigh_mean_fitness","null_mean_fitness","mean_fitness"]
print("condition\tmean_d\tfrac_opt\tnu_pop\tnu_null\tb_pop\tb_null\tworse_pop\tworse_null\tq_pop-null\tq/wbar pop\tq/w null")
for d in sorted(glob.glob(os.path.join(root, "N*"))):
    rows = []
    for f in glob.glob(os.path.join(d, "rep*.stats.tsv")):
        with open(f) as fh:
            h = fh.readline().rstrip("\n").split("\t")
            idx = [h.index(c) for c in cols]
            for line in fh:
                v = line.rstrip("\n").split("\t")
                if int(v[0]) < 1000: continue
                try: rows.append([float(v[i]) for i in idx])
                except ValueError: pass
    if not rows: continue
    a = np.array(rows).mean(0)
    md, fo, bp, bn, np_, nn, wp, wn, qp, qn, wb = a
    print(f"{os.path.basename(d)}\t{md:.3f}\t{fo:.3f}\t{np_:.4f}\t{nn:.4f}\t{bp:.5f}\t{bn:.5f}\t{wp:.4f}\t{wn:.4f}\t{qp-qn:+.4f}")

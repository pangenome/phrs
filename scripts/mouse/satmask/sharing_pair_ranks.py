"""Rank in contact of the arm pairs that still share sequence after satellite masking (paper Results, mouse paragraph).
Same pair set and contact statistic as exact_sparse.py / mantel_satmask.py: arm pairs present in the masked distance matrix
and in the contact table (mean hic_contact_norm over PHR pairs), self pairs dropped. Rank 1 = highest contact; ties get
the best rank (number of pairs with strictly higher contact + 1).
usage: python3 sharing_pair_ranks.py MASKED_DIST_MATRIX CONTACT_DIR [CONTACT_DIR ...] > sharing_pair_ranks.tsv"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mantel_satmask import read_dist, read_contact, log
dist_f, cdirs = sys.argv[1], sys.argv[2:]
arms, dist = read_dist(dist_f)
log(f"masked distance matrix {dist_f}: {len(arms)} arms; contact dirs {cdirs}")
print("contact_dir\tstage\tres_kb\tn_arm_pairs\tarm_pair\tsimilarity\tcontact\trank")
for cdir in cdirs:
    for st in ["leptotene", "zygotene", "pachytene", "diplotene"]:
        for res in (20000, 50000):
            con = read_contact(f"{cdir}/mouse_{st}_phr_{res}bp_seqlevel.tsv")
            keys = [k for k in con if k in dist and k[0] != k[1]]
            c = {k: con[k] for k in keys}
            shared = sorted((k for k in keys if 1.0 - dist[k] > 0), key=lambda k: -c[k])
            for k in shared:
                rank = 1 + sum(v > c[k] for v in c.values())
                print(f"{os.path.basename(cdir.rstrip('/'))}\t{st}\t{res // 1000}\t{len(keys)}\t{k[0]}--{k[1]}\t{1.0 - dist[k]:.4f}\t{c[k]:.6g}\t{rank}")
            log(f"{cdir} {st} {res}: {len(keys)} arm pairs, {len(shared)} with similarity > 0")

#!/usr/bin/env python3
"""Balance of a matched SD control (matched_sd_select.py OUT.pairs.tsv) measured against the PHR pairs that found a
control, not against all PHR pairs: means of identity, log10 aligned length and log2 copies (mean of partner_chrsA and
partner_chrsB, as the copies of matched_sd_select.py), and standardized mean differences (difference of means over the
standard deviation of all PHR pairs, as in OUT.balance.tsv). Rows: PHR_all, PHR_matched, PHR_unmatched,
matched_controls (SMD against PHR_all, which must reproduce OUT.balance.tsv) and controls_vs_PHR_matched.
usage: sd_match_balance.py PAIRS_TSV [PAIRS_TSV ...]"""
import collections, math, statistics as st, sys

for p in sys.argv[1:]:
    rows = [dict(zip(h, l.rstrip("\n").split("\t"))) for h in [open(p).readline().rstrip("\n").split("\t")] for l in list(open(p))[1:]]
    f = lambda r: (float(r["identity"]), math.log10(float(r["aln_len"])), math.log2((float(r["partner_chrsA"]) + float(r["partner_chrsB"])) / 2))
    phr = {r["phr_pair"]: f(r) for r in rows if r["set"] == "PHR"}; ctl = [(r["phr_pair"], f(r)) for r in rows if r["set"] == "control"]
    used = {k for k, _ in ctl}
    sets = {"PHR_all": list(phr.values()), "PHR_matched": [v for k, v in phr.items() if k in used],
            "PHR_unmatched": [v for k, v in phr.items() if k not in used], "matched_controls": [v for _, v in ctl]}
    sd = [st.stdev(x[i] for x in sets["PHR_all"]) for i in range(3)]
    mean = {k: [st.mean(x[i] for x in v) for i in range(3)] for k, v in sets.items()}
    print(f"{p}\nset\tn\tidentity_mean\tlog10_len_mean\tlog2_copies_mean\tsmd_identity\tsmd_log10_len\tsmd_log2_copies")
    for k, v in sets.items():
        print(f"{k}\t{len(v)}\t" + "\t".join(f"{m:.4f}" for m in mean[k]) + "\t" + "\t".join(f"{(mean[k][i] - mean['PHR_all'][i]) / sd[i]:.3f}" for i in range(3)))
    print(f"controls_vs_PHR_matched\t{len(sets['matched_controls'])}\tNA\tNA\tNA\t" + "\t".join(f"{(mean['matched_controls'][i] - mean['PHR_matched'][i]) / sd[i]:.3f}" for i in range(3)))

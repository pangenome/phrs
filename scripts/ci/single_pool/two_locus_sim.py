"""Two loci of 2N copies each that exchange copies at rate m per copy per generation: mean coalescence time, in units of 2N generations, of two copies at the same locus and at different loci (200,000 pairs each).
In these units two copies at one locus coalesce at rate 1 and one of the two copies changes locus at rate 4Nm. usage: two_locus_sim.py > two_locus_sim.tsv"""
import numpy as np
rng = np.random.default_rng(1)
def depth(other, M, n=200000):
    t, d, a = np.zeros(n), np.full(n, other), np.ones(n, bool)
    while a.any():
        t[a] += rng.exponential(1 / np.where(d, M, 1 + M)[a]); done = a & ~d & (rng.random(n) < 1 / (1 + M)); a &= ~done; d = np.where(a, ~d, d)
    return t.mean()
print("4Nm\tsame_locus\tdifferent_loci")
for M in (.05, .1, .5, 1, 5, 50): print(M, f"{depth(False, M):.3f}", f"{depth(True, M):.3f}", sep="\t")

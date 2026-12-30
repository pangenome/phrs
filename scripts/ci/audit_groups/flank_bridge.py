"""Group flank_bridge: the flank control of the submitted paper against the exact 100 kb windows, the arms whose
100 kb flank is still PHR in the 5 Mb call, the edit margins and the random thinning (work of 2026-12-29/30,
DeepSeek deepseek-4.1-flash-1214; tables in notes/flank_bridge/ of the working copy).

Sources (data/audit_sources/flank_bridge/):
  step2_mantel_inter.tsv           Mantel rho of the contact-free maps (seeds 301-303) and of the real control
                                   (real_def) on the 50 kb flank bins, inter-chromosomal arm pairs
  series2_{CHM13,HG002}_50000_a0.tsv   arm-level series of the exact 100 kb window, all arms (row ex_all)
  series2_{CHM13,HG002}_50000_a3.tsv   the same without the arms whose 100 kb flank is still PHR (clean arms)
  thin2_{CHM13,HG002}_50000_a3.tsv     random thinning of the clean-arm pairs at 50 kb, 500 draws (row ex_margin3)
  step4b_margin_other.tsv          accuracy of the margin min(other_a, other_b) on simulated contacts planted in
                                   PHRs (own edits <= 10), margins 1, 2, 3, 9
  side_shares.tsv                  weight share of the 50 kb flank matrices by side of the two mates
  armsets_phrflank.tsv             arms whose 100 kb flank is 100% PHR in the 5 Mb call F001full.f773342.all18794
"""
from decimal import Decimal, ROUND_HALF_UP


def run(A):
    G, P, L = "flank_bridge", A.PAPER, A.LETTER
    D = "data/audit_sources/flank_bridge/"
    q = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))
    lit = lambda s: A.lit(str(s), "definition or convention")
    need = lambda doc, phrase, src: A.need(G, doc, phrase, src)
    rows = lambda f: A.tsv(D + f)

    # contact-free maps on the 50 kb flank bins (inter-chromosomal Mantel, 6 genomes)
    M = [r for r in rows("step2_mantel_inter.tsv") if r["res"] == "50000"]
    rho_cf = lambda g: sorted(float(r["rho"]) for r in M if r["run"] in [f"{g}.30{i}" for i in (1, 2, 3)])
    rho_real = lambda g: next(float(r["rho"]) for r in M if r["run"] == g + ".real_def")
    cf_min = {g: q(rho_cf(g)[0], 2) for g in ("CHM13", "HG002")}
    cf_max = {g: q(rho_cf(g)[-1], 2) for g in ("CHM13", "HG002")}
    cf_real = {g: q(rho_real(g), 2) for g in ("CHM13", "HG002")}
    A.fact(G, "the contact-free maps on the 50 kb bins (two genomes, three seeds) round to 0.50-0.54",
           all(0.50 <= float(q(x, 2)) <= 0.54 for g in ("CHM13", "HG002") for x in rho_cf(g)), D + "step2_mantel_inter.tsv")

    # exact 100 kb window: series without and with the PHR-flank arms
    ser = lambda g, a, step: next(float(r["rho"]) for r in rows(f"series2_{g}_50000_a{a}.tsv") if r["step"] == step)
    ex_all = {g: ser(g, 0, "ex_all") for g in ("CHM13", "HG002")}
    ex_clean = {g: ser(g, 3, "ex_all") for g in ("CHM13", "HG002")}
    A.fact(G, "without the PHR-flank arms the exact-window correlation is below 0.20 (CHM13 0.101, HG002 0.160)",
           ex_clean["CHM13"] < 0.20 and ex_clean["HG002"] < 0.20, D + "series2_*_a3.tsv")

    # random thinning of the clean-arm pairs at margin 3 (500 draws)
    th = {}
    for g in ("CHM13", "HG002"):
        r = next(x for x in rows(f"thin2_{g}_50000_a3.tsv") if x["step"] == "ex_margin3")
        th[g] = {k: float(r[k]) for k in ("rho_filtered", "rho_thin_mean", "rho_thin_q025", "rho_thin_q975")}
    A.fact(G, "the clean-arm margin-3 correlation lies inside the random-thinning 95% interval in both genomes",
           all(th[g]["rho_thin_q025"] <= th[g]["rho_filtered"] <= th[g]["rho_thin_q975"] for g in th), D + "thin2_*_a3.tsv")

    # margin min(other_a, other_b) on simulated contacts planted in PHRs, own edits <= 10
    ACC = rows("step4b_margin_other.tsv")
    a2 = [x for x in ACC if x["margin"] == "2"]
    acc_lo = min(float(x["accuracy"]) for x in a2); acc_hi = max(float(x["accuracy"]) for x in a2)
    lost_lo = min(float(x["lost_true_share"]) for x in a2); lost_hi = max(float(x["lost_true_share"]) for x in a2)
    chm = next(x for x in a2 if x["tech"] == "Hi-C" and x["genome"] == "CHM13")
    n_wrong = max(int(x["kept_false"]) for x in a2)
    n_kept = int(chm["kept_true"]) + int(chm["kept_false"])
    A.fact(G, "at two extra edits at most 1 of the kept contacts is on the wrong arm (CHM13 1 of 2,220)",
           n_wrong == 1 and n_kept == 2220, D + "step4b_margin_other.tsv")

    # weight share of the PHR side of the 50 kb flank matrices
    SH = {x["genome"]: float(x["phr_side_pct"]) for x in rows("side_shares.tsv") if x["res"] == "50000"}

    # arms whose 100 kb flank is 100% PHR in the 5 Mb call
    EX = [x for x in rows("armsets_phrflank.tsv") if x["excluded_100pct"] == "1"]
    arms = sorted({x["arm"] for x in EX})
    acro = ["13p", "14p", "15p", "21p", "22p"]
    xp, yp, yq = "Xp", "Yp", "Yq"
    assert all(f"chr{a[:-1]}_{a[-1]}" in arms for a in acro) and "chrX_p" in arms and "chrY_p" in arms and "chrY_q" in arms
    n_yq = len({x["genome"] for x in EX if x["arm"] == "chrY_q"})
    assert n_yq == 2
    arms_paper = f"{' '.join(acro)}, {xp}, and {yp} and {yq} where present"

    need(P, f"On the submitted {lit(50)} kb flank bins, reads simulated without any contact between chromosomes give "
            f"the same correlation as the real maps ({cf_min['CHM13']} to {cf_max['CHM13']} in CHM13, "
            f"{cf_min['HG002']} to {cf_max['HG002']} in HG002), and on the exact {lit(100)} kb windows, without the "
            f"arms whose flank is still PHR in the {lit(5)} Mb call ({arms_paper}), the correlation is "
            f"{q(ex_clean['CHM13'], 2)} in CHM13 and {q(ex_clean['HG002'], 2)} in HG002.",
         D + "step2_mantel_inter.tsv + series2_*_a3.tsv")
    need(P, f"The exact windows keep the contacts with both mates inside the {lit(100)} kb next to the PHR; arms "
            f"whose {lit(100)} kb flank is still PHR in the {lit(5)} Mb call ({arms_paper}) are left out in the clean set.",
         D + "armsets_phrflank.tsv")
    need(L, f"The submitted flank matrices themselves do not test the sequence next to the PHRs: they summed whole "
            f"{lit(50)} kb bins that overlap the {lit(100)} kb window, so up to {lit(50)} kb of PHR entered on the "
            f"PHR side ({q(SH['CHM13'], 1)}% of the weight in CHM13, {q(SH['HG002'], 1)}% in HG002 at {lit(50)} kb), "
            f"and the {lit(100)} kb flanks of the acrocentric short arms, {xp} and {yp} (and {yq} in {lit('two')} "
            f"genomes) are still PHR in the {lit(5)} Mb call.", D + "side_shares.tsv + armsets_phrflank.tsv")
    need(L, f"On the same {lit(50)} kb bins, reads simulated without any contact between chromosomes give a Mantel "
            f"correlation of {cf_min['CHM13']} to {cf_max['CHM13']} in CHM13 (real {cf_real['CHM13']}) and "
            f"{cf_min['HG002']} to {cf_max['HG002']} in HG002 (real {cf_real['HG002']}).", D + "step2_mantel_inter.tsv")
    need(L, f"On the exact {lit(100)} kb windows (both mates inside), the correlation is {q(ex_all['CHM13'], 3)} in "
            f"CHM13 and {q(ex_all['HG002'], 3)} in HG002 at {lit(50)} kb, and without the arms above "
            f"{q(ex_clean['CHM13'], 3)} and {q(ex_clean['HG002'], 3)}.", D + "series2_*_a0.tsv + series2_*_a3.tsv")
    need(L, f"In simulated contacts with known places, planted in PHRs, {lit('two')} extra edits leave "
            f"{q(acc_lo * 100, 2)} to {q(acc_hi * 100, 0)}% of the kept contacts on the right arm while "
            f"{q(lost_lo * 100, 0)} to {q(lost_hi * 100, 0)}% of the correct contacts are lost, and at {lit('two')} "
            f"or more extra edits at most {n_wrong} planted contact of {n_kept:,} is on the wrong arm; the filters "
            f"change the correlation no more than thinning the same number of contacts at random "
            f"({q(th['CHM13']['rho_filtered'], 3)} against {q(th['CHM13']['rho_thin_mean'], 3)}, "
            f"{q(th['CHM13']['rho_thin_q025'], 3)} to {q(th['CHM13']['rho_thin_q975'], 3)}, in CHM13; "
            f"{q(th['HG002']['rho_filtered'], 3)} against {q(th['HG002']['rho_thin_mean'], 3)}, "
            f"{q(th['HG002']['rho_thin_q025'], 3)} to {q(th['HG002']['rho_thin_q975'], 3)}, in HG002 at margin {lit(3)}).",
         D + "step4b_margin_other.tsv + thin2_*_a3.tsv")

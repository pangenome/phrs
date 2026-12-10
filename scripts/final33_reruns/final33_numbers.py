#!/usr/bin/env python3
"""Every letter/paper number of the four final-set reruns, computed from one set of outputs, one 'key<TAB>value' per line.
The derivations reproduce the published numbers from the published outputs (regression):
  divergence  hprc_het JSON classes (allelic_between_indiv, paralog_inter_chrom d_sub_median_record), community tiers
              (community_tiers.py table), curve medians over arms per 2 kb bin from 6 kb (figure_fig5_concerted.py panel c,
              bins with >= 10 arms) and the per-arm median R over bins inside 6-10, 20-100 and 200-500 kb, median over arms
  telomere    telomere_length_by_end.py stdout
  conversion  agg.sbatch outputs (all.log, all.tracts.tsv, all.flagger.tsv, partition_conv.tsv, null.log, sites.sig.flagger.tsv,
              sites.sig.flagger_events.log)
  duplicon    duplicon_monophyly JSON, regime f8192, all blocks, arm labels; flank control f8192
usage: final33_numbers.py [--het J --curves J --tiers TSV] [--telo TXT] [--conv DIR] [--dup J] [--remove FILE]"""
import argparse, csv, json, re, statistics as st, sys
ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ("--het", "--curves", "--tiers", "--telo", "--conv", "--dup", "--remove")]
a = ap.parse_args()
out = lambda k, v: print(f"{k}\t{v}")
if a.het:
    d = json.load(open(a.het)); s = d["summary"]; c = s["classes"]
    al, pa = c["allelic_between_indiv"]["d_sub_median_record"], c["paralog_inter_chrom"]["d_sub_median_record"]
    out("div.n_files", s["n_files"]); out("div.allelic_median_pct", f"{al * 100:.2f}"); out("div.paralog_median_pct", f"{pa * 100:.2f}")
    out("div.paralog_over_allelic (R average block)", f"{pa / al:.2f}"); out("div.R_avg.T_generations", f"{pa / al * 62500:.0f}"); out("div.R_avg.1/(R-1)", f"{1 / (pa / al - 1):.3f}")
if a.tiers:
    t = {r["community"]: r for r in csv.DictReader(open(a.tiers), delimiter="\t")}
    for k, r in sorted(t.items(), key=lambda kv: float(kv[1]["ratio"])):
        out(f"tier.{k}", f"arms {r['arms']} | allelic {r['member_allelic_pct']} | internal {r['internal_paralog_pct']} | ratio {r['ratio']} | outside {r['outside_paralog_pct']} | out_ratio {r['outside_ratio']}")
    rr = lambda cs: [float(t[x]["ratio"]) for x in cs if x in t]
    out("tier.ratio acro C7, PAR1 C15", rr(["C7", "C15"])); out("tier.ratio C1 C11 C3 C8 (min-max)", f"{min(rr(['C1', 'C11', 'C3', 'C8'])):.2f}-{max(rr(['C1', 'C11', 'C3', 'C8'])):.2f}")
    oth = [float(r["ratio"]) for k, r in t.items() if k not in ("C7", "C15", "C14", "C1", "C11", "C3", "C8")]
    out("tier.ratio other communities (min-max, without C7 C15 C14 C1 C11 C3 C8)", f"{min(oth):.2f}-{max(oth):.2f}")
    out("tier.max community ratio (weakest)", max(float(r["ratio"]) for r in t.values()))
if a.curves:
    arms = json.load(open(a.curves))["arms"]
    bins = sorted({(x["from_kb"], x["to_kb"]) for rr in arms.values() for x in rr if x["from_kb"] >= 6.0})
    curve = {}
    for lo, hi in bins:
        v = [x["ratio"] for rr in arms.values() for x in rr if x.get("ratio") and x["from_kb"] == lo]
        if len(v) >= 10: curve[(lo, hi)] = (st.median(v), len(v))
    tip = [m for (lo, hi), (m, n) in curve.items() if hi <= 16]
    out("curve.median over arms, bins 6-16 kb (min-max)", f"{min(tip):.2f}-{max(tip):.2f} ({', '.join(f'{lo:g}-{hi:g} {m:.2f}/{n}' for (lo, hi), (m, n) in curve.items() if hi <= 16)})")
    out("curve.median over arms, 200-500 kb bin", f"{curve[(200.0, 500.0)][0]:.2f} ({curve[(200.0, 500.0)][1]} arms)")
    out("curve.n_arms_in_json", len(arms))
    for lo, hi in ((6, 10), (20, 100), (200, 500)):
        per = [st.median(v) for v in ([x["ratio"] for x in rr if x.get("ratio") and x["from_kb"] >= lo and x["to_kb"] <= hi] for rr in arms.values()) if v]
        R = st.median(per)
        out(f"R.per-arm median {lo}-{hi} kb", f"{R:.2f} (arms {len(per)}; T {R * 62500:.0f} generations; 1/(R-1) {1 / (R - 1):.2f})")
if a.telo:
    for l in open(a.telo):
        out("telo." + l.split(":")[0], l.split(":", 1)[1].strip())
if a.conv:
    D = a.conv.rstrip("/")
    log = open(f"{D}/all.log").read()
    m = re.search(r"(\d+) windows, (\d+) tracts, (\d+) embedded", log); out("conv.windows/tracts/embedded", m.groups())
    m = re.search(r"(\d+) loci, (\d+) in one individual", log); out("conv.loci/one-individual", m.groups())
    tr = list(csv.DictReader(open(f"{D}/all.tracts.tsv"), delimiter="\t"))
    out("conv.embedded tracts shared between individuals", f"{sum(int(r['n_other_individuals']) > 0 for r in tr)} of {len(tr)} ({sum(int(r['n_other_individuals']) > 0 for r in tr) / len(tr) * 100:.1f}%)")
    for f, lab in (("all.flagger.tsv", "conv.2kb tracts"), ("sites.sig.flagger.tsv", "sites.significant events")):
        r = next(r for r in csv.DictReader(open(f"{D}/{f}"), delimiter="\t") if r["community"] == "ALL")
        n1, n2 = int(r["singleton_tracts"]), int(r["shared_tracts"]); fl = n1 * float(r["singleton_flagged_frac"]) + n2 * float(r["shared_flagged_frac"])
        out(f"{lab} Flagger-overlapping (from 4-digit fractions)", f"{fl / (n1 + n2) * 100:.2f}% of {n1 + n2}; avoid {100 - fl / (n1 + n2) * 100:.2f}%; scored bins flagged {float(r['bins_flagged_frac']) * 100:.2f}%")
    for l in open(f"{D}/partition_conv.tsv"):
        p, rest = l.split("\t", 1); w = dict(re.findall(r"(C\d+|none) ([0-9.]+) \(", rest))
        out(f"conv.fraction of scored bins converted [{p.rsplit('/', 1)[-1]}]", ", ".join(f"{k} {float(w[k]) * 100:.2f}%" for k in ("C3", "C8", "C11", "C2", "C7") if k in w))
    nl = open(f"{D}/null.log").read()
    m = re.search(r"runs (\d+), significant \(E_ge <= 0.05 in their pair\) (\d+); expected false significant runs <= ([0-9.]+) \(FDR <= ([0-9.]+)\)", nl)
    out("sites.runs / significant / expected false / FDR", m.groups())
    m = re.search(r"wrote \S+events_significant.tsv \((\d+) events\)", nl); out("sites.events with a significant run", m.group(1))
    fe = open(f"{D}/sites.sig.flagger_events.log").read(); out("sites.flagger events", " | ".join(l.strip() for l in fe.splitlines()))
if a.dup:
    d = json.load(open(a.dup)); fams = d["families"]; n2 = 0; fl = [0, 0, 0]
    rm = {tuple(re.match(r"([^#]+)#([^#]+)#.*_(chr[0-9XY]+_[pq]arm)$", l).groups()) for l in open(a.remove).read().split()} if a.remove else set()
    for f, v in sorted(fams.items()):
        if "error" in v:
            out(f"dup.{f}", f"ERROR {v['error']}"); continue
        lab = v["regimes"]["regime_f8192"]["strata"]["all_blocks"]["arm"]["labels"]
        mono = sorted(x for x, y in lab.items() if y["mono_point"] == 1)
        fc = v["flank_control"]["regimes"].get("f8192", {}).get("arms", {}); ok = [x for x, y in fc.items() if "error" not in y]
        fl[0] += len(fc); fl[1] += len(ok); fl[2] += sum(fc[x]["allelic_monophyly_frac"] == 1.0 for x in ok); n2 += len(lab) >= 2
        hit = [f"{h}|{arm}" for arm, hs in v["sampling"]["haplotypes"].items() for h in hs if tuple(h.split("#")) + (arm,) in rm]
        out(f"dup.{f}", f"arms with copies {len(lab)}, own clade {len(mono)} ({','.join(mono)}); copies {v['regimes']['regime_f8192']['strata']['all_blocks']['arm']['n_taxa']}; sampling {v['sampling']['mode']}; excluded ends sampled {hit}")
    out("dup.families with copies on >= 2 arms", n2); out("dup.flank control arms: total / run / all individuals' haplotypes sisters", fl)

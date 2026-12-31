#!/usr/bin/env python3
"""Lane D: effect of excluding the highest-leverage pairs (chr12_q-chr4_p, chr13_q-chr1_q)."""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl, analyze_flanks as af, six_genome_poisson as sg
OUT="/home/erikg/phrs/reconciliation/lanes/D/tables"; MAT=f"{OUT}/matrices"
rows_out=[]
D,_=sl.load_dist(); comm=sl.load_communities(); q=sl.global_class_cuts(D)
for g in ("CHM13","HG002"):
    meta=sl.arm_metadata(g)
    for cfg in ("pub50_all","exclean_all","exclean_m3"):
        df=sl.pair_frame(g,cfg,f"{MAT}/{g}_{cfg}.tsv",D,comm,meta,q)
        off=af.offset_type_for(cfg)
        base=sl.ratio_from_class_fit(*sl.fit_and_predict(df,covs=af.FULL_COVS,arm_effects=True,class_mode="top_third",offset_type=off),df,"top_third")["top_coef"]
        for pair in (("chr12_q","chr4_p"),("chr13_q","chr1_q")):
            d=df[~(((df.arm_a==pair[0])&(df.arm_b==pair[1]))|((df.arm_a==pair[1])&(df.arm_b==pair[0])))]
            fit,mu=sl.fit_and_predict(d,covs=af.FULL_COVS,arm_effects=True,class_mode="top_third",offset_type=off)
            top=sl.ratio_from_class_fit(fit,mu,d,"top_third")["top_coef"]
            rows_out.append(dict(dataset=f"{g}:{cfg}",excluded=f"{pair[0]}-{pair[1]}",base_top=base,top_after=top,delta=top-base,n_pairs=len(d)))
for wn in ("0-100kb","100-600kb"):
    U,rows=sg.rows_for(wn,3,set())
    base=sg.fit_variant(rows,U,"full",True,"top_third")["top_coef"]
    base_fb=sg.fit_variant(rows,U,"fb",True,"top_third")["top_coef"]
    for pair in (("chr12_q","chr4_p"),("chr13_q","chr1_q")):
        rr=[r for r in rows if not ((r["a"]==pair[0] and r["b"]==pair[1]) or (r["a"]==pair[1] and r["b"]==pair[0]))]
        t1=sg.fit_variant(rr,U,"full",True,"top_third")["top_coef"]
        t2=sg.fit_variant(rr,U,"fb",True,"top_third")["top_coef"]
        rows_out.append(dict(dataset=f"six_genome:{wn}",excluded=f"{pair[0]}-{pair[1]}",base_top=base,top_after=t1,delta=t1-base,n_pairs=len(rr),base_fb=base_fb,top_after_fb=t2))
pd.DataFrame(rows_out).to_csv(f"{OUT}/pair_exclusion_check.tsv",sep="\t",index=False)
print(pd.DataFrame(rows_out).to_string(index=False))

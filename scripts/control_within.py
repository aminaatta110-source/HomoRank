import sys, numpy as np, pandas as pd
rows=[]
for mode in ('all','tight','strict'):
    try: D=pd.read_csv(f'step7_benign_{mode}_benchmark_table_seed0.csv')
    except Exception: continue
    X=D[D.role.isin(['true','benign_hom_decoy'])]
    for feat in ('max_cadd_hom','min_af','n_rare_var','roh_kb'):
        w=[];n=0
        for iid,g in X.groupby('IID'):
            t=g[g.role=='true'][feat]; d=g[g.role=='benign_hom_decoy'][feat]
            if len(t)==0 or len(d)==0: continue
            for v in d: w.append(1.0 if t.iloc[0]>v else (0.5 if t.iloc[0]==v else 0.0))
            n+=1
        rows.append(dict(version=mode,feature=feat,persons_with_decoys=n,pairs=len(w),P_true_higher_than_decoy=round(np.mean(w),3)))
R=pd.DataFrame(rows); print(R.to_string(index=False)); R.to_csv('control_within_person.csv',index=False)

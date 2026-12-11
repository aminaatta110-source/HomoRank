"""Control: can a classifier tell the INSERTED true variant from matched benign decoys using only variant-level attributes?
AUC ~0.5 = benchmark is clean on those attributes."""
import sys, numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
mode=sys.argv[1]
D=pd.read_csv(f'step7_benign_{mode}_benchmark_table_seed0.csv')
X=D[D.role.isin(['true','benign_hom_decoy'])].copy(); X['y']=(X.role=='true').astype(int)
print(mode,'true',X.y.sum(),'benign hom decoys',(1-X.y).sum())
sets={'CADD + allele frequency only':['max_cadd_hom','min_af'],
      'all variant-level features (Model A set)':['n_rare_var','n_hom_var','max_cadd','max_cadd_hom','max_impact','n_lof','n_missense','min_af'],
      'variant + ROH features (Model B set)':['n_rare_var','n_hom_var','max_cadd','max_cadd_hom','max_impact','n_lof','n_missense','min_af','roh_kb','n_cand_genes_person','total_roh_kb']}
out=[]
for nm,F in sets.items():
    s=np.zeros(len(X))
    for tr,te in GroupKFold(5).split(X,X.y,X.IID):
        m=HistGradientBoostingClassifier(max_depth=3,learning_rate=0.05,max_iter=100,random_state=0).fit(X.iloc[tr][F],X.iloc[tr].y); s[te]=m.predict_proba(X.iloc[te][F])[:,1]
    out.append((nm,round(roc_auc_score(X.y,s),3)))
print(pd.DataFrame(out,columns=['features','AUC true-vs-benign-decoy (0.5 = indistinguishable)']).to_string(index=False))
pd.DataFrame(out,columns=['features','AUC']).to_csv(f'control_test_{mode}.csv',index=False)

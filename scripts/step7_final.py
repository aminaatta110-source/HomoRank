"""Step 7: benchmark with known answers + models. Run: python step7_benchmark.py
A real ClinVar pathogenic/likely pathogenic SNV (237 panel genes) is inserted HOMOZYGOUS into a person whose own ROH covers
that variant. Person's real calls in the gene are kept. ClinVar/panel flag are NOT model features. Split by person (GroupKFold)."""
import numpy as np, pandas as pd, glob, gzip, re, sys
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
A='/mnt/user-data/attachments/957c2b42-1d30-56c7-ba36-f56649320401/'
T=pd.read_csv('step6_gene_table.csv').drop(columns=['label_true_gene'])
CV=pd.read_csv(A+'8ffff77e-clinvar_panel_pathogenic.tsv',sep='\t',dtype=str)
CV=CV[CV.Ref.str.fullmatch('[ACGT]')&CV.Alt.str.fullmatch('[ACGT]')].drop_duplicates(['Chrom','Pos','Ref','Alt']).copy()
CV['Pos']=CV.Pos.astype(int)
# CADD scores (old files + new file)
c1=pd.read_csv('clinvar_panel_cadd_have.csv',dtype={'Chrom':str,'Ref':str,'Alt':str})
rows=[]
for l in gzip.open(A+'f297e644-GRCh38-v1.7_anno_c88bdcdd131a4ffb77f81d76f3c8d5b6.tsv.gz','rt'):
    if l[0]=='#':
        if l.startswith('#Chrom'): h=l.rstrip('\n').split('\t'); ir,ip=h.index('RawScore'),h.index('PHRED')
        continue
    x=l.rstrip('\n').split('\t'); rows.append((x[0],int(x[1]),x[2],x[3],float(x[ir]),float(x[ip])))
c2=pd.DataFrame(rows,columns=['Chrom','Pos','Ref','Alt','cadd_raw','cadd_phred']).drop_duplicates(['Chrom','Pos','Ref','Alt'])
c1['Pos']=c1.Pos.astype(int); cad=pd.concat([c1,c2]).drop_duplicates(['Chrom','Pos','Ref','Alt'])
CV=CV.merge(cad,on=['Chrom','Pos','Ref','Alt'],how='inner'); print('ClinVar SNVs with CADD:',len(CV),'genes',CV.Gene.nunique())
def imp(n):
    p=re.search(r'\(p\.([^)]*)\)',n); p=p.group(1) if p else ''
    if 'Ter' in p or 'fs' in p or p.startswith('Met1') or re.search(r'c\.\d+[+-][12][A-Z]>',n) or re.search(r'c\.-?\d+[+-][12][A-Z]>',n): return 3
    if re.fullmatch(r'[A-Z][a-z]{2}\d+[A-Z][a-z]{2}',p): return 2
    return 1
CV['impact_rank']=CV.Name.map(imp); CV['is_lof']=(CV.impact_rank==3).astype(int); CV['is_missense']=(CV.impact_rank==2).astype(int)
print(CV.impact_rank.value_counts().to_dict())
# ROH
parts=[]
for f in glob.glob('hom/EUR_chr*.hom'):
    d=pd.read_csv(f,sep=r'\s+'); parts.append(d)
roh=pd.concat(parts); roh['CHR']=roh.CHR.astype(str).replace('23','X')
tot=roh.groupby('IID').KB.sum().rename('total_roh_kb')
# eligible (person, ClinVar variant inside the person's ROH)
el=[]
for c,g in CV.groupby('Chrom'):
    r=roh[roh.CHR==c]
    if len(r)==0: continue
    for x in r.itertuples():
        s=g[(g.Pos>=x.POS1)&(g.Pos<=x.POS2)]
        for v in s.itertuples(): el.append((x.IID,v.Gene,v.Index,x.KB))
el=pd.DataFrame(el,columns=['IID','gene','vidx','roh_kb']); print('eligible person-gene:',el.groupby(['IID','gene']).ngroups,'persons',el.IID.nunique())
POOL=T[(T.n_hom_var>0)&(T.max_impact==2)&(T.max_cadd_hom.between(15,30))&(T.in_recessive_panel==0)].reset_index(drop=True); print('real hom+damaging non-panel decoy pool:',len(POOL))
WEAK=set(CV.index[(CV.impact_rank==2)&(CV.cadd_phred.between(15,30))]); print('weak true-variant pool:',len(WEAK))
PR={i:(g.KB.values,g.KB.values/g.KB.sum()) for i,g in roh[roh.CHR!='X'].groupby('IID')}
AF=POOL.min_af.values
A_F=['n_rare_var','n_hom_var','max_cadd','max_cadd_hom','max_impact','n_lof','n_missense','min_af']
P_F=A_F+['in_recessive_panel']
B_F=A_F+['roh_kb','n_cand_genes_person','total_roh_kb']
def make(seed,decoys=True):
    rng=np.random.default_rng(seed); D=T.set_index(['IID','gene']).copy(); D['label']=0; cases=[]; new={}
    def put(iid,gene,v,af,rkb,hom,label):
        k=(iid,gene)
        if k in new: r=new[k]
        elif k in D.index: r=D.loc[k].to_dict()
        else: r=dict(n_rare_var=0,n_hom_var=0,max_cadd=0.0,max_cadd_hom=0.0,max_impact=0,n_lof=0,n_missense=0,min_af=1.0,roh_kb=0.0,chrom=v.Chrom,n_cand_genes_person=0,in_recessive_panel=1,label=0)
        r['n_rare_var']+=1; r['n_hom_var']+=hom; r['max_cadd']=max(r['max_cadd'],v.cadd_phred)
        if hom: r['max_cadd_hom']=max(r['max_cadd_hom'],v.cadd_phred)
        r['max_impact']=max(r['max_impact'],v.impact_rank); r['n_lof']+=v.is_lof; r['n_missense']+=v.is_missense
        r['min_af']=min(r['min_af'],af); r['roh_kb']=max(r['roh_kb'],rkb); r['label']=max(r['label'],label); new[k]=r
    for iid,g in el.groupby('IID'):
        gw=g[g.vidx.isin(WEAK)]
        if len(gw)==0: continue
        gene=rng.choice(gw.gene.unique()); gg=gw[gw.gene==gene]; row=gg.iloc[rng.integers(len(gg))]
        cases.append(iid); put(iid,gene,CV.loc[row.vidx],float(rng.choice(AF)),row.roh_kb,1,1)
        if decoys:
            oth=g[g.gene!=gene]; og=oth.gene.unique()
            if len(og):
                for dg in rng.choice(og,size=min(len(og),int(rng.integers(1,4))),replace=False):
                    d=oth[oth.gene==dg]; dr=d.iloc[rng.integers(len(d))]
                    put(iid,dg,CV.loc[dr.vidx],float(rng.choice(AF)),dr.roh_kb,0,0)   # heterozygous carrier decoy
    for iid in cases:
        for j in rng.choice(len(POOL),size=3,replace=False):
            pr_=POOL.iloc[j]
            if pr_.IID==iid or (iid,pr_.gene) in new or (iid,pr_.gene) in D.index: continue
            r=pr_.drop(['IID','gene']).to_dict(); r['label']=0; r['roh_kb']=float(rng.choice(PR[iid][0],p=PR[iid][1])); new[(iid,pr_.gene)]=r
    D=D.reset_index(); upd=pd.DataFrame([dict(IID=k[0],gene=k[1],**r) for k,r in new.items()])
    D=D.set_index(['IID','gene']); upd=upd.set_index(['IID','gene'])
    D=pd.concat([D.drop(index=upd.index.intersection(D.index)),upd]).reset_index()
    D=D[D.IID.isin(cases)].copy(); D['n_cand_genes_person']=D.groupby('IID').gene.transform('size')
    return D.merge(tot,on='IID',how='left').reset_index(drop=True)
def metrics(D,s):
    D=D.assign(s=s,r=np.random.default_rng(0).random(len(D))); out=[]
    for _,g in D.groupby('IID'):
        g=g.sort_values(['s','r'],ascending=[False,True]).reset_index(drop=True); out.append(g.index[g.label==1][0]+1)
    r=np.array(out); return dict(n=len(r),top1=(r<=1).mean(),top5=(r<=5).mean(),top10=(r<=10).mean(),MRR=(1/r).mean())
res=[]; curve=[]; bytert=[]
MODELS=[('Model_A',A_F,200),('Model_B',B_F,200),('Model_A_noCADD',[f for f in A_F if f not in ['max_cadd','max_cadd_hom']],200),
        ('Model_B_noCADD',[f for f in B_F if f not in ['max_cadd','max_cadd_hom']],200),('Model_A_20trees',A_F,20),('Model_B_20trees',B_F,20)]
def ranks(D,s):
    D=D.assign(s=s,r=np.random.default_rng(0).random(len(D))); out=[]
    for iid,g in D.groupby('IID'):
        g=g.sort_values(['s','r'],ascending=[False,True]).reset_index(drop=True); i=g.index[g.label==1][0]
        out.append((iid,i+1,g.loc[i,'max_cadd']))
    return pd.DataFrame(out,columns=['IID','rank','true_cadd'])
for seed in range(5):
    D=make(seed); pr={k:np.zeros(len(D)) for k in ['Random','CADD_only','Rule_hom_x_CADD']+[m[0] for m in MODELS]}
    pr['Random']=np.random.default_rng(seed).random(len(D)); pr['CADD_only']=D.max_cadd.values; pr['Rule_hom_x_CADD']=D.max_cadd_hom.values+0.001*D.max_cadd.values
    for tr,te in GroupKFold(5).split(D,D.label,D.IID):
        for nm,F,it in MODELS:
            m=HistGradientBoostingClassifier(max_depth=3,learning_rate=0.05,max_iter=it,class_weight='balanced',random_state=seed)
            m.fit(D.iloc[tr][F],D.iloc[tr].label); pr[nm][te]=m.predict_proba(D.iloc[te][F])[:,1]
    for k,s_ in pr.items():
        res.append(dict(seed=seed,method=k,**metrics(D,s_)))
        if k in ('Model_A','Model_B','Model_A_noCADD','Rule_hom_x_CADD','CADD_only'):
            rk=ranks(D,s_); rk['tert']=pd.qcut(rk.true_cadd,3,labels=['low','mid','high'],duplicates='drop'); 
            for t,g in rk.groupby('tert',observed=True): bytert.append(dict(seed=seed,method=k,cadd_level=t,n=len(g),top1=(g['rank']<=1).mean(),top5=(g['rank']<=5).mean()))
pd.DataFrame(bytert).groupby(['method','cadd_level'],observed=True)[['n','top1','top5']].mean().round(3).to_csv('step7_final_by_cadd_level.csv')
print(pd.read_csv('step7_final_by_cadd_level.csv'))
R=pd.DataFrame(res); S=R.groupby('method')[['n','top1','top5','top10','MRR']].agg(['mean','std']).round(3)
R.to_csv('step7_final_results_by_seed.csv',index=False); S.to_csv('step7_final_summary.csv'); pd.DataFrame(curve).round(3).to_csv('step7_final_learning_curve.csv',index=False)
pd.set_option('display.width',200); print(S); print(pd.DataFrame(curve).round(3))

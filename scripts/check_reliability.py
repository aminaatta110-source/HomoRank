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

import collections
allp=set(T.IID.unique()); elp=set(el.IID.unique()); print('persons in table',len(allp),'eligible',len(elp),'excluded',len(allp-elp))
ex=sorted(allp-elp); print('excluded persons ROH blocks (autosomal+X):',roh[roh.IID.isin(ex)].groupby('IID').size().reindex(ex).fillna(0).astype(int).to_dict())
print('excluded persons total ROH kb:',tot.reindex(ex).round(0).to_dict()); print('median total ROH kb all:',tot.median().round(0))
# weak-pool exclusions
gw=el[el.vidx.isin(WEAK)]; print('persons with a weak eligible variant',gw.IID.nunique())
chk=el.merge(CV[['Chrom','Pos']],left_on='vidx',right_index=True)
m=chk.merge(roh[['IID','CHR','POS1','POS2']],left_on=['IID','Chrom'],right_on=['IID','CHR'])
ins=m[(m.POS1<=m.Pos)&(m.POS2>=m.Pos)].drop_duplicates(['IID','vidx'])
print('eligible (person,variant) pairs',len(chk),'inside a detected ROH',len(ins),'(should be equal)')
# (5) overlap between train and test genes, person-level folds
tr_te=[]
for seed in range(2):
    D=make(seed); t=D[D.label==1][['IID','gene']]
    for tr,te in GroupKFold(5).split(D,D.label,D.IID):
        trg=set(D.iloc[tr].query('label==1').gene); teg=D.iloc[te].query('label==1')
        tr_te.append(teg.gene.isin(trg).mean())
print('share of test cases whose true gene is also a true gene in training (person-level CV):',round(np.mean(tr_te),3))
print('true genes per seed:',D[D.label==1].gene.nunique(),'cases',D.label.sum())
# gene-held-out CV
res=[]
for seed in range(2):
    D=make(seed); gg=D.copy(); gene_of=D.groupby('IID').apply(lambda g:g.loc[g.label==1,'gene'].iloc[0])
    D['true_gene']=D.IID.map(gene_of)
    for nm,F in (('Model_A',A_F),('Model_B',B_F)):
        s_=np.zeros(len(D))
        for tr,te in GroupKFold(5).split(D,D.label,D.true_gene):   # whole causal genes held out
            m=HistGradientBoostingClassifier(max_depth=3,learning_rate=0.05,max_iter=200,class_weight='balanced',random_state=seed).fit(D.iloc[tr][F],D.iloc[tr].label)
            s_[te]=m.predict_proba(D.iloc[te][F])[:,1]
        res.append(dict(seed=seed,method=nm,**metrics(D,s_)))
R=pd.DataFrame(res).groupby('method')[['n','top1','top5','top10','MRR']].mean().round(3); print('GENE-HELD-OUT split:\n',R)
R.to_csv('step7_gene_heldout_summary.csv')

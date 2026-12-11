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

from scipy.stats import wilcoxon
K_MATCH=5
RKP={i:g.roh_kb.values for i,g in el.groupby('IID')}   # decoy ROH length drawn from the SAME person's ROH blocks that cover ClinVar variants (same selection as the true variant)   # decoy ROH length drawn from the SAME distribution as the true variants' ROH length
POOL2=T[(T.n_hom_var>0)&(T.max_impact==2)&(T.max_cadd_hom.between(15,30))].reset_index(drop=True)
print('matched hom missense decoy pool (real rows):',len(POOL2))
def make(seed):
    rng=np.random.default_rng(seed); D=T.set_index(['IID','gene']).copy(); D['label']=0; cases=[]; new={}; role={}
    def put(iid,gene,v,af,rkb,hom,label,rl):
        k=(iid,gene)
        if k in new: r=new[k]
        elif k in D.index: r=D.loc[k].to_dict()
        else: r=dict(n_rare_var=0,n_hom_var=0,max_cadd=0.0,max_cadd_hom=0.0,max_impact=0,n_lof=0,n_missense=0,min_af=1.0,roh_kb=0.0,chrom=v.Chrom,n_cand_genes_person=0,in_recessive_panel=1,label=0)
        r['n_rare_var']+=1; r['n_hom_var']+=hom; r['max_cadd']=max(r['max_cadd'],v.cadd_phred)
        if hom: r['max_cadd_hom']=max(r['max_cadd_hom'],v.cadd_phred)
        r['max_impact']=max(r['max_impact'],v.impact_rank); r['n_lof']+=v.is_lof; r['n_missense']+=v.is_missense
        r['min_af']=min(r['min_af'],af); r['roh_kb']=max(r['roh_kb'],rkb); r['label']=max(r['label'],label); new[k]=r
        if label==1 or k not in role: role[k]=rl
    tv=[]
    for iid,g in el.groupby('IID'):
        gw=g[g.vidx.isin(WEAK)]
        if len(gw)==0: continue
        gene=rng.choice(gw.gene.unique()); gg=gw[gw.gene==gene]; row=gg.iloc[rng.integers(len(gg))]
        v=CV.loc[row.vidx]; cases.append(iid)
        # matched real hom missense decoys (same consequence class, CADD within +-3); true AF drawn from the matched decoys
        cand=POOL2[(POOL2.IID!=iid)&((POOL2.max_cadd_hom-v.cadd_phred).abs()<=3)]
        dec=cand.iloc[rng.choice(len(cand),size=min(K_MATCH,len(cand)),replace=False)]
        af=float(dec.min_af.iloc[rng.integers(len(dec))])
        put(iid,gene,v,af,row.roh_kb,1,1,'true'); tv.append(dict(IID=iid,gene=gene,cadd=v.cadd_phred,impact=v.impact_rank,af=af,name=v.Name,hom=1,role='true_inserted'))
        # ALL decoys are planted through the SAME code path and gene pool as the true variant (genes with a ClinVar variant inside the person's ROH)
        from collections import namedtuple
        V=namedtuple('V','cadd_phred impact_rank is_lof is_missense Chrom')
        oth=g[g.gene!=gene]; og=list(oth.gene.unique()); rng.shuffle(og); nh=int(rng.integers(1,4)) if len(og) else 0
        for dg in og[:nh]:   # heterozygous ClinVar carriers
            d=oth[oth.gene==dg]; dr=d.iloc[rng.integers(len(d))]; dv=CV.loc[dr.vidx]; daf=float(rng.choice(POOL2.min_af.values))
            put(iid,dg,dv,daf,dr.roh_kb,0,0,'het_clinvar_decoy'); tv.append(dict(IID=iid,gene=dg,cadd=dv.cadd_phred,impact=dv.impact_rank,af=daf,name=dv.Name,hom=0,role='het_clinvar_decoy'))
        for (_,p_),dg in zip(dec.iterrows(), og[nh:nh+K_MATCH]):   # real hom-missense attributes, planted like the true variant
            d=oth[oth.gene==dg]; dr=d.iloc[rng.integers(len(d))]
            put(iid,dg,V(float(p_.max_cadd_hom),2,0,1,'0'),float(p_.min_af),dr.roh_kb,1,0,'hom_matched_decoy')
            tv.append(dict(IID=iid,gene=dg,cadd=p_.max_cadd_hom,impact=2,af=p_.min_af,name='real background hom missense (planted)',hom=1,role='hom_matched_decoy'))
    D=D.reset_index(); upd=pd.DataFrame([dict(IID=k[0],gene=k[1],**r) for k,r in new.items()]).set_index(['IID','gene'])
    D=D.set_index(['IID','gene']); D=pd.concat([D.drop(index=upd.index.intersection(D.index)),upd]).reset_index()
    D['role']=[role.get((i,g),'background') for i,g in zip(D.IID,D.gene)]
    D=D[D.IID.isin(cases)].copy(); D['n_cand_genes_person']=D.groupby('IID').gene.transform('size')
    return D.merge(tot,on='IID',how='left').reset_index(drop=True), pd.DataFrame(tv)
def ranks(D,s):
    D=D.assign(s=s,r=np.random.default_rng(0).random(len(D))); out={}
    for iid,g in D.groupby('IID'):
        g=g.sort_values(['s','r'],ascending=[False,True]).reset_index(drop=True); out[iid]=g.index[g.label==1][0]+1
    return pd.Series(out)
def summ(r): return dict(n=len(r),top1=(r<=1).mean(),top5=(r<=5).mean(),top10=(r<=10).mean(),MRR=(1/r).mean())
def mk(it=200,seed=0): return HistGradientBoostingClassifier(max_depth=3,learning_rate=0.05,max_iter=it,class_weight='balanced',random_state=seed)
NOC=['max_cadd','max_cadd_hom']
SETS={'Model_A':A_F,'Model_B':B_F,'Model_A_noCADD':[f for f in A_F if f not in NOC],'Model_B_noCADD':[f for f in B_F if f not in NOC]}
res=[];pair=[];rk_all={}
for seed in range(5):
    D,tv=make(seed); sc={'Random':np.random.default_rng(seed).random(len(D)),'CADD_only':D.max_cadd.values,'Rule_hom_x_CADD':D.max_cadd_hom.values+0.001*D.max_cadd.values}
    for nm,F in SETS.items():
        s_=np.zeros(len(D))
        for tr,te in GroupKFold(5).split(D,D.label,D.IID):
            s_[te]=mk(200,seed).fit(D.iloc[tr][F],D.iloc[tr].label).predict_proba(D.iloc[te][F])[:,1]
        sc[nm]=s_
    R={k:ranks(D,v) for k,v in sc.items()}
    for k,r in R.items(): res.append(dict(split='person-level',seed=seed,method=k,**summ(r)))
    for a,b in (('Model_A','Model_B'),('Model_A_noCADD','Model_B_noCADD')):
        d=R[a]-R[b]   # >0 means B ranks the true gene higher (smaller rank)
        t1a,t1b=(R[a]<=1),(R[b]<=1); n01=int((~t1a&t1b).sum()); n10=int((t1a&~t1b).sum())
        try: p=wilcoxon(R[a],R[b]).pvalue if (d!=0).any() else 1.0
        except Exception: p=np.nan
        pair.append(dict(split='person-level',seed=seed,pair=f'{a} vs {b}',n=len(d),mean_rank_diff_A_minus_B=d.mean(),median_diff=d.median(),
            B_better=int((d>0).sum()),A_better=int((d<0).sum()),tie=int((d==0).sum()),top1_only_B=n01,top1_only_A=n10,wilcoxon_p=p,
            top1_diff_B_minus_A=(t1b.mean()-t1a.mean())))
    if seed==0: D.to_csv('step7_matched5_benchmark_table_seed0.csv',index=False); tv.to_csv('step7_variant_level5_seed0.csv',index=False); print('persons',D.IID.nunique(),'rows',len(D),'roles',D.role.value_counts().to_dict())
    # unseen genes/variants: whole causal genes held out, also removed from the training rows entirely
    tg=D[D.label==1].groupby('IID').gene.first(); genes=np.array(sorted(tg.unique())); rng=np.random.default_rng(seed); rng.shuffle(genes); fold={g:i%5 for i,g in enumerate(genes)}
    pf=tg.map(fold)
    for nm in ('Model_A','Model_B','Model_A_noCADD','Model_B_noCADD'):
        F=SETS[nm]; s_=pd.Series(0.0,index=D.index)
        for f in range(5):
            tp=pf[pf==f].index; fg=set(g for g,i in fold.items() if i==f)
            trm=(~D.IID.isin(tp))&(~D.gene.isin(fg)); tem=D.IID.isin(tp)
            s_[tem]=mk(200,seed).fit(D[trm][F],D[trm].label).predict_proba(D[tem][F])[:,1]
        R[nm+'_unseen']=ranks(D,s_.values)
        res.append(dict(split='unseen-gene+variant',seed=seed,method=nm,**summ(R[nm+'_unseen'])))
    for a,b in (('Model_A_unseen','Model_B_unseen'),):
        d=R[a]-R[b]; t1a,t1b=(R[a]<=1),(R[b]<=1)
        try: p=wilcoxon(R[a],R[b]).pvalue if (d!=0).any() else 1.0
        except Exception: p=np.nan
        pair.append(dict(split='unseen-gene+variant',seed=seed,pair='Model_A vs Model_B',n=len(d),mean_rank_diff_A_minus_B=d.mean(),median_diff=d.median(),B_better=int((d>0).sum()),A_better=int((d<0).sum()),tie=int((d==0).sum()),
            top1_only_B=int((~t1a&t1b).sum()),top1_only_A=int((t1a&~t1b).sum()),wilcoxon_p=p,top1_diff_B_minus_A=(t1b.mean()-t1a.mean())))
    if seed==0: pd.DataFrame(R).to_csv('step7_matched5_paired_ranks_seed0.csv')
RR=pd.DataFrame(res); RR.to_csv('step7_matched5_results_by_seed.csv',index=False)
S=RR.groupby(['split','method'])[['n','top1','top5','top10','MRR']].agg(['mean','std']).round(3); S.to_csv('step7_matched5_summary.csv'); print(S[[('top1','mean'),('top1','std'),('top5','mean'),('top10','mean'),('MRR','mean')]])
P=pd.DataFrame(pair); P.to_csv('step7_paired_ranking5.csv',index=False)
print(P.groupby(['split','pair'])[['mean_rank_diff_A_minus_B','B_better','A_better','tie','top1_only_B','top1_only_A','wilcoxon_p','top1_diff_B_minus_A']].mean().round(3).to_string())

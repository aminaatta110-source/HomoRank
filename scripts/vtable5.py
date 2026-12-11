"""Distribution table: inserted vs background variants (CADD, AF, consequence)."""
import gzip, re, numpy as np, pandas as pd
A='/mnt/user-data/attachments/957c2b42-1d30-56c7-ba36-f56649320401/'
VEP=A+'21a39c78-step5_variants_for_annotation_2026-11-25-00-20_VEP.tsv.gz'
a=pd.read_csv('s4/step4_rare_in_roh.csv'); a['chrom']=a.CHR.astype(str).str.replace('chr','').str.replace('23','X')
a['key']=a.chrom+':'+a.POS.astype(str)+':'+a.REF+':'+a.ALT; keys=set(a.key)
RANK={'HIGH':3,'MODERATE':2,'LOW':1,'MODIFIER':0}
best={}
with gzip.open(VEP,'rt') as f:
    for l in f:
        if l.startswith('Uploaded_variation'): h=l.rstrip('\n').split('\t'); continue
        if l[0]=='#': continue
        x=l.rstrip('\n').split('\t'); r=dict(zip(h,x)); c,p=r['Location'].split(':'); k=f"{c}:{p}:{r['Ref']}:{r['Allele']}"
        if k not in keys or r['BIOTYPE']!='protein_coding': continue
        sc=RANK.get(r['IMPACT'],0)
        if k not in best or sc>best[k][0]: best[k]=(sc,r['Consequence'])
def cls(c):
    if re.search('stop_gained|frameshift|splice_acceptor|splice_donor|start_lost|stop_lost',c): return 'LoF'
    if 'missense' in c: return 'missense'
    if 'synonymous' in c: return 'synonymous'
    if re.search('intron|upstream|downstream|intergenic|non_coding|UTR|NMD|regulatory|splice_region|splice_polypyrimidine',c): return 'noncoding/UTR/intronic'
    return 'other'
cad={}
import glob
for fn in ['0d4b58b1-GRCh38-v1.7_anno_a41f92c5e73c360b72600cbda973248d.tsv.gz','24779e54-GRCh38-v1.7_anno_a606ced43324934db91ed94bc73fb2d1.tsv.gz','a6ca6b5f-GRCh38-v1.7_anno_a58a07e8fd91d30ce9df6d751e2a2830.tsv.gz','cc398237-GRCh38-v1.7_anno_618ea66b290e1e40e1a1f994a721fd4c.tsv.gz']:
    for l in gzip.open(A+fn,'rt'):
        if l[0]=='#':
            if l.startswith('#Chrom'): h=l.rstrip('\n').split('\t'); ip=h.index('PHRED')
            continue
        x=l.rstrip('\n').split('\t'); k=f'{x[0]}:{x[1]}:{x[2]}:{x[3]}'
        if k in keys: cad[k]=float(x[ip])
a['cadd']=a.key.map(cad); a['cons']=a.key.map(lambda k: cls(best[k][1]) if k in best else np.nan)
bg=a.dropna(subset=['cadd','cons']).copy(); bg['hom']=(bg.ALT_COPIES==2)
v=pd.read_csv('step7_variant_level5_seed0.csv')
def icls(n,imp):
    p=re.search(r'\(p\.([^)]*)\)',n); p=p.group(1) if p else ''
    if imp==3: return 'LoF'
    if imp==2: return 'missense'
    if p.endswith('=') : return 'synonymous'
    return 'noncoding/UTR/intronic'
v['cons']=[icls(n,i) for n,i in zip(v.name,v.impact)]
groups={
 'INSERTED true variants (ClinVar, hom)':v[v.role=='true_inserted'].rename(columns={'cadd':'cadd','af':'AF'}),
 'Inserted het ClinVar decoys':v[v.role=='het_clinvar_decoy'].rename(columns={'af':'AF'}),
 'Matched hom missense decoys (real)':v[v.role=='hom_matched_decoy'].rename(columns={'af':'AF'}),
 'BACKGROUND all rare variants in ROH':bg.rename(columns={'AF':'AF'}),
 'BACKGROUND homozygous only':bg[bg.hom].rename(columns={'AF':'AF'}),
 'BACKGROUND hom missense CADD15-30 (comparable)':bg[bg.hom&(bg.cons=='missense')&bg.cadd.between(15,30)].rename(columns={'AF':'AF'}),
}
rows=[]
for nm,g in groups.items():
    c=g.cadd.dropna(); af=g.AF
    r={'group':nm,'n_variant_rows':len(g),'CADD_median':round(c.median(),1),'CADD_IQR':f'{c.quantile(.25):.1f}-{c.quantile(.75):.1f}','pct_CADD>=20':round(100*(c>=20).mean(),1),'pct_CADD>=30':round(100*(c>=30).mean(),1),
       'AF_median':round(af.median(),5),'AF_IQR':f'{af.quantile(.25):.4f}-{af.quantile(.75):.4f}'}
    for k in ['LoF','missense','synonymous','noncoding/UTR/intronic','other']: r['pct_'+k]=round(100*(g.cons==k).mean(),1)
    rows.append(r)
T=pd.DataFrame(rows); T.to_csv('table_inserted_vs_background_variants5.csv',index=False); pd.set_option('display.width',250); pd.set_option('display.max_columns',30); print(T.T.to_string())
# gene-level: true vs decoy vs background rows
D=pd.read_csv('step7_matched5_benchmark_table_seed0.csv')
G=D.groupby('role')[['n_rare_var','n_hom_var','max_cadd','max_cadd_hom','max_impact','n_lof','n_missense','min_af','roh_kb']].median().round(3); G['n_rows']=D.role.value_counts()
G.to_csv('table_gene_level5.csv'); print(G.to_string())

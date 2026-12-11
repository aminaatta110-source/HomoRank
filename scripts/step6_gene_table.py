"""Step 6: map rare variants (in ROH) to genes -> one row per person per candidate gene.
Inputs : step4_rare_in_roh.csv, step4_rare_males_no_roh.csv, VEP tsv.gz, CADD *.tsv.gz, recessive_genes.txt
Output : step6_gene_table.csv (autosomes + X females, in ROH)  and step6_gene_table_males_noROH.csv"""
import sys, gzip, glob
import pandas as pd, numpy as np
S4, VEP, CADDS, REC, OUT = sys.argv[1], sys.argv[2], sys.argv[3].split(','), sys.argv[4], sys.argv[5]
RANK = {'HIGH':3,'MODERATE':2,'LOW':1,'MODIFIER':0}
LOF = ('stop_gained','frameshift_variant','splice_acceptor_variant','splice_donor_variant','start_lost','stop_lost')

def norm(c): return str(c).replace('chr','').replace('_male','').replace('23','X')

# ---- variant list from step 4
a = pd.read_csv(f'{S4}/step4_rare_in_roh.csv'); a['in_roh']=1
b = pd.read_csv(f'{S4}/step4_rare_males_no_roh.csv'); b['in_roh']=0
for d in (a,b): d['chrom']=d.CHR.map(norm); d['key']=d.chrom+':'+d.POS.astype(str)+':'+d.REF+':'+d.ALT
b = b[~((b.chrom=='X') & (b.POS.between(10001,2781479) | b.POS.between(155701383,156030895)))]  # drop male PAR
keys = set(a.key)|set(b.key)
print('variant rows', len(a), len(b), 'unique variants', len(keys))

# ---- CADD (PHRED, RawScore) for the wanted variants
cadd = {}
for fn in CADDS:
    with gzip.open(fn,'rt') as f:
        for l in f:
            if l[0]=='#':
                if l.startswith('#Chrom'): h=l.rstrip('\n').split('\t'); ir,ip=h.index('RawScore'),h.index('PHRED')
                continue
            x=l.rstrip('\n').split('\t'); k=f'{x[0]}:{x[1]}:{x[2]}:{x[3]}'
            if k in keys and k not in cadd: cadd[k]=(float(x[ir]),float(x[ip]))
print('CADD scored', len(cadd), 'of', len(keys))

# ---- VEP: per variant x gene keep the most severe protein-coding transcript consequence
best = {}
with gzip.open(VEP,'rt') as f:
    for l in f:
        if l[0]=='#': 
            if l.startswith('#Uploaded'): h=l[1:].rstrip('\n').split('\t')
            continue
        if l.startswith('Uploaded_variation'): h=l.rstrip('\n').split('\t'); continue
        x=l.rstrip('\n').split('\t'); r=dict(zip(h,x))
        if r['SYMBOL']=='' or r['BIOTYPE']!='protein_coding': continue
        chrom,pos=r['Location'].split(':'); k=f"{chrom}:{pos}:{r['Ref']}:{r['Allele']}"
        if k not in keys: continue
        sc=(RANK.get(r['IMPACT'],0), r['MANE_SELECT']!='' or r['CANONICAL']=='YES')
        kk=(k,r['SYMBOL'])
        if kk not in best or sc>best[kk][0]: best[kk]=(sc,r['Consequence'],r['IMPACT'])
v = pd.DataFrame([(k,g,s[0],c,i) for (k,g),(s,c,i) in best.items()],columns=['key','gene','impact_rank','consequence','impact'])
v['is_lof']=v.consequence.str.contains('|'.join(LOF)).astype(int)
v['is_missense']=v.consequence.str.contains('missense').astype(int)
c = pd.DataFrame([(k,*s) for k,s in cadd.items()],columns=['key','cadd_raw','cadd_phred'])
v = v.merge(c,on='key',how='left')
print('variant-gene pairs', len(v), 'genes', v.gene.nunique())
rec = set(open(REC).read().split())

def build(d, name):
    m = d.merge(v,on='key')                       # variant x gene
    m['hom']=(m.ALT_COPIES==2).astype(int)
    m['cadd_phred']=m.cadd_phred.fillna(0)
    m['cadd_x_hom']=m.cadd_phred*m.hom
    g = m.groupby(['IID','gene']).agg(
        n_rare_var=('key','nunique'), n_hom_var=('hom','sum'),
        max_cadd=('cadd_phred','max'), max_cadd_hom=('cadd_x_hom','max'),
        max_impact=('impact_rank','max'), n_lof=('is_lof','sum'), n_missense=('is_missense','sum'),
        min_af=('AF','min'), roh_kb=('ROH_KB','max'), chrom=('chrom','first')).reset_index()
    g['n_cand_genes_person']=g.groupby('IID').gene.transform('size')
    g['in_recessive_panel']=g.gene.isin(rec).astype(int)
    g['label_true_gene']=0     # filled in step 7 (benchmark)
    g.to_csv(name,index=False); print(name, g.shape, 'persons', g.IID.nunique(), 'panel rows', g.in_recessive_panel.sum())
build(a, OUT)
build(b, OUT.replace('.csv','_males_noROH.csv'))

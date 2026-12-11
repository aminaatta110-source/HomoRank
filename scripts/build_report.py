import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak, KeepTogether
O='/mnt/user-data/outputs/'; W='/tmp/claude-0/s6/'; R=W+'rep/'
INK='#191919'; INK2='#666666'; GRID='#e6e6e6'
BLUE,ORG,AQ,VIO,GREY='#257de0','#f47230','#00b894','#6a4ce2','#9c9c9c'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':'#bbbbbb','axes.labelcolor':INK2,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False,'text.color':INK})
def clean(ax): ax.grid(axis='y',color=GRID,lw=.8); ax.set_axisbelow(True)
def lab(ax,bars,vals,fmt='{:.0f}'):
    for b,v in zip(bars,vals): ax.text(b.get_x()+b.get_width()/2,b.get_height()+1.2,fmt.format(v),ha='center',va='bottom',fontsize=7.5,color=INK)
# ---------- data
def seedmean(path,split=None):
    d=pd.read_csv(path)
    if split and 'split' in d: d=d[d.split==split]
    return d.groupby('method')[['top1','top5','top10','MRR']].mean()*[100,100,100,1], d.groupby('method').top1.std()*100
prog=[]
d=pd.read_csv(O+'step7_results_by_seed.csv').groupby('method').top1.mean()*100; prog.append(('1. Plain insertion',d['CADD_only'],np.nan,d['Model_A'],d['Model_B']))
d=pd.read_csv(O+'step7_weak_results_by_seed.csv').groupby('method').top1.mean()*100; prog.append(('2. Weak variants\n+ carrier decoys',d['CADD_only'],d['Rule_hom_x_CADD'],d['Model_A'],d['Model_B']))
d=pd.read_csv(O+'step7_final_results_by_seed.csv').groupby('method').top1.mean()*100; prog.append(('3. Borrowed real\ndecoys',d['CADD_only'],d['Rule_hom_x_CADD'],d['Model_A'],d['Model_B']))
d=pd.read_csv(O+'step7_matched5_results_by_seed.csv'); d=d[d.split=='person-level'].groupby('method').top1.mean()*100; prog.append(('4. Real decoys,\nsame code path',d['CADD_only'],d['Rule_hom_x_CADD'],d['Model_A'],d['Model_B']))
ben={}
for m in ('all','tight'):
    S=pd.read_csv(W+f'step7_benign_{m}_results_by_seed.csv'); ben[m]=S
    d=S[S.split=='person-level'].groupby('method').top1.mean()*100
    prog.append(('5. Benign decoys\n(CADD ±3)' if m=='all' else '6. Benign decoys\n(CADD ±1)',d['CADD_only'],d['Rule_hom_x_CADD'],d['Model_A'],d['Model_B']))
# ---------- Fig 1 progression
fig,ax=plt.subplots(figsize=(7.2,3.3)); x=np.arange(len(prog)); w=.2
series=[('CADD only',1,BLUE),('Simple rule (homozygous × CADD)',2,ORG),('Model A (variants)',3,AQ),('Model B (variants + ROH)',4,VIO)]
for i,(nm,k,c) in enumerate(series):
    v=[p[k] for p in prog]; b=ax.bar(x+(i-1.5)*w,[0 if np.isnan(t) else t for t in v],w*.92,color=c,label=nm)
    for bb,t in zip(b,v):
        if not np.isnan(t): ax.text(bb.get_x()+bb.get_width()/2,t+1,f'{t:.0f}',ha='center',fontsize=6.8)
ax.set_xticks(x); ax.set_xticklabels([p[0] for p in prog],fontsize=7); ax.set_ylabel('Top-1 accuracy (%)'); ax.set_ylim(0,128); clean(ax)
ax.legend(ncol=2,fontsize=7.5,frameon=False,loc='upper right'); ax.set_title('Accuracy falls as construction bias is removed',loc='left',fontsize=10,color=INK)
fig.tight_layout(); fig.savefig(R+'f1.png',dpi=200); plt.close()
# ---------- Fig 2 final results
meths=[('Random','Random',GREY),('CADD_only','CADD\nonly',BLUE),('Rule_hom_x_CADD','Simple\nrule',ORG),('Model_A','Model\nA',AQ),('Model_B','Model\nB',VIO),('Model_A_noCADD','Model A\nno CADD',AQ)]
fig,axs=plt.subplots(1,2,figsize=(7.2,3.2),sharey=True)
for ax,m,t in zip(axs,('all','tight'),('Benign decoys, CADD matched ±3','Benign decoys, CADD matched ±1 (tighter)')):
    S=ben[m]; S=S[S.split=='person-level']; mu=S.groupby('method').top1.mean()*100; sd=S.groupby('method').top1.std()*100
    v=[mu[k] for k,_,_ in meths]; e=[sd[k] for k,_,_ in meths]
    b=ax.bar(range(len(meths)),v,.7,color=[c for _,_,c in meths],yerr=e,capsize=2,error_kw=dict(lw=.8,ecolor='#444'))
    for bb,t_ in zip(b,v): ax.text(bb.get_x()+bb.get_width()/2,t_+4,f'{t_:.0f}',ha='center',fontsize=7.5)
    ax.set_xticks(range(len(meths))); ax.set_xticklabels([n for _,n,_ in meths],fontsize=6.8); ax.set_title(t,loc='left',fontsize=8.5); ax.set_ylim(0,100); clean(ax)
axs[0].set_ylabel('Top-1 accuracy (%)'); fig.tight_layout(); fig.savefig(R+'f2.png',dpi=200); plt.close()
# ---------- Fig 3 unseen
fig,axs=plt.subplots(1,2,figsize=(7.2,2.9),sharey=True)
for ax,m,t in zip(axs,('all','tight'),('CADD matched ±3','CADD matched ±1')):
    S=ben[m]; xs=np.arange(2); w=.34
    for i,(k,c,n) in enumerate((('Model_A',AQ,'Model A'),('Model_B',VIO,'Model B'))):
        v=[S[(S.split=='person-level')&(S.method==k)].top1.mean()*100,S[(S.split=='unseen-gene+variant')&(S.method==k)].top1.mean()*100]
        b=ax.bar(xs+(i-.5)*w,v,w*.9,color=c,label=n); lab(ax,b,v)
    ax.set_xticks(xs); ax.set_xticklabels(['Split by person\n(genes may be seen)','Unseen genes\n+ variants'],fontsize=7.5); ax.set_title(t,loc='left',fontsize=8.5); ax.set_ylim(0,85); clean(ax)
axs[0].set_ylabel('Top-1 accuracy (%)'); axs[0].legend(frameon=False,fontsize=7.5,loc='upper right'); fig.tight_layout(); fig.savefig(R+'f3.png',dpi=200); plt.close()
# ---------- Fig 4 paired
rows=[]
for m,tt in (('all','±3'),('tight','±1')):
    P=pd.read_csv(W+f'step7_benign_paired_{m}.csv')
    for (sp,pr),g in P.groupby(['split','pair']):
        if pr!='Model_A vs Model_B': continue
        rows.append((f'{"Person split" if sp=="person-level" else "Unseen genes"}\nCADD {tt}',g.B_better.mean(),g.tie.mean(),g.A_better.mean(),g.n.mean(),g.top1_diff_B_minus_A.mean()*100,g.wilcoxon_p.median()))
fig,ax=plt.subplots(figsize=(7.2,2.9)); y=np.arange(len(rows))
nn=[r[4] for r in rows]; bb=[100*r[1]/r[4] for r in rows]; tt_=[100*r[2]/r[4] for r in rows]; aa=[100*r[3]/r[4] for r in rows]
ax.barh(y,bb,color=VIO,label='ROH model (B) ranks true gene higher'); ax.barh(y,tt_,left=bb,color='#d9d9d9',label='Same rank (tie)'); ax.barh(y,aa,left=np.array(bb)+np.array(tt_),color=AQ,label='Variant-only (A) ranks it higher')
for i,r in enumerate(rows):
    ax.text(bb[i]/2,i,f'{bb[i]:.0f}%',ha='center',va='center',color='white',fontsize=7.5); ax.text(bb[i]+tt_[i]/2,i,f'{tt_[i]:.0f}%',ha='center',va='center',fontsize=7.5); ax.text(bb[i]+tt_[i]+aa[i]/2,i,f'{aa[i]:.0f}%',ha='center',va='center',color='white',fontsize=7.5)
    ax.text(101,i,f'ΔTop-1 {r[5]:+.1f} pts, p≈{r[6]:.2f}',va='center',fontsize=7.5,color=INK2)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows],fontsize=7.5); ax.set_xlim(0,138); ax.set_xticks([0,25,50,75,100]); ax.set_xlabel('Share of cases (%)'); ax.invert_yaxis()
ax.legend(frameon=False,fontsize=7,loc='upper center',bbox_to_anchor=(.42,-.22),ncol=3); fig.tight_layout(); fig.savefig(R+'f4.png',dpi=200); plt.close()
# ---------- Fig 5 control within-person
C=pd.read_csv(W+'control_within_person.csv'); C=C[C.version.isin(['all','tight'])]
fig,ax=plt.subplots(figsize=(7.2,2.8)); feats=[('max_cadd_hom','CADD'),('min_af','Allele\nfrequency'),('n_rare_var','Variants\nper gene'),('roh_kb','ROH\nlength')]; xs=np.arange(len(feats)); w=.34
for i,(m,c,n) in enumerate((('all',BLUE,'CADD ±3'),('tight',ORG,'CADD ±1'))):
    v=[C[(C.version==m)&(C.feature==f)].P_true_higher_than_decoy.iloc[0] for f,_ in feats]; b=ax.bar(xs+(i-.5)*w,v,w*.9,color=c,label=n); lab(ax,b,v,'{:.2f}')
ax.axhline(.5,color=INK,lw=1,ls=(0,(4,3))); ax.set_xlim(-.6,4.3); ax.text(4.25,.515,'0.5 = no difference',fontsize=7,ha='right',va='bottom',color=INK2)
ax.set_xticks(xs); ax.set_xticklabels([n for _,n in feats],fontsize=7.5); ax.set_ylim(0,.9); ax.set_ylabel('P(true variant > its decoy)'); clean(ax); ax.legend(frameon=False,fontsize=7.5,loc='upper right',bbox_to_anchor=(1,1.02))
for t in ax.texts:
    if t.get_text()[0:1]=='0' and len(t.get_text())==4: t.set_position((t.get_position()[0],t.get_position()[1]+.01))
fig.subplots_adjust(bottom=.2,left=.09,right=.98,top=.95); fig.savefig(R+'f5.png',dpi=200); plt.close()
# ---------- Fig 6 distribution (row level CADD)
D=pd.read_csv(W+'step7_benign_tight_benchmark_table_seed0.csv'); bins=np.arange(0,46,2.5)
fig,ax=plt.subplots(figsize=(7.2,3.4))
for role,c,n in (('background',GREY,'Background genes (all other rare variants)'),('true',ORG,'Inserted true variant (ClinVar P/LP, homozygous)'),('benign_hom_decoy',BLUE,'Matched decoy (ClinVar benign, homozygous)'),('het_clinvar_decoy',VIO,'Carrier decoy (ClinVar P/LP, heterozygous)')):
    x=D[D.role==role].max_cadd.clip(0,44.9); h,_=np.histogram(x,bins=bins); ax.step(bins[:-1],100*h/h.sum(),where='post',color=c,lw=1.6,label=n)
ax.set_xlabel('Highest CADD score in the gene (PHRED)'); ax.set_ylabel('% of genes in group'); clean(ax); ax.legend(frameon=False,fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.28),ncol=2); ax.set_title('Inserted and decoy variants now overlap; background does not',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(R+'f6.png',dpi=200); plt.close()
# ---------- tables
def fmt(v,p=1): return f'{v:.{p}f}'
def vt(role,name,df):
    x=df[df.role==role]; c=x.max_cadd
    return [name,len(x),f'{c.median():.1f} ({c.quantile(.25):.1f}–{c.quantile(.75):.1f})',f'{100*(c>=20).mean():.0f}%',f'{x.min_af.median():.4f}']
T1=pd.read_csv(O+'table_inserted_vs_background_variants5.csv')
bg=T1[T1.group.str.startswith('BACKGROUND all')].iloc[0]; bh=T1[T1.group.str.startswith('BACKGROUND homozygous')].iloc[0]
t1=[['Group','n','CADD median (IQR)','% CADD ≥ 20','AF median','% missense','% LoF','% non-coding']]
for role,nm,cons in (('true','Inserted true variant (P/LP, hom)',('100','0','0')),('benign_hom_decoy','Matched decoy (benign, hom)',('100','0','0')),('het_clinvar_decoy','Carrier decoy (P/LP, het)',None)):
    r=vt(role,nm,D); x=D[D.role==role]
    if cons is None: cons=(f'{100*((x.n_missense>0)&(x.n_lof==0)).mean():.0f}',f'{100*(x.n_lof>0).mean():.0f}','0')
    t1.append(r+list(cons))
t1.append(['Background: all rare variants in ROH (variant level)',int(bg.n_variant_rows),f'{bg.CADD_median} ({bg.CADD_IQR.replace("-","–")})',f'{bg["pct_CADD>=20"]:.0f}%',f'{bg.AF_median:.4f}',f'{bg.pct_missense:.1f}',f'{bg.pct_LoF:.1f}',f'{bg["pct_noncoding/UTR/intronic"]:.1f}'])
t1.append(['Background: homozygous only (variant level)',int(bh.n_variant_rows),f'{bh.CADD_median} ({bh.CADD_IQR.replace("-","–")})',f'{bh["pct_CADD>=20"]:.0f}%',f'{bh.AF_median:.4f}',f'{bh.pct_missense:.1f}',f'{bh.pct_LoF:.1f}',f'{bh["pct_noncoding/UTR/intronic"]:.1f}'])
rr=[['Method','Top-1 %','Top-5 %','Top-10 %','MRR']]
for m,lbl in (('all','Benign decoys, CADD ±3'),('tight','Benign decoys, CADD ±1')):
    S=ben[m]
    for sp,sl in (('person-level','person split'),('unseen-gene+variant','unseen genes')):
        g=S[S.split==sp].groupby('method')[['top1','top5','top10','MRR']].mean()
        for k,n in (('CADD_only','CADD only'),('Rule_hom_x_CADD','Simple rule'),('Model_A','Model A (variants)'),('Model_B','Model B (variants + ROH)'),('Model_A_noCADD','Model A without CADD')):
            if k in g.index: rr.append([f'{lbl} · {sl} · {n}',fmt(100*g.loc[k,'top1']),fmt(100*g.loc[k,'top5']),fmt(100*g.loc[k,'top10']),f'{g.loc[k,"MRR"]:.2f}'])
# ---------- PDF
ss=getSampleStyleSheet(); H1=ParagraphStyle('h1',parent=ss['Heading1'],fontSize=14,textColor=colors.HexColor(INK),spaceBefore=10,spaceAfter=4)
H2=ParagraphStyle('h2',parent=ss['Heading2'],fontSize=11,textColor=colors.HexColor(INK),spaceBefore=8,spaceAfter=3)
P_=ParagraphStyle('p',parent=ss['BodyText'],fontSize=9.2,leading=12.6,textColor=colors.HexColor(INK)); SM=ParagraphStyle('sm',parent=P_,fontSize=8,leading=10.5,textColor=colors.HexColor(INK2))
BL=ParagraphStyle('bl',parent=P_,leftIndent=12,bulletIndent=2,spaceAfter=1.5)
def bl(t): return Paragraph(t,BL,bulletText='•')
def tbl(data,cw,fs=7.6):
    t=Table([[Paragraph(str(c),ParagraphStyle('c',parent=P_,fontSize=fs,leading=fs+2.2)) for c in r] for r in data],colWidths=cw,repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#eef2f7')),('LINEBELOW',(0,0),(-1,-1),.25,colors.HexColor('#d5d5d5')),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('TOPPADDING',(0,0),(-1,-1),2.5),('BOTTOMPADDING',(0,0),(-1,-1),2.5)])); return t
def img(p,w=17): 
    from PIL import Image as I; a,b=I.open(p).size; return Image(p,width=w*cm,height=w*cm*b/a)
doc=SimpleDocTemplate(O+'AutoZyme_results_report.pdf',pagesize=A4,leftMargin=1.9*cm,rightMargin=1.9*cm,topMargin=1.7*cm,bottomMargin=1.6*cm,title='AutoZyme: benchmark validity and results',author='Amina')
S=[]
S.append(Paragraph('AutoZyme: ROH-based candidate-gene prioritisation',ParagraphStyle('t',parent=ss['Title'],fontSize=18,spaceAfter=2)))
S.append(Paragraph('Benchmark validity, results and paired comparison of Variant-only vs Variant + ROH models. Prepared for Dr. Mariam and Dr. Nouf.',SM)); S.append(Spacer(1,6))
S.append(Paragraph('Summary',H1))
for t in ['<b>Question.</b> Does adding ROH-derived features to variant-level evidence improve candidate-gene ranking within ROH?',
 '<b>Finding 1 holds.</b> The gradient-boosted models rank the inserted disease gene first in <b>55–63%</b> of cases, against 7–10% for CADD alone and 45–53% for a simple homozygous × CADD rule (random: 1%). On genes and variants never seen in training they reach <b>50–59%</b>.',
 '<b>Finding 2 holds.</b> ROH features did <b>not</b> improve ranking (Model B 1–2 points below Model A at Top-1; paired Wilcoxon p ≈ 0.2; unseen genes: no difference).',
 '<b>Benchmark bias was real.</b> The first version gave 98% because inserted ClinVar variants differed sharply from the background (94% CADD ≥ 20 vs 1%). After matching decoys for CADD, zygosity, source, ROH length and row structure, accuracy fell to the ranges above. Earlier apparent ROH gains of 2–6 points were construction artifacts and are withdrawn.',
 '<b>Limits.</b> Cases are simulated in healthy European controls; ClinVar and CADD are not independent; a real solved-case cohort is still needed for independent validation.']: S.append(bl(t))
S.append(Paragraph('1. ROH detection and candidate-gene selection',H1))
for t in ['<b>Data.</b> 633 European samples from the 1000 Genomes 30x NYGC data, GRCh38 (CEU 179, IBS 157, TSI 107, FIN 99, GBR 91); chromosomes 1–22 and X (females, 328, for ROH); Y: rare variants in 305 males only. Controls only.',
 '<b>ROH.</b> PLINK 1.9 <i>--homozyg</i> on biallelic SNVs thinned to MAF ≥ 0.05 and ≥ 10 kb spacing; 50 SNPs, ≥ 1000 kb, density 50, gap 1000, window 50 SNPs / 1 het / 5 missing / threshold 0.05. Result: 21,122 blocks on chr 1–22 (all 633 people have ≥ 1; median 1.25 Mb) and 2,287 on X (females).',
 '<b>Rare variants in ROH.</b> ALT allele frequency &lt; 0.01 within the same 633 people (AC ≥ 1) and lying inside the carrier\'s own ROH: 491,167 person-variant rows.',
 '<b>Annotation.</b> CADD GRCh38-v1.7 and Ensembl VEP on 261,715 variants in gene spans (UCSC RefSeq); the most severe protein-coding consequence per variant and gene.',
 '<b>One row per person per gene.</b> 83,166 rows, about 131 candidate genes per person. Features: number of rare and homozygous variants, maximum CADD (overall and among homozygous), worst VEP impact, number of LoF and missense variants, lowest allele frequency (Model A); plus ROH block length, candidate genes per person and total ROH (Model B). The PanelApp panel flag and ClinVar are not model features.']: S.append(bl(t))
S.append(PageBreak()); S.append(Paragraph('2. Why the first benchmark was biased',H1))
S.append(Paragraph('Table 1 compares inserted and decoy variants with the background. Background variants are 97% non-coding with median CADD 2.2; the inserted ClinVar variants are all missense with median CADD about 26. A model only had to find "the damaging homozygous gene". Figure 1 shows the effect of each corrective step.',P_)); S.append(Spacer(1,4))
S.append(tbl(t1,[4.5*cm,1.5*cm,2.7*cm,1.5*cm,1.4*cm,1.7*cm,1.2*cm,2.0*cm]))
S.append(Paragraph('Gene-level rows for the first three groups (one benchmark seed, CADD ±1 version); background rows are variant level. Allele frequency of inserted and decoy variants is a simulation assumption (drawn from the same distribution), not an observed value.',SM))
S.append(img(R+'f6.png',16.5)); S.append(Paragraph('Figure 1. Highest CADD in the gene: inserted variant, decoys and background.',SM))
S.append(PageBreak())
S.append(Paragraph('3. Harder benchmark with comparable background',H1))
for t in ['<b>True case.</b> A real ClinVar pathogenic / likely pathogenic missense variant (CADD 15–30), inserted <b>homozygous</b> into a person whose own PLINK ROH covers it; the person\'s real calls in that gene stay. One case per person (618 people, 5 random seeds).',
 '<b>Matched decoys from the same source.</b> Up to 5 ClinVar <b>benign / likely benign</b> missense variants, homozygous, inside the person\'s own ROH, with CADD within ±3 (looser) or ±1 (tighter) of the true variant, plus 1–3 heterozygous ClinVar pathogenic carriers in other genes. All are planted by the same code path as the true variant, so row structure and ROH length are equal.',
 '<b>Models.</b> Gradient-boosted trees (200 shallow trees), Model A (variants) vs Model B (variants + ROH), against CADD-only, a homozygous × CADD rule and random ranking. Evaluation: Top-1/5/10 and MRR, split by person.']: S.append(bl(t))
S.append(img(R+'f1.png',17)); S.append(Paragraph('Figure 2. Top-1 accuracy for each benchmark version. Accuracy drops from 98% to 55–63% as artifacts are removed; the models stay above the simple rule.',SM))
S.append(img(R+'f2.png',17)); S.append(Paragraph('Figure 3. Final benchmark, split by person (mean of 5 seeds, bars show SD). The tighter ±1 matching leaves fewer decoys per case and is therefore easier; the true range is about 55–63%.',SM))
S.append(PageBreak())
S.append(Paragraph('4. Unseen genes and variants',H1))
S.append(Paragraph('Whole causal genes are held out: every person whose true gene is in the test fold is a test person, and all rows of those genes are removed from the training data, so neither the gene nor the variant was seen. (With a plain person split, 91% of test genes also appeared in training.)',P_))
S.append(img(R+'f3.png',17)); S.append(Paragraph('Figure 4. Accuracy on unseen genes is about 5 points lower; the models do not rely on memorised genes.',SM))
S.append(Paragraph('5. Paired ranking: Variant-only (A) vs Variant + ROH (B)',H1))
S.append(Paragraph('Both models rank the same cases. For each person the rank of the true gene under A is compared with B (paired Wilcoxon signed-rank test per seed; median p shown). About 70–80% of cases tie; B is better and worse about equally often; at Top-1, B is 1–1.4 points lower on the person split and equal on unseen genes. There is no evidence that ROH features improve ranking here. Likely reason: every candidate gene is already inside an ROH (step 4 filter), so ROH adds little to separate the true gene.',P_))
S.append(img(R+'f4.png',17)); S.append(Paragraph('Figure 5. Paired comparison of the rank of the true gene under Model A and Model B.',SM))
S.append(Paragraph('6. Control: is the benchmark clean?',H1))
S.append(Paragraph('Within each person, how often does the inserted variant beat its own decoys? 0.5 means no difference. With ±3 matching, CADD still favours the true variant (0.67); with ±1 matching it is nearly clean (0.55). Allele frequency and ROH length are balanced; decoy genes carry slightly more variants (0.44). Residual CADD advantage in the ±3 version may inflate its scores a little; the ±1 version removes it but leaves fewer decoys. Reported accuracy is therefore given as a range.',P_))
S.append(img(R+'f5.png',17)); S.append(Paragraph('Figure 6. Within-person control comparison, true variant vs decoys.',SM))
S.append(PageBreak())
S.append(Paragraph('7. Full results table (mean of 5 seeds)',H1)); S.append(tbl(rr,[10.2*cm,1.6*cm,1.6*cm,1.7*cm,1.5*cm],7.4))
S.append(Paragraph('Without CADD (ClinVar and CADD are not independent), Model A still reaches 36% (±3) and 54% (±1) Top-1, far above random, so results do not depend on that link alone. Female chromosome X cases (about 29 people, 8 genes) give Model A 51–68% and Model B 54–65% Top-1; the sample is too small for firm conclusions. Chromosome Y has no disease panel and was not evaluated.',SM))
S.append(Paragraph('8. Corrections, limitations and next steps',H1))
for t in ['<b>Gene list.</b> The ClinVar gene list had 288 genes (237 green panel genes plus 51 others), giving 274 genes with variants (earlier text said 237).',
 '<b>Review status.</b> ClinVar variants were not filtered by review status; a run with only well-reviewed variants (several submitters or expert panel) is planned.',
 '<b>Exclusions.</b> 8 of 633 people had no ROH covering any ClinVar variant of the list; a further 10 had no variant of the required type in ROH (618 and 615 people in the final runs).',
 '<b>Simulation.</b> Cases are simulated in healthy European controls, not real patients; inserted-variant allele frequency is assumed; indels are not included; ROH are called on common markers only (MAF ≥ 0.05 thinning not yet compared with other autozygosity mappers).',
 '<b>Two-dataset plan.</b> Keep the computational benchmark for development and controlled stress-testing; in parallel obtain a small independent cohort of genetically solved recessive cases (confirmed homozygous pathogenic variant inside ROH) for validation without inserted variants. Dr. Mariam also asked for a comparison with another tool on 50 random samples.',
 '<b>Open questions.</b> Variant-only test for male X? Disease panel for Y?']: S.append(bl(t))
doc.build(S)
print('ok')

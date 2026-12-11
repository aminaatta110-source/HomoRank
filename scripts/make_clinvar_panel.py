# Run in C:\ROH_Project:  python make_clinvar_panel.py
# Needs: variant_summary.txt.gz (do NOT unzip) and recessive_genes_plus_AGXT.txt in the same folder.
import gzip, csv, sys
genes=set(open('recessive_genes_plus_AGXT.txt').read().split())
n=0
with gzip.open('variant_summary.txt.gz','rt',encoding='utf-8',errors='replace') as f, open('clinvar_panel_pathogenic.tsv','w',newline='',encoding='utf-8') as o:
    r=csv.reader(f,delimiter='\t'); h=next(r); ix={c:i for i,c in enumerate(h)}
    w=csv.writer(o,delimiter='\t'); w.writerow(['Gene','Name','Significance','ReviewStatus','Chrom','Pos','Ref','Alt'])
    for x in r:
        if x[ix['Assembly']]!='GRCh38' or x[ix['Type']]!='single nucleotide variant': continue
        s=x[ix['ClinicalSignificance']]
        if 'athogenic' not in s or 'onflicting' in s or 'ncertain' in s: continue
        for g in x[ix['GeneSymbol']].split(';'):
            if g in genes:
                w.writerow([g,x[ix['Name']],s,x[ix['ReviewStatus']],x[ix['Chromosome']],x[ix['PositionVCF']],x[ix['ReferenceAlleleVCF']],x[ix['AlternateAlleleVCF']]]); n+=1
print('done, variants kept:',n,'-> clinvar_panel_pathogenic.tsv')

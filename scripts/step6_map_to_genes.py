"""Step 6: map rare variants to disease genes -> one row per person x gene.
Run from C:\\ROH_Project:  python step6_map_to_genes.py
Needs: pandas, numpy. Inputs in 03_results: step4 CSVs, CADD tsv.gz files (cadd\\*.tsv.gz),
VEP tsv.gz (vep\\*.tsv.gz); 04_scripts or here: genes.bed, recessive_genes_plus_Xlinked.txt"""
import glob, gzip, sys
import numpy as np, pandas as pd
R = "03_results/"
GENES = sys.argv[1] if len(sys.argv) > 1 else "recessive_genes_plus_Xlinked.txt"
want = set(open(GENES).read().split())
bed = pd.read_csv("genes.bed", sep="\t", header=None, names=["chrom","s","e","gene"])
bed = bed[bed.gene.isin(want)].copy(); bed["s"] += 1
print("disease genes found in genes.bed:", bed.gene.nunique(), "of", len(want))
# 1. step4 rows
a = pd.read_csv(R+"step4_rare_in_roh.csv"); a["group"] = "ROH"
b = pd.read_csv(R+"step4_rare_males_no_roh.csv"); b["group"] = "male_noROH"
d = pd.concat([a, b], ignore_index=True)
d["chrom"] = d.CHR.str.replace("_male", "", regex=False)
par = (d.chrom == "chrX") & (d.group == "male_noROH") & (((d.POS >= 10001) & (d.POS <= 2781479)) | ((d.POS >= 155701383) & (d.POS <= 156030895)))
print("male X PAR rows dropped:", int(par.sum())); d = d[~par]
# 2. gene overlap (genes may overlap -> one row per gene)
out = []
for c, g in bed.groupby("chrom"):
    x = d[d.chrom == c]
    for r in g.itertuples():
        m = x[(x.POS >= r.s) & (x.POS <= r.e)].copy(); m["gene"] = r.gene; out.append(m)
d = pd.concat(out, ignore_index=True)
d["vid"] = d.chrom.str[3:] + ":" + d.POS.astype(str) + ":" + d.REF + ":" + d.ALT
print("person-variants in disease genes:", len(d), " unique variants:", d.vid.nunique())
need = set(d.vid)
# 3. CADD: max PHRED per variant
cad = {}
for f in glob.glob("cadd/*.tsv.gz"):
    for ch in pd.read_csv(f, sep="\t", comment="#", header=None, usecols=[0,1,2,3,152], chunksize=200000, dtype=str, names=None):
        ch.columns = ["c","p","r","a","phred"]
        ch["vid"] = ch.c + ":" + ch.p + ":" + ch.r + ":" + ch.a
        ch = ch[ch.vid.isin(need)]; ch["phred"] = pd.to_numeric(ch.phred, errors="coerce")
        for v, s in ch.groupby("vid").phred.max().items():
            if s > cad.get(v, -1): cad[v] = s
d["CADD"] = d.vid.map(cad)
# 4. VEP: worst impact + consequence per variant
rank = {"HIGH": 4, "MODERATE": 3, "LOW": 2, "MODIFIER": 1}
vep = {}
for f in glob.glob("vep/*.tsv.gz"):
    for ch in pd.read_csv(f, sep="\t", usecols=["Location","Ref","Allele","Consequence","IMPACT"], chunksize=500000, dtype=str):
        ch["vid"] = ch.Location + ":" + ch.Ref + ":" + ch.Allele
        ch = ch[ch.vid.isin(need)]; ch["k"] = ch.IMPACT.map(rank)
        ch = ch.sort_values("k").groupby("vid").tail(1)
        for v, k, imp, cq in zip(ch.vid, ch.k, ch.IMPACT, ch.Consequence):
            if k > vep.get(v, (0,))[0]: vep[v] = (k, imp, cq.split("&")[0])
d["VEP_IMPACT"] = d.vid.map(lambda v: vep.get(v, (0, "NA", "NA"))[1])
d["VEP_CONSEQ"] = d.vid.map(lambda v: vep.get(v, (0, "NA", "NA"))[2])
d.drop(columns=["vid", "CHR"]).to_csv(R+"step6_variants_in_genes.csv", index=False)
# 5. one row per person x gene
d["hom"] = d.ALT_COPIES == 2
d["high"] = d.VEP_IMPACT.isin(["HIGH"]); d["mod"] = d.VEP_IMPACT == "MODERATE"
d["cadd20"] = d.CADD >= 20
g = d.groupby(["IID", "gene", "chrom"]).agg(group=("group", "first"), n_rare=("POS", "size"), n_hom=("hom", "sum"),
    n_high=("high", "sum"), n_moderate=("mod", "sum"), n_cadd20=("cadd20", "sum"), max_cadd=("CADD", "max"),
    mean_cadd=("CADD", "mean"), min_af=("AF", "min"), roh_kb=("ROH_KB", "max")).reset_index()
g.to_csv(R+"step6_candidate_genes.csv", index=False)
print("person x gene rows:", len(g), " persons:", g.IID.nunique(), " genes:", g.gene.nunique())
print("Done: step6_variants_in_genes.csv, step6_candidate_genes.csv")

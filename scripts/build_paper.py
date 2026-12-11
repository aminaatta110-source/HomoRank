from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak, KeepTogether
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.units import cm
ss=getSampleStyleSheet()
T=ParagraphStyle('t',parent=ss['Title'],fontSize=17,leading=21)
H=ParagraphStyle('h',parent=ss['Heading2'],fontSize=13,textColor=colors.HexColor('#1F3A5F'),spaceBefore=10)
H3=ParagraphStyle('h3',parent=ss['Heading3'],fontSize=11)
B=ParagraphStyle('b',parent=ss['BodyText'],fontSize=10,leading=14,alignment=4)
C=ParagraphStyle('c',parent=B,fontSize=8.5,leading=11,textColor=colors.HexColor('#444444'),alignment=0)
P=lambda s:Paragraph(s,B)
def fig(n,cap,w=15*cm):
    return KeepTogether([Image(f'/tmp/claude-0/s6/rep/f{n}.png',width=w,height=9*cm,kind='proportional'),Paragraph(cap,C),Spacer(1,6)])
def tbl(rows,w,fs=8.5):
    t=Table(rows,colWidths=w,repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#1F3A5F')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('GRID',(0,0),(-1,-1),0.4,colors.grey),('FONTSIZE',(0,0),(-1,-1),fs),('VALIGN',(0,0),(-1,-1),'TOP')]))
    return t
S=[Paragraph("HomoRank: a bias-checked machine-learning approach to ranking candidate genes for recessive disease within runs of homozygosity",T),
Paragraph("Amina, Ragad, Khulud (Almaarefa University); Dr. Maryam Eissa; Dr. Nouf. Author order and affiliations to be confirmed. DRAFT, 8 December 2026.",C),Spacer(1,8),
Paragraph("Abstract",H),
P("<b>Background.</b> Prioritising candidate genes in recessive disease is hard because even a restricted search space such as a patient's runs of homozygosity (ROH) holds over a hundred genes with rare variants. Machine-learning rankers can combine several lines of evidence, but labelled patient cohorts are scarce, and rankers tested on simulated cases risk learning how the cases were made rather than the biology."),
P("<b>Methods.</b> We built HomoRank, an AI-based ranker for candidate genes within ROH. Using 633 European genomes from the 1000 Genomes 30x data, we detected ROH with PLINK, kept rare variants (AF &lt; 1%) inside each person's ROH, annotated them with CADD and VEP, and produced one row per person per candidate gene (about 131 genes per person). Gradient-boosted trees ranked genes from variant-level features (Model A); a second model added ROH features (Model B). For evaluation we inserted real ClinVar pathogenic or likely pathogenic variants into the genomes and tested the benchmark itself for construction bias."),
P("<b>Results.</b> A first benchmark gave 98% Top-1, but inserted variants differed sharply from the background (94% with CADD &ge; 20 against 1%). After matching decoys from the same ClinVar source for CADD, zygosity, ROH length and row structure, Model A ranked the inserted gene first in 55-63% of cases and in the top five in about 98%, against 7-10% for CADD alone, 45-53% for a homozygous x CADD rule and 1% for random ranking. On genes and variants never seen in training, Top-1 was 50-59%. Adding ROH features did not change ranking (Top-1 -1.4 to +0.3 points; paired Wilcoxon p 0.18-0.61)."),
P("<b>Conclusions.</b> A learned ranker outperforms CADD and a simple zygosity rule on a bias-checked benchmark. The benchmark checks moved headline accuracy from 98% to about 60%, showing that simulated benchmarks need such checks. Cases are simulated in healthy controls; validation on real solved cases is planned."),
P("<b>Keywords:</b> gene prioritisation, machine learning, recessive disease, benchmark bias, runs of homozygosity, gradient boosting"),
Paragraph("1. Introduction",H),
P("In the children of related parents, the causal variant of a recessive disease often lies in a long homozygous stretch inherited from a common ancestor. Autozygosity mapping exploits this: tools such as AutozygosityMapper and HomozygosityMapper detect runs of homozygosity (ROH) from genotypes [1,2], and PLINK provides a general ROH caller [3]."),
P("An ROH set narrows the search but does not end it. In our data, a healthy person's ROH contain rare variants in about 131 genes, and a patient's list will be at least as long. Variant-prioritisation tools such as Exomiser rank variants using frequency, predicted pathogenicity and phenotype [4], and CADD condenses many annotations into one deleteriousness score [5]. A learned model could combine these lines of evidence into one gene ranking for each person."),
P("Two problems make such a model hard to trust. First, labelled cohorts of solved recessive cases with raw genotypes are scarce. Second, the usual substitute, inserting known pathogenic variants into control genomes, can teach a model to recognise how the cases were made. If inserted variants are more damaging, more coding or more homozygous than the background, a model can score highly without learning anything about disease."),
P("We therefore (1) built a reproducible pipeline from population genomes to a per-person candidate-gene table; (2) trained an AI-based ranker for candidate genes within ROH; (3) evaluated it on a benchmark whose construction bias is measured and reduced; and (4) tested, as a secondary question, whether ROH-derived features add to variant-level evidence."),
Paragraph("2. Methods",H),
Paragraph("2.1 Data and ROH detection",H3),
P("We used 633 unrelated Europeans from the 1000 Genomes Project (CEU 179, IBS 157, TSI 107, FIN 99, GBR 91; GRCh38), chromosomes 1-22 and X. ROH were called with PLINK 1.9 --homozyg on biallelic SNVs thinned to MAF &ge; 0.05 and &ge; 10 kb spacing, with 50 SNPs, 1,000 kb, density 50, gap 1,000 kb, and a sliding window of 50 SNPs allowing 1 heterozygote and 5 missing calls (threshold 0.05). This gave 21,122 blocks on chr1-22 (all 633 people had at least one; median 1.25 Mb) and 2,287 on X (females only, n=328). Males contributed variant-level features only; chromosome Y has rare variants only."),
Paragraph("2.2 Rare variants, annotation and gene table",H3),
P("Variants with ALT allele frequency &lt; 0.01 within the 633 people and lying inside the carrier's own ROH were kept (491,167 person-variant rows). CADD GRCh38 v1.7 and Ensembl VEP were run on 261,715 variants in gene spans (UCSC RefSeq); the most severe protein-coding consequence per variant and gene was used. The final table has one row per person per gene (83,166 rows, about 131 genes per person). Model A features: number of rare variants, number of homozygous rare variants, maximum CADD (overall and among homozygous variants), maximum VEP impact, number of loss-of-function and missense variants, minimum allele frequency. Model B added ROH block length covering the gene, number of candidate genes in the person and total ROH length. PanelApp panel membership and ClinVar status were never features."),
Paragraph("2.3 Benchmark construction",H3),
P("One real ClinVar pathogenic or likely pathogenic SNV (CADD 15-30 for the 'weak variant' setting) from a list of 288 recessive-disease genes (237 green biallelic PanelApp genes plus 51 others; 274 with usable variants) was inserted as homozygous into a person whose own ROH covered it (618 eligible people; 8 of 633 had no ROH covering any listed variant). Matched decoys were up to five ClinVar benign or likely benign missense variants, homozygous and inside the person's own ROH, with CADD within +/-3 (looser) or +/-1 (tighter) of the true variant, plus one to three heterozygous pathogenic carrier decoys. All variants were planted through the same code path so row structure and ROH length were equal. Allele frequency of inserted and decoy variants is a simulation assumption drawn from the same distribution. Strand was handled for minus-strand genes (CYP1B1, RPE65)."),
Paragraph("2.4 Models, baselines and evaluation",H3),
P("HistGradientBoostingClassifier (depth 3, learning rate 0.05, 200 iterations, balanced class weights) scored each gene; genes were ranked within person. Baselines: maximum CADD, a rule (homozygous x CADD) and random ranking. A no-CADD ablation checked dependence on CADD. Metrics: Top-1, Top-5, Top-10 and MRR. Folds were split by person (GroupKFold, 5 seeds). In the unseen setting, every person whose true gene was in the test fold was a test person and all rows of those genes were removed from training. Model A and B ranks were compared per case with a paired Wilcoxon test. A within-person control measured how often the true variant beat its own decoys on a single feature."),
Paragraph("3. Results",H),
Paragraph("3.1 The first benchmark was biased",H3),
P("Inserted ClinVar variants differed from the background. Background variants were 97% non-coding with median CADD 2.2; inserted variants were all missense with median CADD about 26, so a model only had to find 'the damaging homozygous gene'. Borrowed decoys also had longer ROH and more variants than true cases, creating an artefactual 2-6 point ROH gain that we withdrew."),
tbl([["Group","n","CADD median (IQR)","% CADD>=20","AF median","% missense","% LoF","% non-coding"],
["Inserted true variant (P/LP, hom)","618","26.7 (24.5-28.4)","96%","0.0024","100","0","0"],
["Matched decoy (benign, hom)","906","24.9 (23.5-26.9)","93%","0.0024","100","0","0"],
["Carrier decoy (P/LP, het)","1007","34.0 (28.8-37.0)","97%","0.0024","21","77","0"],
["Background: all rare variants in ROH","183529","2.2 (0.9-5.0)","1%","0.0032","1.7","0.1","97.2"],
["Background: homozygous only","24630","2.1 (0.8-4.8)","1%","0.0047","1.5","0.1","97.5"]],[4.6*cm,1.3*cm,2.8*cm,1.6*cm,1.5*cm,1.6*cm,1.1*cm,1.9*cm],7.5),
Paragraph("Table 1. Inserted and decoy variants versus background (gene-level rows, CADD +/-1 version, one seed; background rows are variant-level).",C),
fig(1,"Figure 1. Highest CADD in the gene: inserted variant, decoys and background."),
Paragraph("3.2 Performance on the matched benchmark",H3),
fig(2,"Figure 2. Top-1 accuracy for each benchmark version. Accuracy falls from 98% to 55-63% as artefacts are removed; models stay above the simple rule."),
fig(3,"Figure 3. Final benchmark, split by person (mean of 5 seeds, bars show SD). The tighter +/-1 matching leaves fewer decoys per case and is easier; the true range is about 55-63%."),
P("Model A ranked the inserted gene first in 55% (+/-3) and 63% (+/-1) of cases, versus 10% and 7% for CADD alone, 45% and 53% for the rule and 1% for random. Top-5 was about 98-99%. Without CADD, Model A still reached 36% (+/-3) and 54% (+/-1); ClinVar and CADD are not independent, so this is shown only as a check."),
Paragraph("3.3 Unseen genes and variants",H3),
fig(4,"Figure 4. Accuracy on unseen genes is about 5 points lower; the models do not rely on memorised genes."),
P("When whole causal genes were held out, Model A Top-1 was 50% (+/-3) and 59% (+/-1). With a plain person split, 91% of test genes also appeared in training."),
Paragraph("3.4 Do ROH features add anything?",H3),
fig(5,"Figure 5. Paired comparison of the true gene's rank under Model A and Model B."),
P("About 70-80% of cases tie. Top-1 change from adding ROH features was -1.3, -0.2, -1.4 and +0.3 points (person split +/-3, unseen +/-3, person split +/-1, unseen +/-1), with median paired p = 0.18, 0.37, 0.21, 0.61. Likely reason: every candidate gene is already inside an ROH, so ROH adds little to separate the true gene."),
Paragraph("3.5 Control: is the benchmark clean?",H3),
fig(6,"Figure 6. Within-person control: how often the true variant beats its own decoys, per single feature (0.5 = no difference)."),
P("CADD still favours the true variant at +/-3 (0.67) and is nearly neutral at +/-1 (0.55). Allele frequency and ROH length are balanced; decoy genes carry slightly more variants (0.44). Accuracy is therefore reported as a range."),
Paragraph("3.6 Full results (mean of 5 seeds)",H3),
tbl([["Setting","Method","Top-1 %","Top-5 %","Top-10 %","MRR"],
["+/-3, person split","CADD only","10.2","76.1","96.6","0.36"],
["","Simple rule","44.5","98.3","99.9","0.67"],
["","Model A","54.7","97.9","100.0","0.73"],
["","Model B","53.4","97.5","100.0","0.72"],
["","Model A no CADD","36.4","93.8","99.7","0.59"],
["+/-3, unseen genes","Model A","49.9","96.9","100.0","0.69"],
["","Model B","49.7","97.0","100.0","0.69"],
["","Model A no CADD","35.1","93.3","99.8","0.58"],
["+/-1, person split","CADD only","6.5","75.7","96.7","0.33"],
["","Simple rule","53.4","98.8","99.9","0.73"],
["","Model A","62.6","99.1","100.0","0.78"],
["","Model B","61.2","98.9","99.9","0.77"],
["","Model A no CADD","53.8","97.8","99.8","0.72"],
["+/-1, unseen genes","Model A","59.1","98.9","100.0","0.76"],
["","Model B","59.4","98.6","100.0","0.76"],
["","Model A no CADD","53.1","97.7","99.9","0.72"]],[3.6*cm,3.6*cm,2*cm,2*cm,2*cm,1.6*cm]),
Paragraph("Female chromosome X cases (about 29 people, 8 genes) gave Model A 51-68% and Model B 54-65% Top-1; the sample is too small for conclusions. Chromosome Y has no disease panel and was not evaluated.",C),
Paragraph("4. Discussion",H),
P("Three findings stand out. First, a learned ranker places the true gene in the top five in almost all simulated cases and first in about half to two thirds, far above CADD alone, and generalises to unseen genes. Second, benchmark construction matters as much as the model: a naive insertion design gave 98% Top-1, and matching decoys by CADD, consequence, zygosity and ROH handling brought it to 55-63%. Reporting bias checks alongside accuracy lets readers judge how much of a score reflects biology. Third, ROH-derived features gave no measurable gain, so the value lies in the variant-level ranker, with ROH as the region in which it is applied, as the mentors anticipated."),
P("The tighter the CADD match, the higher the Top-1, because remaining signal lies in zygosity, consequence and allele frequency; this suggests the model learns feature combinations beyond CADD, but simulated allele frequencies and ClinVar labels may still carry traces of construction."),
Paragraph("5. Limitations and planned validation",H),
P("&bull; The benchmark is simulated in healthy 1000 Genomes controls; accuracy on real patients is unknown.<br/>&bull; ClinVar review status was not filtered; a well-reviewed-only run is planned.<br/>&bull; ClinVar labels and CADD are not independent; matched decoys were scarce for some genes.<br/>&bull; Only SNVs and missense decoys; indels, splice and non-coding variants not covered.<br/>&bull; Chr X females only; males on X and chr Y variant-only analysis pending Dr. Mariam's decision.<br/>&bull; European ancestry only; ROH on MAF &ge; 0.05 thinned markers not compared with other mappers."),
P("<b>Planned validation (two datasets):</b> (1) the computational benchmark for development and stress-testing; (2) a small independent cohort of genetically solved recessive cases (homozygous pathogenic variant inside ROH) for validation without inserted variants; plus a comparison with another tool (e.g. Exomiser) on 50 random samples, and learning curves."),
Paragraph("6. Conclusions",H),
P("A machine-learning ranker for candidate recessive-disease genes outperformed CADD and a simple rule on a bias-checked benchmark, reaching 50-63% Top-1 and about 98% Top-5, including for unseen genes. Early benchmark designs overstated accuracy, so we recommend publishing bias checks with any such evaluation. ROH-derived features added nothing measurable. Validation on real solved cases and against an independent tool is the next step."),
Paragraph("References (from memory; verify before submission)",H),
P("1. Seelow D, et al. HomozygosityMapper: an interactive approach to homozygosity mapping. Nucleic Acids Res. 2009.<br/>2. Carr IM, et al. Autozygosity mapping tools (verify exact citation).<br/>3. Purcell S, et al. PLINK: a tool set for whole-genome association and population-based linkage analyses. Am J Hum Genet. 2007.<br/>4. Smedley D, et al. Next-generation diagnostics and disease-gene discovery with the Exomiser. Nat Protoc. 2015.<br/>5. Rentzsch P, et al. CADD: predicting the deleteriousness of variants throughout the human genome. Nucleic Acids Res. 2019.<br/>6. 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature. 2015.<br/>7. Landrum MJ, et al. ClinVar: improvements to accessing data. Nucleic Acids Res. 2020.<br/>8. McLaren W, et al. The Ensembl Variant Effect Predictor. Genome Biol. 2016."),
P("<b>Data availability.</b> 1000 Genomes, ClinVar and PanelApp are public. Pipeline and benchmark scripts are held by the authors and can be shared.")]
SimpleDocTemplate('/mnt/user-data/outputs/Research_paper_draft_full.pdf',pagesize=A4,leftMargin=2*cm,rightMargin=2*cm,topMargin=2*cm,bottomMargin=2*cm,title="Research paper draft").build(S)

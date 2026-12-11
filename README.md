# HomoRank

AI-based ranking of candidate genes for recessive disease within runs of homozygosity (ROH), with a bias-checked benchmark.

## What it does
1. 633 European genomes (1000 Genomes: CEU, IBS, TSI, FIN, GBR), chr1-22 + X.
2. ROH calling with PLINK 1.9 `--homozyg`.
3. Rare variants (AF < 0.01) inside each person's ROH.
4. Annotation with VEP and CADD v1.7.
5. One row per person per gene (`step6_gene_table.py`).
6. Benchmark: real ClinVar pathogenic variants inserted into controls, matched benign decoys, gradient-boosted ranker (Model A variant-only, Model B variant + ROH).

## Main results (simulated benchmark, Top-1 %)

| Method | Matched CADD +/-3 | Matched CADD +/-1 |
|---|---|---|
| Random | 1 | 1 |
| CADD only | 10 | 7 |
| Rule (homozygous x CADD) | 45 | 53 |
| **Model A** (variant-only), person split / unseen genes | **55 / 50** | **63 / 59** |
| Model B (variant + ROH), person split / unseen genes | 53 / 50 | 61 / 59 |
| Model A without CADD | 36 | 54 |

- Top-5 is about 98-99% for Models A and B.
- ROH features added no measurable gain (change in Top-1 -1.4 to +0.3 points, paired Wilcoxon p 0.18-0.61).
- The first, unmatched benchmark gave 98% Top-1 but was biased (94% of inserted variants had CADD >= 20 vs 1% of background); it was rebuilt with matched decoys.

![Final benchmark](figures/f3.png)
![Unseen genes](figures/f4.png)

Full draft paper: [docs/Research_paper_draft_full.pdf](docs/Research_paper_draft_full.pdf)

## Layout
- `scripts/` pipeline and benchmark code (`step4_*`, `step6_*`, `step7_*`)
- `results/` small result tables and sample lists
- `figures/` figures used in the paper
- `docs/` paper draft, results report, validity note

Large data (VCFs, CADD files, step6 table) are not in this repository; see `results/download_links_chr1-22.txt`.

## Status
Draft. Validation on real solved cases and comparison with another tool are planned. Authors: Amina, Ragad, Khulud, Dr. Maryam Eissa, Dr. Nouf.

## Order to run
`step1_download.sh` -> `step3_roh_plink.sh` -> `step4_rare_in_roh.py` -> (step 5: VEP and CADD run on their web tools, no script; input VCFs not included) -> `step6_map_to_genes.py`, `step6_gene_table.py` -> `make_clinvar_*.py` -> `step7_*.py`, `step7_validity5.py`, `vtable5.py`, `control_*.py`, `check_reliability.py`. The final benchmark is `step7_benign.py` and `step7_benign_tight.py`.

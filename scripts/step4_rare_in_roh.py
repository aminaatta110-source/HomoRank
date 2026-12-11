"""
Step 4: rare variants inside ROH.

Run from C:\\ROH_Project:   python step4_rare_in_roh.py
(needs numpy:  pip install numpy)

Inputs (already made by the earlier steps, all in 02_plink):
  EUR_chrN.bed/.bim/.fam   all biallelic SNPs, 633 European people, chromosomes 1-22
  EUR_chrN.hom             PLINK ROH blocks for chromosomes 1-22
  EUR_chrX_F.bed/.bim/.fam and EUR_chrX.hom        X chromosome, 328 females
  optional: EUR_chrY_rare.vcf and EUR_chrX_male_rare.vcf  (males, no ROH)

Rule: a variant is rare if the alternative allele frequency among the same
people is < 0.01 (and at least one copy is present). A variant is kept for a
person if the person carries it AND it lies inside one of that person's ROH.

Outputs (in 03_results):
  step4_rare_in_roh.csv            one row per person x variant
  step4_rare_males_no_roh.csv      X (males) and Y variants, no ROH rule
"""
import csv
import os
import sys
import time

import numpy as np

BASE = sys.argv[1] if len(sys.argv) > 1 else "."
PLINK = os.path.join(BASE, "02_plink")
OUT = os.path.join(BASE, "03_results")
POP = "EUR"
AF_MAX = 0.01
CHUNK = 40000  # variants per chunk

os.makedirs(OUT, exist_ok=True)

# bed code -> number of copies of allele A1 (-1 = missing)
LUT = np.zeros((256, 4), dtype=np.int8)
for b in range(256):
    for k in range(4):
        code = (b >> (2 * k)) & 3
        LUT[b, k] = {0: 2, 1: -1, 2: 1, 3: 0}[code]


def read_fam(path):
    return [line.split()[1] for line in open(path) if line.strip()]


def read_bim(path):
    chrom, pos, ids, a1 = [], [], [], []
    for line in open(path):
        p = line.split()
        if len(p) < 6:
            continue
        chrom.append(p[0])
        ids.append(p[1])
        pos.append(int(p[3]))
        a1.append(p[4])
    return np.array(chrom), np.array(pos, dtype=np.int64), ids, np.array(a1)


def read_hom(path):
    """person -> merged, sorted list of (start, end)"""
    blocks = {}
    if not os.path.exists(path):
        return blocks
    with open(path) as fh:
        header = fh.readline().split()
        ix = {h: i for i, h in enumerate(header)}
        for line in fh:
            p = line.split()
            if not p:
                continue
            blocks.setdefault(p[ix["IID"]], []).append((int(p[ix["POS1"]]), int(p[ix["POS2"]])))
    merged = {}
    for iid, lst in blocks.items():
        lst.sort()
        out = [list(lst[0])]
        for s, e in lst[1:]:
            if s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[iid] = (np.array([x[0] for x in out], dtype=np.int64),
                       np.array([x[1] for x in out], dtype=np.int64))
    return merged


def process(prefix, hom_path, label, writer, only_chrom=None):
    """Scan one PLINK file set; write rare variants that sit inside a carrier's ROH."""
    t0 = time.time()
    iids = read_fam(prefix + ".fam")
    n = len(iids)
    chrom, pos, ids, a1 = read_bim(prefix + ".bim")
    nvar = len(ids)
    nbytes = (n + 3) // 4
    # which allele is ALT: ID is chrom:pos:REF:ALT
    ref = np.array([i.split(":")[-2] for i in ids])
    alt = np.array([i.split(":")[-1] for i in ids])
    a1_is_alt = a1 == alt
    mm = np.memmap(prefix + ".bed", dtype=np.uint8, mode="r", offset=3, shape=(nvar, nbytes))
    roh = read_hom(hom_path)
    # per-person interval arrays aligned to fam order
    iv = [roh.get(i) for i in iids]
    n_rare = 0
    n_rows = 0
    n_hom = 0
    for lo in range(0, nvar, CHUNK):
        hi = min(lo + CHUNK, nvar)
        d = LUT[mm[lo:hi]].reshape(hi - lo, nbytes * 4)[:, :n]
        miss = d < 0
        altc = np.where(a1_is_alt[lo:hi, None], d, 2 - d)
        altc = np.where(miss, 0, altc).astype(np.int8)
        nonmiss = n - miss.sum(axis=1)
        ac = altc.sum(axis=1, dtype=np.int64)
        af = np.divide(ac, 2.0 * np.maximum(nonmiss, 1))
        rare = (ac >= 1) & (af < AF_MAX)
        if only_chrom is not None:
            rare &= np.isin(chrom[lo:hi], list(only_chrom))
        ridx = np.nonzero(rare)[0]
        if ridx.size == 0:
            continue
        n_rare += ridx.size
        sub = altc[ridx]                      # rare variants x people
        rows, cols = np.nonzero(sub > 0)      # carriers
        order = np.argsort(cols, kind="stable")
        rows, cols = rows[order], cols[order]
        bounds = np.searchsorted(cols, np.arange(n + 1))
        for p in range(n):
            if iv[p] is None:
                continue
            a, b = bounds[p], bounds[p + 1]
            if a == b:
                continue
            r = rows[a:b]
            vpos = pos[lo:hi][ridx][r]
            starts, ends = iv[p]
            k = np.searchsorted(starts, vpos, side="right") - 1
            ok = (k >= 0) & (vpos <= ends[np.maximum(k, 0)])
            for rr, kk in zip(r[ok], k[ok]):
                g = lo + ridx[rr]
                gt = int(sub[rr, p])
                writer.writerow([iids[p], label, int(pos[g]), ref[g], alt[g], gt,
                                 round(float(af[ridx[rr]]), 5), int(ac[ridx[rr]]),
                                 int(starts[kk]), int(ends[kk]),
                                 round((int(ends[kk]) - int(starts[kk])) / 1000.0, 1)])
                n_rows += 1
                n_hom += gt == 2
    print(f"  {label}: {nvar} variants, {n_rare} rare, {n_rows} person-variants in ROH "
          f"({n_hom} homozygous), {time.time() - t0:.0f}s", flush=True)
    return n_rows


def parse_vcf_males(path, label, writer, chroms=None):
    """Y / X (males): rare variants carried by males; no ROH rule."""
    if not os.path.exists(path):
        print(f"  {label}: file not found, skipped ({path})")
        return 0
    n_rows = 0
    n_var = 0
    with open(path) as fh:
        samples = None
        for line in fh:
            if line.startswith("##"):
                continue
            p = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = p[9:]
                continue
            if chroms is not None and p[0] not in chroms:
                continue
            n_var += 1
            gts = p[9:]
            alts = []
            for g in gts:
                g = g.split(":")[0].replace("|", "/")
                alts.append(sum(1 for a in g.split("/") if a == "1"))
            an = sum(len(g.split(":")[0].replace("|", "/").split("/")) for g in gts if g[0] != ".")
            ac = sum(alts)
            if ac < 1 or an == 0:
                continue
            af = ac / an
            if af >= AF_MAX:
                continue
            for s, a in zip(samples, alts):
                if a > 0:
                    writer.writerow([s, label, int(p[1]), p[3], p[4], a, round(af, 5), ac, "", "", ""])
                    n_rows += 1
    print(f"  {label}: {n_var} variants read, {n_rows} person-variants (rare, no ROH rule)")
    return n_rows


HEAD = ["IID", "CHR", "POS", "REF", "ALT", "ALT_COPIES", "AF", "AC", "ROH_START", "ROH_END", "ROH_KB"]

if __name__ == "__main__":
    print("Step 4: rare variants inside ROH")
    total = 0
    with open(os.path.join(OUT, "step4_rare_in_roh.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(HEAD)
        for c in range(1, 23):
            pre = os.path.join(PLINK, f"{POP}_chr{c}")
            if not os.path.exists(pre + ".bed"):
                print(f"  chr{c}: PLINK files not found, skipped")
                continue
            total += process(pre, os.path.join(PLINK, f"{POP}_chr{c}.hom"), f"chr{c}", w)
        prex = os.path.join(PLINK, f"{POP}_chrX_F")
        if os.path.exists(prex + ".bed"):
            total += process(prex, os.path.join(PLINK, f"{POP}_chrX.hom"), "chrX", w, only_chrom=("X", "chrX", "23"))
    print(f"autosomes + X females: {total} rows")
    with open(os.path.join(OUT, "step4_rare_males_no_roh.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(HEAD)
        parse_vcf_males(os.path.join(PLINK, f"{POP}_chrX_male_rare.vcf"), "chrX_male", w, chroms=("X", "chrX", "23"))
        parse_vcf_males(os.path.join(PLINK, f"{POP}_chrY_rare.vcf"), "chrY", w)
    print("Done. Files are in 03_results.")

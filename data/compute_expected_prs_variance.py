#!/usr/bin/env python3
"""
Project 4: data-derived, ancestry-specific properties of PGS001403 in 1000 Genomes.

For each superpopulation computes:
  - expected PRS variance under Hardy-Weinberg and linkage equilibrium:
        V_exp = sum_j 2 p_j (1 - p_j) w_j^2
    (allele-frequency component only; ignores LD between scored variants)
  - empirical PRS variance (variance of the realised score across individuals)
  - ratio empirical / expected: departures from 1 reflect correlation (LD)
    among the scored variants within that population.

Also re-computes each individual's score directly from the VCF and checks it
against plink2's output (independent validation of the allele matching).
"""
import csv, gzip, sys
import numpy as np

SCORE = "pgs001403_autosomal_clean.tsv"          # rsID chr pos effect other weight (no header)
VCF   = "extracted/all_chr_prs_variants.vcf.gz"
PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
SSCORE = "prs_results/eBMD_PGS001403.sscore"
OUT   = "prs_results/prs_variance_by_superpop.csv"

# --- score table keyed by (chr, pos) ---
score = {}
with open(SCORE) as f:
    for line in f:
        rs, chrom, pos, eff, oth, w = line.rstrip("\n").split("\t")
        score.setdefault((chrom, pos), []).append([eff, oth, float(w), False])

panel = {}
with open(PANEL) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        panel[r["sample"]] = r["super_pop"]

G, W, PL = [], [], []  # per-variant dosage-of-effect-allele vectors, weights, plink2-matchable flag
samples = None
used = 0
with gzip.open(VCF, "rt") as f:
    for line in f:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            continue
        x = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt = x[0], x[1], x[3], x[4]
        if (chrom, pos) not in score:
            continue
        alleles = [ref] + alt.split(",")           # index 0 = REF, 1.. = ALT alleles
        for rec in score[(chrom, pos)]:
            eff, oth, w, done = rec
            if done or eff not in alleles or oth not in alleles or eff == oth:
                continue
            k = alleles.index(eff)                  # allele code of the effect allele
            # dosage of the effect allele (handles multiallelic sites, as plink2 does)
            dose_eff = np.array([(g[0] == str(k)) + (g[2] == str(k)) for g in x[9:]], dtype=np.int8)
            G.append(dose_eff); W.append(w); PL.append(oth == ref and eff == alleles[1]); rec[3] = True; used += 1
            break

G = np.array(G, dtype=np.float64)     # variants x samples
W = np.array(W)
PL = np.array(PL, dtype=bool)
print(f"matched variants (orientation-aware): {used}; plink2-matchable subset: {PL.sum()}", file=sys.stderr)

# plink2 reference scores
pl = {}
with open(SSCORE) as f:
    hdr = f.readline().lstrip("#").split()
    for line in f:
        d = dict(zip(hdr, line.split()))
        pl[d["IID"]] = float(d["SCORE1_AVG"]) * float(d["ALLELE_CT"])
pl_vec = np.array([pl[s] for s in samples])

# validation: the plink2-matchable subset must reproduce plink2's score
sub_sum = W[PL] @ G[PL]
print(f"VALIDATION (plink2-matchable subset, n={PL.sum()}): r={np.corrcoef(sub_sum, pl_vec)[0,1]:.8f}, "
      f"max|diff|={np.max(np.abs(sub_sum - pl_vec)):.2e}", file=sys.stderr)

pops = np.array([panel[s] for s in samples])

def summarise(mask, out):
    Gm, Wm = G[mask], W[mask]
    prs = Wm @ Gm
    rows = []
    for sp in ["EUR", "SAS", "EAS", "AMR", "AFR"]:
        idx = pops == sp
        p = Gm[:, idx].mean(axis=1) / 2.0
        v_exp = np.sum(2 * p * (1 - p) * Wm**2)
        v_emp = np.var(prs[idx], ddof=1)
        rows.append([sp, int(idx.sum()), int(mask.sum()), v_exp, v_emp])
    eur = rows[0]
    with open(out, "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["super_pop", "n", "n_variants", "expected_var_HWE_LE", "empirical_var",
                     "empirical_over_expected", "expected_var_rel_EUR", "empirical_var_rel_EUR"])
        for r in rows:
            wr.writerow([r[0], r[1], r[2], f"{r[3]:.6e}", f"{r[4]:.6e}", f"{r[4]/r[3]:.3f}",
                         f"{r[3]/eur[3]:.3f}", f"{r[4]/eur[4]:.3f}"])
    print(open(out).read())

# primary: same 7,691-variant set as the official plink2 PRS
summarise(PL, OUT)
# sensitivity: orientation-aware set (also recovers variants whose effect allele is REF)
summarise(np.ones(len(W), dtype=bool), OUT.replace(".csv", "_orientation_aware.csv"))

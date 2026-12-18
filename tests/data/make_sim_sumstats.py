#!/usr/bin/env python3
"""
Simulate GWAS-SSF summary statistics with known SNP-heritability and genetic correlation, using the LD of a
PLINK reference panel, for the LDSC (and later rg / Popcorn) tests.

Model (per chromosome, standardised genotypes X, n panel samples, M SNPs):
    b_t ~ N(0, h2_t / M) per SNP, corr(b_1, b_2) = rg
    z_t,j = sqrt(N_t) * sum_{k within --window of j} r_jk b_t,k  +  (X' g_t / sqrt(n))_j,   g_t ~ N(0, I_n)
so E[z_j^2] = N h2 l_j / M + 1 with l_j the windowed panel LD score: what LDSC estimates. The signal is banded
to the window because a 500-sample panel has spurious r ~ 1/sqrt(n) everywhere, which a full X'X would add up
across the whole chromosome and push into the LDSC intercept. Independent noise = no sample
overlap (rg intercept ~ 0). The SNP filters match LDSC_PANEL_PLINK: biallelic A/C/G/T SNVs, MAF >= --maf, unique
positions. N is chosen so the mean chi-square is about --target-mean-chi2 unless --n is given.

Run once, from the repo root (about a minute, progress is logged):
    TD=https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data/releases/download
    mkdir -p /tmp/panel && for e in bed bim fam; do
        curl -sL -o /tmp/panel/core_1kg_hg38_panel.$e $TD/core-1kg-hg38-panel-geno-v1/core_1kg_hg38_panel.$e; done
    python tests/data/make_sim_sumstats.py --bfile /tmp/panel/core_1kg_hg38_panel --chromosomes 19,22 \
        --out tests/data/sim_ldsc
Writes <out>.trait1.tsv.gz, <out>.trait2.tsv.gz (GWAS-SSF, hg38) and <out>.truth.json.
"""
import argparse
import gzip
import json
import time

import numpy as np
import pandas as pd
from scipy import stats



def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def read_bed_snps(bed_path, n, idx):
    """A1 dosages (n x len(idx)) for SNP rows idx of a SNP-major .bed; missing -> NaN."""
    bpr = (n + 3) // 4
    lut = np.array([2.0, np.nan, 1.0, 0.0])           # 00 hom A1, 01 missing, 10 het, 11 hom A2
    out = np.empty((n, len(idx)), dtype=np.float64)
    with open(bed_path, 'rb') as fh:
        if fh.read(3) != b'\x6c\x1b\x01':
            raise SystemExit('not a SNP-major PLINK .bed')
        for k, j in enumerate(idx):
            fh.seek(3 + int(j) * bpr)
            raw = np.frombuffer(fh.read(bpr), dtype=np.uint8)
            codes = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=1).ravel()[:n]
            out[:, k] = lut[codes]
    return out


def standardise(g):
    mu = np.nanmean(g, axis=0)
    g = np.where(np.isnan(g), mu, g)
    sd = g.std(axis=0)
    return (g - mu) / sd, mu / 2


def banded_r_times(x, pos, b, window, chunk=500):
    """R_band @ b, with R = X'X/n restricted to pairs within `window` bp. b is (M, k)."""
    n, m = x.shape
    out = np.zeros((m, b.shape[1]))
    for s in range(0, m, chunk):
        e = min(s + chunk, m)
        lo = np.searchsorted(pos, pos[s] - window, 'left')
        hi = np.searchsorted(pos, pos[e - 1] + window, 'right')
        r = x[:, s:e].T @ x[:, lo:hi] / n                       # (chunk, window SNPs)
        d = np.abs(pos[s:e, None] - pos[None, lo:hi]) <= window
        out[s:e] = (r * d) @ b[lo:hi]
    return out


def mean_ld_score(x_by_chr, pos_by_chr, n, window=1_000_000, n_probe=300, rng=None):
    vals = []
    for c, x in x_by_chr.items():
        pos = pos_by_chr[c]
        for j in rng.choice(x.shape[1], size=min(n_probe, x.shape[1]), replace=False):
            w = np.abs(pos - pos[j]) <= window
            r = x[:, w].T @ x[:, j] / n
            vals.append(np.sum(r ** 2))
    return float(np.mean(vals))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--bfile', required=True)
    p.add_argument('--chromosomes', default='19,22')
    p.add_argument('--out', required=True)
    p.add_argument('--h2', default='0.3,0.2')
    p.add_argument('--rg', type=float, default=0.5)
    p.add_argument('--maf', type=float, default=0.05)
    p.add_argument('--window', type=int, default=1_000_000, help='LD window in bp (match ldsc_ld_wind_kb)')
    p.add_argument('--n', type=int, default=None)
    p.add_argument('--target-mean-chi2', type=float, default=2.5)
    p.add_argument('--seed', type=int, default=20261218)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed)
    h2 = [float(v) for v in a.h2.split(',')]
    chroms = [c.strip() for c in a.chromosomes.split(',')]

    bim = pd.read_table(a.bfile + '.bim', header=None, sep=r'\s+', dtype={0: str},
                        names=['chr', 'id', 'cm', 'pos', 'a1', 'a2'])
    n = sum(1 for _ in open(a.bfile + '.fam'))
    bim['row'] = np.arange(len(bim))
    bim['chr'] = bim['chr'].str.replace('^chr', '', regex=True)
    keep = (bim['chr'].isin(chroms) & bim['a1'].str.fullmatch('[ACGT]') & bim['a2'].str.fullmatch('[ACGT]')
            & ~bim.duplicated(['chr', 'pos'], keep=False))
    bim = bim[keep]
    log(f'{n} samples; {len(bim):,} biallelic SNVs with unique positions on chromosomes {chroms}')

    x_by_chr, pos_by_chr, snps = {}, {}, []
    for c in chroms:
        sub = bim[bim['chr'] == c]
        if sub.empty:
            log(f'  chr{c}: no SNPs, skipped')
            continue
        g = read_bed_snps(a.bfile + '.bed', n, sub['row'].to_numpy())
        af = np.nanmean(g, axis=0) / 2
        ok = (np.minimum(af, 1 - af) >= a.maf) & (np.nanstd(g, axis=0) > 0)
        x, freq = standardise(g[:, ok])
        sub = sub[ok].assign(eaf=freq)
        x_by_chr[c], pos_by_chr[c] = x, sub['pos'].to_numpy()
        snps.append(sub)
        log(f'  chr{c}: {x.shape[1]:,} SNPs with MAF >= {a.maf}')
    snps = pd.concat(snps)
    m = len(snps)

    mean_l = mean_ld_score(x_by_chr, pos_by_chr, n, window=a.window, rng=rng)
    n_gwas = a.n or int(np.ceil((a.target_mean_chi2 - 1) * m / (max(h2) * mean_l)))
    log(f'M = {m:,}, mean LD score ~ {mean_l:.1f}, GWAS N = {n_gwas:,}')

    cov = np.array([[h2[0], a.rg * np.sqrt(h2[0] * h2[1])], [a.rg * np.sqrt(h2[0] * h2[1]), h2[1]]]) / m
    z = {1: [], 2: []}
    for c, x in x_by_chr.items():
        b = rng.multivariate_normal([0, 0], cov, size=x.shape[1])
        rb = banded_r_times(x, pos_by_chr[c], b, a.window)
        for t in (1, 2):
            signal = np.sqrt(n_gwas) * rb[:, t - 1]
            noise = x.T @ rng.standard_normal(n) / np.sqrt(n)
            z[t].append(signal + noise)

    truth = {'h2': h2, 'rg': a.rg, 'n': n_gwas, 'm': m, 'mean_ld_score_raw': mean_l, 'seed': a.seed,
             'chromosomes': list(x_by_chr), 'panel_samples': n, 'maf': a.maf, 'window_bp': a.window}
    for t in (1, 2):
        zt = np.concatenate(z[t])
        se = 1 / np.sqrt(n_gwas)
        df = pd.DataFrame({
            'chromosome': snps['chr'].to_numpy(), 'base_pair_location': snps['pos'].to_numpy(),
            'effect_allele': snps['a1'].to_numpy(), 'other_allele': snps['a2'].to_numpy(),
            'beta': zt * se, 'standard_error': se, 'effect_allele_frequency': snps['eaf'].round(4).to_numpy(),
            'p_value': 2 * stats.norm.sf(np.abs(zt)), 'variant_id': snps['id'].to_numpy(), 'n': n_gwas})
        path = f'{a.out}.trait{t}.tsv.gz'
        with gzip.open(path, 'wt') as fh:
            df.to_csv(fh, sep='\t', index=False, float_format='%.6g')
        truth[f'trait{t}_mean_chi2'] = float(np.mean(zt ** 2))
        log(f'trait{t}: mean chi2 {truth[f"trait{t}_mean_chi2"]:.3f} -> {path}')
    json.dump(truth, open(f'{a.out}.truth.json', 'w'), indent=2)
    log(f'wrote {a.out}.truth.json')


if __name__ == '__main__':
    main()

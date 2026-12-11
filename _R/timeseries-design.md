# Design: allele-frequency trajectories under covariate-driven selection

Status: draft, 2026-12-11, for the owner's approval. Nothing here has
been fitted to allele frequencies. Changes after approval go at the end,
with dates and reasons.

Prompt (owner, 2026-12-11): a Bayesian model in Stan in which Ne follows
census size and each SNP has a constant selection coefficient per unit
of a covariate, so allele frequencies follow the covariate through time.
Checks behind the choices below: `_data/cumulative-covariate-check.txt`
(`_R/cumulative-covariate-check.R`) and `_data/pool-excess.txt`.

## 1. Model

Notation: generation g = 1 (1977 a), 2, ...; pool j sampled at
generation g_j from 2n_j haplotypes (n_j males); SNP k; x_g the covariate
in generation g, centered on its mean over all generations with data;
p_k(g) the SNP's allele frequency in the adults of generation g.

1. Selection: logit p_k(g) = logit p_k(g − 1) + s_k x_g + drift.
   (Weak additive selection; s_k is per generation per unit of x.)
2. Summed over generations: logit p_k(g) = a_k + s_k C_g + b_k (g − ḡ),
   with C_g = x_1 + ... + x_g. a_k is the SNP's logit frequency at the
   series midpoint ḡ; b_k (g − ḡ) is a per-SNP linear trend.
3. The trend term is required. Uncentered, C_g correlates 0.994 with
   generation; centered, still −0.73 at the 17 SN pools. Without b_k,
   s_k would absorb constant directional selection and any time trend
   from archive damage (pool excess rises with sample year, ρ 0.65).
   Equivalent reading: b_k frees the covariate value at which the allele
   is neutral, so the centering choice doesn't matter.
4. Drift: given the trajectory, frequencies at generations g_i ≤ g_j
   covary by p(1 − p)(g_i − g_0)/(2 Ne) on the frequency scale. Ne is
   one constant, not proportional to census: divergence between SN pools
   grows by 1.17e-5 per generation apart (Ne ≈ 43,000; census ~1e13), so
   a census-proportional Ne needs a ratio of ~3e-9 estimated from the
   same data, and the ABC couldn't separate census-tracking from constant
   Ne. Drift over 1992-2015 (~5e-4) is 5-200x smaller than one pool's
   excess noise, so the choice barely matters; sensitivity in section 5.
5. Pool and read sampling: reads ~ Binomial(depth, π_jk); π_jk around
   p_k(g_j) with variance p(1 − p)[1/(2n_j) + e_j]. e_j is pool j's
   excess noise (archive damage, unequal DNA contributions), estimated
   genome-wide; it matches the BayPass Ω diagonal (ρ 0.998) and absorbs
   a wrong pool size (as MyKS-19-B's).

## 2. Fitting

- Stage 1 (genome-wide, Stan): e_j for every pool and Ne, on a thinned
  subsample (~20,000 SNPs), with s_k = 0 (the null model).
- Stage 2 (per SNP, Stan): a_k, b_k, s_k with e_j and Ne fixed at their
  stage-1 posterior medians. Priors: a_k ~ N(logit of the mean
  frequency, 1.5); b_k ~ N(0, 0.05); s_k ~ N(0, 0.05).
- SNPs: the mp075 BayPass sets (3 thinned subsamples), minor-allele
  frequency >= 0.05 pooled over pools, median relative read depth >= 0.5
  (as for BayPass since 2026-12-01).

## 3. Null and calls

- Statistic: posterior mean of s_k / posterior SD (z_s).
- Null: data simulated from the stage-1 fit with s = 0 (each SNP's
  fitted a_k and b_k, observed depths), at least 10 times as many null
  SNPs as tested SNPs, so empirical p-values aren't limited by the null's
  size as the PODs were.
- Report z_s and whether a SNP is beyond the null; q-values only if the
  null is large enough for them (the owner's 2026-12-03 rule for BFs).

## 4. Covariates and pools

- Abundance: log(1 + N) from the SN trap. No KS or H trap counts exist
  (owner, 2026-12-11), so lake-wide abundance can't be built from
  several traps. Extended through 2026 when the new data arrive.
- Timing: larval (C through g) and mating (C through g − 1) correlate
  0.995 at the 17 SN pools and 0.985 with the 5 non-SN pools, so they
  can't be told apart; one model, larval timing.
- Water temperature (complete for 1977-2015, gaps filled from air
  temperature in the source data): its own scan.
- δ13C: missing in 13 of 78 generations, mostly crashes; any imputation
  enters C_g directly. Excluded unless the owner decides otherwise.
- Pools: the 17 SN pools; with and without the 5 non-SN pools (after
  their QC, contamination, and pool-size checks); 2016-2026 pools when
  sequenced.

## 5. Before real data: simulation recovery study

Data simulated from the model with the real sampling generations,
depths, pool sizes, and stage-1-style e_j (SN pools: from
`_data/pool-excess.txt`; non-SN pools: drawn from the SN pools' e_j,
since theirs aren't estimated yet). Settings:

- s = 0, 0.0025, 0.005, 0.01, 0.02 (C_g detrended has SD 13.1, so
  s = 0.01 moves logit frequency by ~0.13 per SD of C_g);
- 17 vs. 22 pools;
- true Ne 4,300, 43,000, 430,000 with the model's Ne fixed at 43,000.

Outputs: bias and coverage of s, power at the null-based cutoff, and
false-positive rate at s = 0. The model is used on real data only if the
false-positive rate is near nominal; the power results say which s are
detectable.

## 6. Questions for the owner

1. The model sums the covariate over all past generations with equal
   weight, which is what constant s with persistent frequency changes
   implies. On 2026-12-09 the 6-generation windows were dropped as "too
   long without weighting". Is the unweighted cumulative sum acceptable
   here, since it follows from the model rather than being a window
   choice?
2. Priors in section 2: acceptable?
3. δ13C excluded (section 4)?

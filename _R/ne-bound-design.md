# Design: how small did effective size get during the crashes?

Status: written 2026-12-17 before running; the owner asked for the
analysis (an estimate with an interval, not a yes/no test) the same day.

Question: what is the smallest harmonic-mean effective size (Ne) during
the crash generations that is compatible with the allele-frequency
divergence between the 17 SN pools?

## 1. Model

Pairwise divergence Δ_jk between pools j and k (moment estimate from
reads, pool and read sampling removed; as `_R/ne-model-check.R` and
`_R/pool-excess.R`), fit by non-negative least squares to

  Δ_jk = e_j + e_k + b × (normal generations between j and k)
                   + d × (crash generations between j and k)

- e_j: pool j's excess noise (archive damage, unequal contributions).
- Generations between j and k: the parent generations u = t_j, ...,
  t_k − 1 between the earlier pool (t_j) and the later (t_k), as in
  `_R/ne-model-check.R`.
- Crash generation: summed SN + KS count < 1,000
  (`_data/tany-abundances-snks.csv`; owner's abundance, 2026-12-16).
  Peak counts are 1e5–3e6, so this marks drops of at least 2-3 orders of
  magnitude. In 1992-2015: 1997 b, 1998 a, 2003 a to 2005 b, 2011 a to
  2012 b (12 generations), spanned by pool pairs across 1997 b-1999 a,
  2002 b-2007 a, and 2010 a-2013 a.
- Drift per generation is 1 / (2 Ne) on this scale, so
  Ne_normal = 1 / (2 b) and Ne_crash = 1 / (2 d), the harmonic mean over
  crash generations.

The quantity reported: the lower bound of Ne_crash, 1 / (2 d_97.5), where
d_97.5 is the 97.5th percentile of d over the bootstrap (one-sided 97.5%
bound). If d's estimate is 0, the point estimate of Ne_crash is
unbounded and only the bound is reported.

## 2. Uncertainty

Block bootstrap: SNPs grouped into 1-Mb blocks within contigs; 1,000
resamples of blocks with replacement; Δ recomputed from the resampled
blocks' sums (numerator and denominator per pair) and the model refitted.
Blocks keep linked SNPs together.

## 3. Data

17 SN pools (`time-pools.txt`), mp050 BayPass inputs (3 subsamples
stacked; the most SNPs), with SNP positions from the inputs' `snpdet`
files. Pool sizes from the inputs' `poolsize`.

## 4. Sensitivity (reported, not chosen among)

- Crash threshold: SN + KS < 100; SN alone < 100
  (`_data/tany-abundances.csv`, the series of the BayPass runs).
- mp075 inputs.
- The constant-Ne model alone (d dropped), for Ne_normal.

## 5. Caveats

- Drift here is ~3-5e-4 in total against per-pool excess of 0.002-0.13
  (`_data/pool-excess.txt`), so the data constrain Ne_crash only weakly;
  the bound is the result, not the point estimate.
- The model assumes drift accumulates through the crash generations
  only; selection, migration from other lakes, or larvae persisting in
  the sediment would all appear as a larger Ne_crash.
- 136 pairs from 17 pools are not independent; the bootstrap over
  genome blocks handles linkage among SNPs, not the shared pools.

Outputs: `_R/ne-bound.R` → `_data/ne-bound.txt`.

## Changes

- 2026-12-17, after the first results (drift attributed almost entirely
  to crash generations, b = 0): added a placebo check, the crash term
  given to 2,000 random sets of the same number of generations, to ask
  whether the fit needs the real crash timing. Added because that
  pattern became the claim; the bound itself is unchanged.

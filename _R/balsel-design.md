# Design: do abundance-tracking SNPs sit in old, balanced polymorphisms?

Status: approved by the owner 2026-12-17 (spatial pools primary); run
the same day, not supported (`_data/balsel-test.txt`, `TODO.md`). Written before any
BayPass result was compared with diversity. Changes after approval are to
be listed at the end with dates and reasons.

Question: are the SNPs whose frequencies track larval abundance
(`logN_larval1`) in regions with signatures of long-term balancing
selection (raised nucleotide diversity, positive Tajima's D) more often
than SNPs like them that don't track abundance?

Idea (owner, 2026-12-17): intermittent crashes select on some loci and
balancing selection keeps those polymorphisms. Model for the test:
Bergland et al. 2014, PLoS Genet. 10:e1004775 (seasonally cycling SNPs
in *Drosophila* are enriched for old, intermediate-frequency
polymorphisms).

## 1. What the test can and can't show

- Diversity signatures of balancing selection build over ~4Ne
  generations. Ne here is in the millions (`_data/ne-model-check.txt`),
  far longer than Mývatn's ~4,600 generations or the 40-year crash
  record. A positive result means abundance-tracking loci tend to be old,
  maintained polymorphisms in the species, not that Mývatn's crashes
  maintain them.
- It can't name the mechanism (dominance reversal, storage effect,
  other balancing selection) or show that fluctuating selection with
  abundance is what maintains a polymorphism.
- Power is unknown and there is no positive control; a null result is not
  evidence against.

## 2. Data

- SNP evidence: median BF (dB) over 10 runs, ties broken by z, from
  `_data/baypass-bf.rds` (`logN` = `logN_larval1`, `logN_lag1` =
  `logN_adult1`) and `_data/baypass-bf-env.rds` (`cohort`); SNPs with
  median relative depth < 0.5 dropped (`_data/baypass-snp-depth.rds`).
  Ranks are used, not `p_emp`, so that `cohort` (no POD) is treated the
  same way; no claim rests on a BF being beyond a null.
- SNP covariates for matching: mean allele frequency over pools with
  data and number of pools with data (from the BayPass inputs,
  `tany_dir("baypass-inputs")`), median relative depth.
- Diversity at the primary scale: a 1-kb window centred on each SNP
  (± 500 bp; owner, 2026-12-17), computed locally from each pool's
  partially masked SNAPE counts (`tany_dir("snape", "<pool>_snape.tar")`;
  masked sites dropped) with the estimators of `_R/contig18-finescale.R`
  and `_bash/bin/abc-stats.R` (minimum minor-allele count 2, depth ≤ 255,
  the pool's two most common bases): θ_π per site, and θ_π / θ_W − 1
  (the sign of Tajima's D). The SNP at the centre is left out of its own
  window, so its frequency doesn't enter the statistic. Windows need ≥ 500
  unmasked sites in a pool to count for that pool; per window, the median
  over pools.
  - Primary: the 18 spatial pools of 2019. They are different samples
    and reads from the time series, so mapping or depth artifacts that
    inflate a SNP's BF don't also inflate its diversity estimate.
  - Secondary: the 17 SN pools.
- Why 1 kb (owner, 2026-12-17): the stretch of raised diversity around a
  long-term balanced site scales roughly as 1 / (4 Ne r); with Ne in the
  millions and r ~1e-8 per bp per generation (unknown here; *Drosophila*
  order), that is tens to hundreds of bp, so 10-kb windows dilute it. At
  CONTIG18, π ranked at the 81st percentile in its 10-kb window but 9th
  of 95 in 1-kb windows (`_data/contig18-diversity.txt`,
  `_data/contig18-finescale.txt`). Smaller windows hold too few SNPs
  (~10 per kb at ~1% diversity) for stable pool-seq estimates.
- Second scale, reported, not used for support: npstat 10-kb windows
  (`tany_dir("npstat")`), π and Tajima's D per pool, windows with ≥ 5,000
  unmasked sites; per window, the median over pools of each pool's
  genome-wide percentile (as `_R/contig18-diversity.R`).

## 3. Test

- Top SNPs: the 1,000 SNPs with the highest median BF (ties by z) for the
  covariate (~0.1%). Sensitivity: 5,000.
- Lead SNPs: top SNPs taken in rank order, each kept only if no
  higher-ranked kept SNP is within 1 kb, so lead windows don't overlap
  and clustered top SNPs count once.
- Matched controls: for each lead SNP, a SNP drawn at random from those
  more than 1 kb from any top SNP, in the same bin of
  - mean allele frequency (minor-allele frequency, 0.05-wide bins:
    intermediate-frequency SNPs have more room for frequency change, so
    higher BFs, and also higher diversity),
  - median relative depth (deciles: duplicated or mis-mapped regions
    inflate both BFs and diversity),
  - number of pools with data (16 or 17 vs. 13-15).
  SNP density and π are not matched on: they are what is tested.
- Primary statistic, one-sided (balancing selection predicts higher):
  median window θ_π of the lead SNPs minus the median over control draws
  of the controls' median window θ_π.
- Null: 1,000 independent draws of the matched controls. p = (1 + #
  draws whose median θ_π is ≥ the lead SNPs') / (1 + 1,000).
- Secondary statistics, reported, not used for support: θ_π / θ_W − 1 at
  1 kb (noisy with ~10 SNPs per window; its sign depends on which sites
  count as segregating, `_data/abc-npstat-check.txt`), and the 10-kb
  npstat percentiles of π and Tajima's D.
- Covariates and settings:
  - `logN_larval1`, mp075: primary.
  - `logN_adult1`, mp075, and `cohort`, mp075 (the seasonal analogue of
    Bergland et al.): reported for comparison.
  - `logN_larval1` and `logN_adult1` in mp050 and mp100: sensitivity.
- Artifact check, reported with the result: the same test leaving out
  lead and control SNPs with median relative depth > 1.5 (possible
  collapsed duplicates) and those in the known artifact regions (CONTIG18
  locus, CONTIG45 tandem repeat).

## 4. What counts as support

Fixed before running. One primary test: θ_π in 1-kb windows, spatial
pools, `logN_larval1`, mp075, at p ≤ 0.05.

- Support: θ_π higher for the lead SNPs' windows than for matched
  controls at p ≤ 0.05, and the difference in the same direction with
  the SN pools' diversity, with 5,000 top SNPs, and after the artifact
  exclusions.
- Higher only with the SN pools' diversity: not counted (the same reads
  as the BFs).
- Lower than matched controls: reported as the opposite pattern (e.g.
  recent sweeps), not as support.
- `logN_adult1` or `cohort` results, and the secondary statistics, don't
  change the rule for `logN_larval1`; they show whether any pattern is
  specific to it and whether the scales agree.

## 5. Outputs

`_R/balsel-test.R` → `_data/balsel-test.{txt,csv}`. Needs LAN_4TB_SSD or
lan_images4 (BayPass inputs, SNAPE archives of the 17 SN and 18 spatial
pools, npstat outputs). Local only; no cluster jobs.

## Changes

- 2026-12-17 (owner, before any comparison): primary scale changed from
  npstat 10-kb windows to 1-kb windows centred on each SNP (reasons in
  section 2); θ_π the only primary statistic (Tajima-type statistics too
  noisy at 1 kb), so one primary test at p ≤ 0.05 instead of two at
  0.025; lead SNPs thinned at 1 kb instead of one per 10-kb window.

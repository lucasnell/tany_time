# Design: do abundance-tracking SNPs sit in old, balanced polymorphisms?

Status: draft, 2026-12-17, for the owner's review. Written before any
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
- Diversity: npstat 10-kb windows (`tany_dir("npstat")`), π and
  Tajima's D per pool, windows with ≥ 5,000 unmasked sites. Per window,
  the median over pools of each pool's genome-wide percentile (as
  `_R/contig18-diversity.R`).
  - Primary: the 18 spatial pools of 2019. They are different samples
    and reads from the time series, so mapping or depth artifacts that
    inflate a SNP's BF don't also inflate its diversity estimate.
  - Secondary: the 17 SN pools.

## 3. Test

- Top SNPs: the 1,000 SNPs with the highest median BF (ties by z) for the
  covariate (~0.1%). Sensitivity: 5,000.
- Unit: the 10-kb window, since top SNPs cluster. Each window holding at
  least one top SNP counts once, represented by its highest-ranked SNP
  (the lead SNP).
- Matched controls: for each lead SNP, a SNP drawn at random from windows
  with no top SNP, in the same bin of
  - mean allele frequency (minor-allele frequency, 0.05-wide bins:
    intermediate-frequency SNPs have more room for frequency change, so
    higher BFs, and also higher diversity),
  - median relative depth (deciles: duplicated or mis-mapped regions
    inflate both BFs and diversity),
  - number of pools with data (16 or 17 vs. 13-15).
  SNP density and π are not matched on: they are what is tested.
- Statistics, one-sided (balancing selection predicts higher):
  difference between the median window percentile of the lead SNPs and
  that of their matched controls, for π and for Tajima's D.
- Null: 1,000 independent draws of the matched controls. p = (1 + #
  draws whose median percentile is ≥ the lead SNPs') / (1 + 1,000); the
  reported difference is the lead SNPs' median minus the median over
  draws.
- Covariates and settings:
  - `logN_larval1`, mp075: primary.
  - `logN_adult1`, mp075, and `cohort`, mp075 (the seasonal analogue of
    Bergland et al.): reported for comparison.
  - `logN_larval1` and `logN_adult1` in mp050 and mp100: sensitivity.
- Artifact check, reported with the result: the same test leaving out
  windows with median relative depth > 1.5 (possible collapsed
  duplicates) and the known artifact regions (CONTIG18 locus, CONTIG45
  tandem repeat).

## 4. What counts as support

Fixed before running. Two primary tests (π and Tajima's D, spatial pools,
`logN_larval1`, mp075), each at p ≤ 0.025 (0.05 / 2).

- Support: π or Tajima's D higher for the lead SNPs' windows than for
  matched controls at p ≤ 0.025, the difference in the same direction
  with the SN pools' diversity, with 5,000 top SNPs, and after the
  artifact exclusions.
- Higher only with the SN pools' diversity: not counted (the same reads
  as the BFs).
- Lower than matched controls: reported as the opposite pattern (e.g.
  recent sweeps), not as support.
- `logN_adult1` or `cohort` results don't change the rule for
  `logN_larval1`; they show whether any pattern is specific to it.

## 5. Outputs

`_R/balsel-test.R` → `_data/balsel-test.{txt,csv}`. Needs LAN_4TB_SSD or
lan_images4 (BayPass inputs, npstat outputs). Local only; no cluster
jobs.

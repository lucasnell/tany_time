# Design: microbes and parasites before midge declines

Status: approved by the owner 2026-12-18 (choices 1-3 are the owner's);
run the same day (`_data/kraken-crash.txt`, `TODO.md`). Written before any taxon was compared with
abundance. Exploratory and low-powered (owner): results are for
generating hypotheses, not for claims.

Question: do any parasites or microbes in the pools carry more reads
before the midge population falls, beyond what the current abundance
already predicts?

## 1. What the analysis can and can't show

- Mývatn's midges cycle, so high abundance is usually followed by a fall.
  A taxon that is simply commoner when midges are dense would appear to
  precede declines. Every test therefore conditions on current
  abundance.
- Reads are from archived trap samples. Microbes can grow after
  collection, storage was uneven, and DNA from other insects in the trap
  preservative reaches the unmapped reads. A taxon can't be told apart
  from such artifacts by this analysis; section 5 checks the obvious
  ones.
- 21 pools: only strong relations can show, and a null result says
  little.

## 2. Pools and outcome

- Pools (owner): the 21 pools that passed QC, the 17 SN pools and
  H-1-11, H-1-06, KS-1-77, and KS-1-11
  (`_bash/samples/trajectory-pools.txt`). H-1-11 and KS-1-11 sample the
  same generation (2011 a) and share its outcome.
- Abundance: log(1 + N), SN + KS summed (`_data/tany-abundances-snks.csv`;
  owner, 2026-12-16).
- Outcome (owner): Δ = log(1 + N) at t + 1 minus log(1 + N) at t, where t
  is the pool's generation. Sensitivity (reported, not used for the
  ranking): a crash indicator (N at t + 1 < 1,000) and the minimum of
  log(1 + N) over t + 1 and t + 2, each minus log(1 + N) at t.

## 3. Taxa

Primary (owner), 9 groups:

- From the SILVA SSU rRNA reports (all unmapped reads;
  `_R/kraken-summary.R` groups): Microsporidia, Entomophthorales,
  Apicomplexa (incl. gregarines), Oomycetes, Nematoda, mites.
- From the PlusPF-16 reports (1 million unmapped reads per pool):
  *Wolbachia* (genus), *Spiroplasma* (genus), viruses (domain).

Exploratory: every PlusPF genus with ≥ 10 reads in ≥ 5 of the 21 pools.

Abundance of a taxon in a pool: reads per million total reads,
x = log10(1 + reads per million), with reads per million total =
(clade reads / reads classified) × 10^6 × (1 − mapping rate), the
mapping rate from `_data/pool-qc.csv` (SN pools) and
`_data/pool-qc-extra.csv` (non-SN pools). A taxon with ≥ 10 reads in
fewer than 5 pools is reported as too sparse to test.

## 4. Test

Per taxon: Δ = a + b log(1 + N)_t + c x + error. The statistic is c (more
reads before a fall predicts c < 0). p from 10,000 Freedman–Lane
permutations (residuals of the model without x, permuted and added back
to its fitted values), two-sided. Primary: Benjamini–Hochberg q over the
9 groups; exploratory: q over the scanned genera, reported separately.
Partial Spearman correlation of x with Δ given log(1 + N)_t is reported
alongside as a rank-based check.

## 5. Checks reported for each taxon

- Spearman correlation of x with sample year (storage time), mapping
  rate (DNA quality, non-target DNA), and log(1 + N)_t.
- c with sample year added to the model.
- c leaving out each pool in turn (range), since a single pool with many
  reads can drive a result at this sample size.

## 6. Figures for taxa close to significance

Because the analysis is exploratory and low-powered (owner), figures
are made for taxa that come close, not only for those that pass:

- Primary groups with permutation p ≤ 0.10.
- Exploratory genera with permutation p ≤ 0.01 (at most the 5 smallest
  p).

Per taxon: x against Δ, points coloured by log(1 + N)_t, with the
partial-regression line; and x and log(1 + N) through time. Each figure
states that it is exploratory and gives p, q, and the number of taxa
tested. SVG and PDF in `_plots/` (not tracked).

## 7. Outputs

`_R/kraken-crash.R` → `_data/kraken-crash.{txt,csv}`, figures
`_plots/kraken-crash-<taxon>.{pdf,svg}`. Needs LAN_4TB_SSD or
lan_images4 (`kraken/` reports). Local only.

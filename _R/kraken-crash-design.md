# Design: microbes and parasites before midge declines

Status: approved by the owner 2026-12-18 (choices 1-3 are the owner's);
run the same day (`_data/kraken-crash.txt`, `TODO.md`). Written before any taxon was compared with
abundance. Section 8 (load per midge vs. abundance) added and
approved 2026-12-19 (mapping rate as a check only, owner), run the
same day; post hoc pool-size checks in `_R/kraken-load-check.R`. Exploratory and low-powered (owner): results are for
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

log(1 + N)_t is in the model because Δ depends on it whatever the taxon:
over 1977-2023 current abundance explains 12% of the variance in Δ
(r = -0.35, 93 transitions), 5% in these 21 pools. Any x correlated with
abundance would otherwise inherit an association with Δ through that
path. It is not there to correct x, which is already a load per midge
(section 8): a taxon that merely tracks midge numbers gives a flat x.
Sensitivity (owner, 2026-12-19; reported, not used for the ranking): the
same test without the term, as `c_nologN` and `p_nologN`.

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

## 8. Load per midge and current abundance (approved 2026-12-19)

Question (owner, 2026-12-19): does a taxon's load per midge change with
midge abundance in the same generation?

- Samples are adult males from emergence traps, rinsed before
  extraction, so the unmapped reads come from the midges, not from the
  lake. x (section 3) is then a taxon's DNA per unit of midge DNA: a
  load per midge. A taxon whose numbers rise and fall in proportion to
  the midges gives a flat x; a slope means the load per midge depends
  on density, which bears on crashes.
- The direction can't be read as cause: higher load at low abundance
  fits parasites that depress the population, but also hosts that are
  starved or stressed when few emerge, or the aftermath of a crash.
- Not testable here: trap crowding. A trap from a dense generation holds
  more insects, so microbial growth after collection could differ with
  N itself. Rinsing doesn't remove gut contents or microbes that grow in
  the preservative.

Test, per taxon (same taxa, pools, and sparsity rule as sections 2-3):
x = a + b log(1 + N)_t + error; the statistic is b. p from 10,000
permutations of x across pools, two-sided; Benjamini–Hochberg q within
the 9 primary groups and within the genus scan, reported separately
from the decline test. Spearman ρ of x with log(1 + N)_t alongside.
H-1-11 and KS-1-11 share a generation's abundance; both are kept.

Checks: b with mapping rate added (non-midge DNA, sample quality); b
with sample year added (storage); b leaving out each pool (range).

Figures: primary groups with p ≤ 0.10, genera with p ≤ 0.01 (at most
5): x against log(1 + N)_t, and both through time. Same labelling as
section 6.

Outputs: added to `_R/kraken-crash.R`, as a separate section of
`_data/kraken-crash.txt` and rows of `_data/kraken-crash.csv` marked by
test; figures `_plots/kraken-load-<taxon>.{pdf,svg}`.

The decline test (section 4) stays as approved, with log(1 + N)_t:
the two answer separate questions (load tracking density now; load
predicting the next change beyond the cycle).

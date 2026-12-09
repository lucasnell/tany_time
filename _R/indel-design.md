# Indel association design (structural-variant option 2)

Draft 2026-12-01; owner's decisions 2026-12-02 (below). Goal: test small insertions and deletions
(up to ~50 bp) for association with abundance across the 17 SN pools, as the
SNP analysis does. Motivation: 4 of the 8 unflagged regions beyond the SNP
null are SNPs tagging an indel haplotype (`_data/regions-raw-reads.txt`), as
CONTIG18 was, and the SNP pipeline masks sites within 5 bp of any indel
with >= 5 supporting reads in a pool (`02-allele-freqs/01-snape`), so indels
themselves are never tested.

## Input and caller (owner, 2026-12-02: a dedicated caller)

freebayes 1.3.10 in pooled-continuous mode (`indel-env`, container v2.7.0),
called jointly on all 35 pools (17 SN, 18 spatial of 2019) in 2-Mb chunks
(`02-allele-freqs/05-freebayes`). Each job reads the chunk (plus 1 kb either
side) from the `02-bwa` BAMs via their indexes (`01-variant-calling/06-bam-index`)
and removes duplicates in that slice (Picard MarkDuplicates, as in
`03-mpileup`). Owner, 2026-12-02: no second set of BAMs, since staging had
~150 GB free; whole-BAM duplicate removal would also catch pairs whose mate
lies outside the slice, which is minor since most reads were merged. freebayes realigns reads into local
haplotypes, so the GATK indel realignment isn't needed. Settings: an allele
is considered with >= 2 reads and >= 1% of a pool's reads; mapping quality
>= 20 and base quality >= 25 (as for SNPs); <= 4 alleles per site; sites
with > 30,000 reads over all pools skipped. Complex and multiallelic
records are split (`bcftools norm -a -m -any`, left-aligned) and only
indels kept. Per pool, the reference and alternate read counts (RO, AO)
are the allele counts.

Considered and not chosen: parsing the existing mpileups (no new software,
but no haplotype-aware realignment), `bcftools mpileup -a AD` (not
pool-aware).

## Steps

1. **Call** (cluster): `06-bam-index` (35 jobs), then `05-freebayes` (77
   chunks).
2. **Combine** (local) the 17 SN pools: per position, the most common indel allele
   vs. all other reads (biallelic, like the SNPs). Filters, mirroring the
   SNP set where possible:
   - allele present in >= 2 pools with >= 2 reads each (to drop errors);
   - minor allele frequency over pools >= 0.05;
   - per-pool depth at most the pool's 95th percentile (as the SNP mask);
   - median relative depth >= 0.5 (the SNP depth filter of 2026-12-01);
   - not within 5 bp of another indel position with the same or more
     support (one record per indel, not one per base of a homopolymer);
   - not in annotated repeats (as the SNP mask);
   - homopolymer indels (in a run of >= 8 identical bases in the
     reference, or extending one) reported separately, with their own
     BayPass runs and null (owner, 2026-12-02);
   - missing-data settings as for SNPs (mp050, mp075, mp100).
3. **BayPass** with Ω fixed (owner, 2026-12-02) to the SNP estimate of the same setting (subsample
   1; `-omegafile`), the same covariates, auxiliary model, 10 runs, as the
   SNP beta runs. Indels are too few to estimate Ω, and Ω describes
   population structure, which indels share.
4. **Null**: PODs simulated from the same Ω, with the indels' own read
   depths (`simulate.baypass`, as `_R/baypass-pod-inputs.R`), same filters,
   same runs. Empirical p and Storey's q as for SNPs, the Δ shift for P(δ)
   if the indel P(δ) exceeds the POD's.
5. **Check**: real vs. POD XtX by depth (as `_R/baypass-depth-overdispersion.R`).
6. **Reference bias** (owner, 2026-12-02; see Known problems):
   - *Measure it*: at the 4 regions where a SNP tags an indel haplotype
     (`_data/regions-raw-reads.csv`: CONTIG27:48,700, CONTIG43:5,286,358,
     CONTIG43:7,456,086, CONTIG44:6,124,708), compare freebayes's per-pool
     indel frequencies with the raw-read (unmapped) indel shares; report
     the difference and its correlation across pools.
   - *Report by length*: all indel results (counts, null fit, q-values)
     also split by indel length, <= 5 bp, 6-20 bp, > 20 bp, so a
     length-dependent bias shows rather than being averaged away.
   - *Raw reads for candidates*: any indel candidate gets the raw-read
     check (anchored reads, no mapping; as `_R/regions-raw-reads.R`) before
     it is interpreted.
   Recovering long indels (local-assembly caller using soft-clipped bases,
   or remapping without the `02-bwa` filters) only if the first two show a
   large bias.

## Known problems

- **Reference bias.** Reads carrying the non-reference indel allele map
  less well (CONTIG18: mapped frequency of the indel haplotype was far
  below the raw-read frequency). The `02-bwa` BAMs keep primary alignments
  with MAPQ >= 20, and bwa ran with `-M`, so the second part of a split
  read is secondary and dropped; bwa mem often soft-clips or splits reads
  at indels longer than ~10-20 bp, and freebayes ignores soft-clipped
  bases. So longer indels and divergent haplotypes are undercounted. This
  lowers indel frequencies and, where the bias varies among pools (read
  length, DNA quality), adds noise. The null doesn't model it; step 6
  measures it.
- **Homopolymers.** Indel calls in homopolymer runs are often sequencing
  errors, and the genome is ~70% AT with long A/T runs; hence reported
  separately.
- **Representation.** One indel can be written at several positions; the
  5-bp rule above merges most, not all.
- **Cost.** Step 1 reads each `02-bwa` BAM once to index it (35 jobs), then
  region slices of them (77 jobs, each removing duplicates per slice);
  steps 3-4 are about as large as the SNP beta and POD runs if indels
  number in the hundreds of thousands, less if fewer.

## Decisions (owner, 2026-12-02)

1. Dedicated caller: freebayes, pooled-continuous (above).
2. Homopolymer indels: reported separately.
3. Ω fixed from SNPs.
4. Spatial pools called too (descriptive, as for SNPs).
5. One set of indels, not thinned into subsamples (owner, 2026-12-04;
   ~320,000 projected from the test chunk, `_data/freebayes-test-chunk.txt`).

Open: the steps after calling (combine, filter, BayPass inputs, PODs) are
written once calls exist.

## Decisions for the combine step (owner, 2026-12-09)

6. Per-pool depth ceiling: the SNP mask's own coverage ceiling per pool
   and contig (recovered from the `01-snape` archives,
   `_R/indel-snp-maxcov.R`), with the SNP floor of 10.
7. Missing-data setting: mp075 only for now.
8. BayPass covariates: the single-generation ones only (`logN_adult1`,
   `logN_larval1`, `wtemp_1`, `d13C_1`, `cohort`; `_R/env-design.md`).
9. Frequency filter: as for the SNP BayPass inputs (`00-baypass-inputs`):
   mean frequency of the reference (non-indel) reads over pools with data
   in (0.1, 0.9), replacing the step-2 pooled MAF >= 0.05. No
   indel-specific threshold was found in the literature; calling errors
   argue for a stricter one and reference bias for a looser one.

# Indel association design (structural-variant option 2)

Draft, 2026-12-01; not approved. Goal: test small insertions and deletions
(up to ~50 bp) for association with abundance across the 17 SN pools, as the
SNP analysis does. Motivation: 4 of the 8 unflagged regions beyond the SNP
null are SNPs tagging an indel haplotype (`_data/regions-raw-reads.txt`), as
CONTIG18 was, and the SNP pipeline masks sites within 5 bp of any indel
with >= 5 supporting reads in a pool (`02-allele-freqs/01-snape`), so indels
themselves are never tested.

## Input

The per-pool mpileups already on staging (`dna/mpileup/<pool>_mpileup.txt.gz`,
251 GB in all, 35 pools): reads after duplicate removal (Picard) and GATK
indel realignment, base quality >= 25, T. gracilentus contigs only
(`01-variant-calling/03-mpileup`). Each read covering a position carries
`+n<seq>` or `-n<seq>` when it has an insertion or deletion after that
base. No new alignment and no new software (parsing in python or R inside
the existing container).

Alternatives considered: `bcftools mpileup -a AD` on the BAMs (the
realigned BAMs aren't kept, so this needs the `02-bwa` BAMs and its own
deduplication); freebayes `--pooled-continuous` (not in the container; a
build job). Both re-read 309 GB of BAMs.

## Steps

1. **Count** (cluster, one job per pool): per position, reads with each
   distinct indel allele and total reads. Keep positions where any indel
   allele has >= 2 reads.
2. **Combine** the 17 SN pools: per position, the most common indel allele
   vs. all other reads (biallelic, like the SNPs). Filters, mirroring the
   SNP set where possible:
   - allele present in >= 2 pools with >= 2 reads each (to drop errors);
   - minor allele frequency over pools >= 0.05;
   - per-pool depth at most the pool's 95th percentile (as the SNP mask);
   - median relative depth >= 0.5 (the SNP depth filter of 2026-12-01);
   - not within 5 bp of another indel position with the same or more
     support (one record per indel, not one per base of a homopolymer);
   - not in annotated repeats (as the SNP mask);
   - missing-data settings as for SNPs (mp050, mp075, mp100).
3. **BayPass** with Ω fixed to the SNP estimate of the same setting (subsample
   1; `-omegafile`), the same covariates, auxiliary model, 10 runs, as the
   SNP beta runs. Indels are too few to estimate Ω, and Ω describes
   population structure, which indels share.
4. **Null**: PODs simulated from the same Ω, with the indels' own read
   depths (`simulate.baypass`, as `_R/baypass-pod-inputs.R`), same filters,
   same runs. Empirical p and Storey's q as for SNPs, the Δ shift for P(δ)
   if the indel P(δ) exceeds the POD's.
5. **Check**: real vs. POD XtX by depth (as `_R/baypass-depth-overdispersion.R`),
   raw-read counts at any candidate (as `_R/regions-raw-reads.R`).

## Known problems

- **Reference bias.** Reads carrying the non-reference indel allele map
  less well (CONTIG18: mapped frequency of the indel haplotype was far
  below the raw-read frequency). This lowers indel frequencies and, where
  bias varies with coverage or DNA quality among pools, adds noise. The
  null doesn't model it.
- **Homopolymers.** Indel calls in homopolymer runs are often sequencing
  errors, and the genome is ~70% AT with long A/T runs. Option: drop indels
  in runs >= 8 bp, or report them separately.
- **Representation.** One indel can be written at several positions; the
  5-bp rule above merges most, not all.
- **Cost.** Step 1 reads 251 GB of mpileups (35 jobs, a few hours each);
  steps 3-4 are about as large as the SNP beta and POD runs if indels
  number in the hundreds of thousands, less if fewer.

## Decisions for the owner

1. Mpileup parsing (no new software) vs. a dedicated caller.
2. Homopolymer rule: drop, keep, or report separately.
3. Ω from SNPs (fixed) vs. estimated from indels.
4. Whether the 18 spatial pools are counted too (only for descriptive use,
   as for SNPs).

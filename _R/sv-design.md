# Structural-variant association design (structural-variant option 3)

Draft 2026-12-18; not started, and no decision yet to pursue it (owner,
2026-12-18). Goal: test structural variants (SVs; deletions, duplications,
inversions, insertions, and translocations, >= 50 bp) for association with
abundance across the time-series pools, as the SNP and indel analyses do.
Smaller variants are covered by the indel analysis (`_R/indel-design.md`).
The copy-number screen (`_R/cnv-depth-screen.R`, option 1) sees only
deletions and duplications of assembly sequence >= ~1 kb, and found no
discrete copy-number variant (`TODO.md`).

## Why the current BAMs aren't suitable

`01-variant-calling/02-bwa.sh` (lines 133-169) does three things that remove
SV evidence:

1. `bwa mem -M` marks the shorter parts of split alignments as secondary
   (flag 0x100) rather than supplementary (0x800), and the next step
   (`samtools view -F 0x100`) removes them. The primary record should keep
   its `SA` tag, but callers that use the supplementary records themselves
   (e.g., Manta) lose split-read evidence. Not yet checked in a BAM (step 0).
2. `samtools view -q 20` drops alignments with MAPQ < 20. Reads at
   breakpoints and their mates often map with low MAPQ, so some discordant
   pairs lose a mate. SV callers apply their own MAPQ rules and expect
   unfiltered input.
3. Paired reads that overlap are merged by BBMerge and mapped as single
   reads. This doesn't lose information: a merged pair comes from a fragment
   shorter than about two read lengths, so unmerging it gives no
   discordant-pair signal, and the merged read is a longer read for split
   alignment. But Manta, and Delly's paired-end mode, learn the
   insert-size distribution from pairs and treat merged reads as single-end
   reads. Skipping the merge keeps input in the form these callers expect;
   it isn't expected to add sensitivity.

## Limits that remapping can't fix

- Short archival fragments: median insert ~250-270 bp where fastp could
  measure it (`_data/nonsn-degradation-check.txt`), so discordant pairs span
  short distances and split reads carry most of the evidence.
- Pooled frequencies: an SV at 10-20% in a pool has only a few supporting
  reads per pool at our depth, so per-pool frequencies are noisy.
- Unequal detection of the two alleles: a read supports the alternate allele
  only if it is split or discordant across the breakpoint, while reference
  support is counted differently, so the read-based frequency is biased.
  If the bias depended only on the SV it would cancel in an association
  test, but it depends on fragment length, which varies among pools with
  DNA degradation and so may track year. Step 5 checks for this.
- One reference individual: SVs are found relative to the 2019 assembly.
  Insertions of sequence absent from it are seen only as breakpoints,
  without their content.

## Steps

0. **Low-cost checks before deciding** (no new jobs):
   - BBMerge merge rate per pool, from the `02-bwa` job logs on the submit
     server (`_bash/01-variant-calling/logs/`, git-ignored). `TODO.md`
     says most pairs merged; fastp detected overlap in only 12-61% of pairs
     (`share_known`), though fastp's overlap detection is stricter than
     BBMerge's.
   - Whether the current BAMs keep `SA` tags (`samtools view` on one
     contig of one pool). If they do, a split-read-only call with Delly on
     the existing BAMs is a cheaper first pass (decision 4).
   - Expected supporting reads per pool for an SV at frequency 0.1, 0.2,
     and 0.5, from per-pool depth (`bam-cov/`) and the share of fragments
     long enough to span a breakpoint with both reads anchored. This gives
     the power before any cluster time is spent.
1. **Upload** the trimmed reads for the pools in scope (decision 1) from
   lan_images4 (`ill/dna/trimmed/trimmed_<pool>.tar`) to
   `/staging/l/lnell/dna/trimmed/`, via the transfer node.
2. **Remap** (new step, e.g. `01-variant-calling/07-bwa-sv`): `bwa mem`
   without `-M` against the same hologenome as `02-bwa`, no BBMerge, no
   MAPQ or secondary filter; keep only *T. gracilentus* contigs (plus their
   unmapped mates); `samtools fixmate -m`, sort, `samtools markdup`; index.
   Run one test pool first to measure run time, memory, and BAM size,
   then size the rest. Check read counts in = out (as `02-bwa` does for
   BBMerge), not just exit status.
3. **Software**: Delly (primary; decision 2) and, if chosen, Manta, added
   to a new conda env in container v2.9.0, built in an interactive build
   job. Check outputs on a small test region, not just that it runs.
4. **Call** jointly across pools: Delly `call` per pool (or on all pools
   together), `merge` the sites, then `call -v` to genotype every pool at
   the merged sites, as Delly's germline workflow does. Per pool, Delly
   reports reference and alternate counts for pairs (`DR`, `DV`) and split
   reads (`RR`, `RV`); the pool's allele counts are `RR + DR` and
   `RV + DV` (or split reads only, decision 3). The genotype calls (GT)
   are diploid and are ignored.
5. **Combine and filter** (local), mirroring the indel set where possible:
   - SV length >= 50 bp (smaller ones are in the indel set);
   - alternate allele in >= 2 pools with >= 2 supporting reads each;
   - Delly `PASS`, and precise breakpoints (`PRECISE`) reported separately
     from imprecise;
   - not in soft-masked repeats or long homopolymers at either
     breakpoint; total read count per pool below the SNP coverage ceilings
     (`06-snp-maxcov`);
   - check, before any association test: across SVs, does a pool's
     alternate frequency track its median insert size or its year? If yes,
     a pool-level detection bias is present and the test must account for
     it (e.g., a per-pool offset, or reporting only SVs whose frequency
     is robust to dropping the most degraded pools).
6. **Association**: BayPass, as for indels (`03-baypass-beta-indel`):
   Ω fixed from SNPs, the single-generation covariates in use at the time,
   median BFs (dB), no POD null unless a larger POD is run for SNPs.
7. **Checks of top SVs**: raw reads at the breakpoints, depth over
   deletions and duplications against the reported frequency (the
   copy-number screen's windows), the nanopore individual's reads
   (whether it carries the SV), and the 2019 spatial pools.

## Cost and storage

- `02-bwa` requested 8 CPUs, 16 GB memory, and 120 GB disk per pool;
  remapping without merging takes about as long, plus sorting and
  duplicate marking.
- The current BAMs (`dna/bwa/`) take 309 GB; unfiltered BAMs will be
  larger. Staging had ~150 GB free on 2026-12-02 and has a 10,000-file
  limit (hit 2026-12-11). Either a quota increase or removing the current
  BAMs (decision 5) is needed for more than a few pools.
- Delly runs per pool and then per genotyping job; time to be measured on
  the test pool.

## Open decisions (owner)

1. Pools: the 21 time-series pools (17 SN + H-1-11, H-1-06, KS-1-77,
   KS-1-11) only, or also the 18 spatial pools of 2019 (for step 7 and
   for SVs that differ among lakes).
2. Caller: Delly alone (reports per-sample reference and alternate counts,
   single tool), or Delly and Manta with SVs kept only if both find them
   (fewer false calls, fewer SVs, a second tool to build and check).
3. Allele counts: split and paired reads summed, or split reads only (more
   uniform across pools if fragment length varies, but fewer reads).
4. Whether to start with a split-read-only pass on the existing BAMs (if
   they keep `SA` tags; step 0) before remapping.
5. Storage: request more staging quota, or remove the current `02-bwa`
   BAMs (they can be rebuilt from the trimmed reads, at the cost of
   rerunning `02-bwa`; `03-mpileup`, `05-freebayes`, and `06-snp-maxcov`
   read them).

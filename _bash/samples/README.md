# `samples/`: job lists

Written by `_R/make-job-lists.R` (run from the repo root). Do not edit by
hand; edit the R script and re-run it.

| File | Contents | Used by |
|---|---|---|
| `all-pools.txt` | All 62 sequenced pools | `01-variant-calling/` (`01-fastp`, `02-bwa`, `03-mpileup`, `04-bam-cov`, `05-kraken`) |
| `all-pools-n-adults.txt` | `pool,n_adults` for all 62 pools (from `_data/full-sample-info.csv`) | `02-allele-freqs/` (`01-snape`, `02-npstat`) |
| `time-pools-candidates.txt` | All 30 time-series (SN) pools | `02-allele-freqs/03-pool-qc` |
| `space-pools-candidates.txt` | All 18 spatial (2019) pools | `02-allele-freqs/03-pool-qc` |
| `time-pools-cov30.txt`, `space-pools-cov30.txt` | Pools with median coverage ≥ 30 (the 2025 rule; 17 and 18) | sensitivity analyses |
| `time-pools.txt`, `space-pools.txt` | Pools included after QC (17 time pools, the rule's, the same as `time-pools-cov30.txt`; all 18 spatial pools, which get no QC); **written by `_R/pool-qc.R`**, not by `make-job-lists.R` | `02-allele-freqs/04-combine-syncs` |
| `n21-extra-pools.txt` | The 4 non-SN pools of the 21-pool runs (H-1-11, H-1-06, KS-1-77, KS-1-11) | `02-allele-freqs/06-snp-maxcov` (`PoolFile=`) |
| `time-pools-18.txt` | The 18 time pools used until 2026-11-19 (the 17 plus SN-1-95, by an owner's override revoked for likely contamination); copied by hand from the old `time-pools.txt` | analyses of the first 2026-11 BayPass rerun and the ABC inputs (`_R/abc-inputs.R`) |

SNAPE and npstat run on all 62 pools, so changing which pools are included
only requires re-running `02-allele-freqs/04-combine-syncs` onward.

`n_adults` sets the pool size (`2 × n_adults` haploid genomes) for SNAPE,
npstat, and BayPass, so it must match `_data/full-sample-info.csv`.

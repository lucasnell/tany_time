# tany_time

Pool-seq population genomics of the midge *Tanytarsus gracilentus* at Mývatn,
Iceland. Two sample sets:

- **Time series**: archived emergence-trap samples from site Syðri Neslönd
  (SN), 30 pools sequenced, 17 kept after QC (`_bash/samples/time-pools.txt`;
  2026-11-19: SN-1-95 dropped for likely contamination, `_data/sn-1-95-check.txt`;
  the 18-pool list used before is `time-pools-18.txt`), spanning
  1992–2015, two generations per year (`a` = before
  mid-July, `b` = after). The 14 time-series pools from other Mývatn
  sites (KS, H) are excluded from BayPass (owner, 2026-11-10; reasons in
  `TODO.md`).
- **Space**: 18 pools from Mývatn sites and other Icelandic lakes, 2019.

Goal: understand how population crashes affect *T. gracilentus* adaptive
evolution and neutral genetic variation. Crashes specifically are the main
interest; association with abundance in general is secondary.

Current analysis: SNPs whose allele frequencies covary with abundance
across the time series, tested with BayPass, then matched to genes,
BLASTed to *D. melanogaster*, and passed to a time-series analysis aimed at
balancing selection. The 2025 candidates (covariate log(1 + N)) were found
not yet interpretable by a 2026-10 review (see `TODO.md`). The rerun
(2026-11) uses the log harmonic mean of N over the previous 6 generations
as the primary covariate, with log(1 + N) and its lag as sensitivity
analyses, on 3 thinned SNP subsamples per missing-data setting.
Next (owner, 2026-12-04; `_R/env-design.md`): covariates timed by
mechanism (larval selection windows end at t, mating at t−1; w = 1 and
6 generations), abundance as the arithmetic mean of log(1 + N), water
temperature and δ13C (Botsch et al. 2024 data), and cohort, each its own
scan, mp075 only (210 jobs, all passed 2026-12-08); since 2026-12-09
only the single-generation covariates (w = 1) are followed up, for SNPs
and indels (owner: 6 generations too long without weighting); no new PODs before the
January 2027 talk, so these runs report median BFs only
(`_data/baypass-env-summary.txt`; report `_plots/baypass-env-report.html`).
`hm_logN_6` is no longer used (owner, 2026-12-08); in reports, `logN`
and `logN_lag1` are named `logN_larval1` and `logN_adult1` to match the
2026-12 convention (BayPass file names unchanged).
Candidates are called by Storey q-values from empirical p-values against
pseudo-observed null data (PODs), the POD null shifted for the real
data's higher P(δ) (owner, 2026-11-30); with the 17 pools there are none
at q ≤ 0.10 in any setting or covariate (`_bash/RERUN-CHECKLIST.md` K5,
`TODO.md`), after dropping SNPs with median relative read depth < 0.5
from the real data and the POD (owner, 2026-12-01; low-depth SNPs reach
extreme BFs more often than the null predicts). These q-values are
limited by the POD's size as much as by the evidence (smallest empirical
p 2.5e-6 against ~1 million tests; a larger POD is a possible next step,
`TODO.md`). Until it's run, report median BFs (dB) and whether a SNP is
beyond the null, not q-values (owner, 2026-12-03).
Indels (structural-variant option 2, `_R/indel-design.md`) were called
with freebayes on the cluster: all 77 chunks passed 2026-12-09
(1,982,932 indel records; on both drives). Combined 2026-12-10
(`_R/indel-combine.R`, mp075, SNP coverage ceilings and frequency
filter): 173,464 non-homopolymer and 36,385 homopolymer indels, as one
set each (no subsamples); BayPass runs (`03-baypass-beta-indel`, 100
jobs, Ω from SNP mp075 subsample 1, single-generation covariates)
submitted 2026-12-10 as cluster 12814503 (2026-12-11: the 50
homopolymer jobs finished OK, 2.0-3.4 h each; of the 50
non-homopolymer jobs, 8.3-15.8 h; 12 failed on the 2026-12-11 file
quota and were rerun as cluster 12821528, same seeds); all 100 passed
`check-step.sh` 2026-12-13; median BFs (no null) in
`_data/baypass-indel-summary.txt` (`_R/baypass-indel-bf.R`, 2026-12-16);
raw-read check of the top indels (`_data/indel-raw-reads.txt`) and
report `_plots/baypass-indel-report.html` (2026-12-16). All 100 outputs are on LAN_4TB_SSD
(`baypass-beta/`; sizes match staging, tars readable); the last 14 go to
lan_images4 at the next sync.
Planned (owner, 2026-12-16; `_bash/RERUN-CHECKLIST.md`, section N): BayPass
on 21 pools (17 SN + H-1-11, H-1-06, KS-1-77, KS-1-11) with SN + KS
abundance, larval (t) and adult (t − 1) abundance covariates only, tag
`mp075n21`; SNPs first, then indels; the January 2027 talk
reports these 21-pool results (owner, 2026-12-30), not the SN-only ones. Running: combine (N1) and inputs
(N2) passed 2026-12-18 (962,809 SNPs); the 3 Ω jobs (N3, cluster
12859117) passed 2026-12-19 (25-34 h each; copied to LAN_4TB_SSD);
the Ω check (N4) passed 2026-12-19; the 60 beta jobs (N5) were
submitted 2026-12-19, the 30 `logN_snks` first (cluster 12862055,
priority 10), then the 30 `logN_lag1_snks` (12862056); all 60 passed
2026-12-22 (21-40 h each) and are on LAN_4TB_SSD (`baypass-beta/`);
N6 (median BFs, `_data/baypass-n21-summary.txt`, 2026-12-22): the Dhc1
SNP and the CONTIG39:~3.62 Mb region stay at or near the ceiling, but
the rest of the tail reshuffles (Spearman 0.39-0.49 with the 17-pool
BFs). Indels: the 35-pool freebayes calls lack the 4 non-SN pools, so
freebayes reruns on all 77 chunks with the 21 pools together (owner,
2026-12-22; cluster 12866986, → `dna/freebayes-n21/`; passed
2026-12-22, 1,445,689 indel records, on LAN_4TB_SSD); indel inputs
(N8c, 2026-12-23): 215,427 indels (179,187 non-homopolymer, 36,240
homopolymer); the 40 indel BayPass jobs (N9, cluster 12870249) all
passed (checked 2026-12-29; on LAN_4TB_SSD); median BFs in
`_data/baypass-n21-indel-summary.txt` (no null): the tail again mostly
differs from the 17-pool run's, and the top larval indel
(CONTIG20:300,597) had already failed the raw-read check. Repeat screen
(2026-12-30, `_data/n21-repeat-screen.txt`): 4 of the top 10 larval SNP
regions are in repeated sequence, so not interpretable (CONTIG45:3,164,371
and 3,163,085, CONTIG35:254,650, CONTIG39:3,228,242); no adult ones. Raw-read check of the top 40 indels
(2026-12-30, `_data/indel-raw-reads-n21.txt`): most hold up, with weaker
associations. Raw-read and linkage checks of the top SNPs (2026-12-30,
`_data/n21-snp-raw-reads.txt`, `_data/n21-haplotypes.txt`): of the
unflagged top 10, 1 of 6 larval and 6 of 10 adult SNPs fully hold in raw
reads; CONTIG39:~3.62 Mb (adult) is the only region with many high-BF
linked SNPs. Reports: `_plots/baypass-n21-report.html` (SNPs) and
`_plots/baypass-n21-indel-report.html`.
A test of whether parasite or microbe reads (Kraken2) predict the next
generation's change in abundance, given current abundance, found nothing
(`_R/kraken-crash-design.md`, `_data/kraken-crash.txt`, 2026-12-18).
Load per midge (samples are rinsed males) vs. current abundance
(design section 8, 2026-12-19): Spiroplasma is higher at low abundance
(p 0.015, q 0.04 of 3 groups), but pools from low-abundance generations
hold fewer males (14-24 vs. 40), and with males per pool added or only
40-male pools used it isn't distinguishable; DNA yield
(`_data/dna-yields.csv`, from the Box records via `_R/dna-yields.R`)
and the trap preservative leave it in place
(`_data/kraken-load-check.txt`).
The ABC test of crashes vs. immigration (`_R/abc-design.md`; main run
2026-11-23) supports immigration by the design's rule, but only through an
excess of rare alleles that a pre-1977 expansion could also explain. The
`older` sensitivity variant (one size change before 1977; 2026-12-15)
doesn't meet the rule: P(immigration) 0.872 < 0.9, with M1 + M4 at 0.13
and the out-of-bag error of the two-group choice 0.36 (main 0.26)
(`_data/abc-results.txt`, section 7). It can't separate crash-driven
from constant Ne. Checks of 2026-12-15 put the rare-allele excess itself
in doubt: its sign depends on which sites count as segregating (npstat on
SNAPE SNPs vs. the ABC's >= 2 reads), and sequencing errors cluster at
sites far more than the simulations' error model allows
(`_data/abc-npstat-check.txt`, `_data/abc-error-cluster-check.txt`).
Owner, 2026-12-16: immigration is no longer claimed, the ABC stays out
of the January 2027 talk, and only low-cost checks follow. The
simulations can tell crash-driven from constant Ne only if drift over
the sampled span is >= 1e-3 (crash Ne <~ 1,500); the observed drift fits
imply ~3-5e-4 (`_data/abc-power-check.txt`, `TODO.md`).
A gene-set test of density-dependent sexual selection
(`_R/sexsel-design.md`, 2026-12-04) didn't meet its support rule: male-
fertility genes are borderline enriched for association with
`hm_logN_6` (p 0.03–0.05), but so are female-fertility genes, and
rival-responsive and bristle genes aren't (`TODO.md`).
A test of whether abundance-tracking SNPs sit in old, balanced
polymorphisms (`_R/balsel-design.md`, 2026-12-17; diversity in 1-kb
windows around top SNPs vs. matched controls) wasn't supported: the top
SNPs' windows are 4-9% *less* diverse in every analysis
(`_data/balsel-test.txt`), which fits linked selection or BayPass's single
Ω understating drift where local Ne is low; the test can't tell which.
Across all SNPs the association of diversity with BF is very weak and the
same for every covariate (ρ -0.005 to -0.008; `_data/balsel-bf-gradient.txt`).
For the January 2027 talk (2026-12-17, `TODO.md`): effective size over the
crash generations stayed >= ~9,000 (97.5% bound; `_data/ne-bound.txt`),
though the data can't place drift in the crashes specifically; figures of
F_ST vs. distance (`_plots/connectivity-fst.svg`) and the Dhc1 SNP
(`_plots/dhc1-snp.svg`; synonymous, not carried by the
small pools, linked only to a synonymous SNP 72 bp away, and to no
filtered variant or insertion nearby; dismissed as chance, owner,
2026-12-30,
`_data/dhc1-checks.txt`, `_data/dhc1-haplotype.txt`,
`_data/dhc1-insertion.txt`), and Ne through the crashes (`_plots/ne-crash.svg`); talk
figures are SVG (owner, 2026-12-18).
Planned (owner, 2026-12-11; `_R/timeseries-design.md`): a Stan model in
which each SNP's logit frequency follows the cumulative sum of a
covariate (constant selection coefficient), with a per-SNP trend, Ne
tracking trap abundance (`_data/ne-model-check.txt`), and per-pool
excess noise; per-SNP fits by MCMC, then a mixture on s across SNPs
(`ashr`) for local false discovery rates (design section 7); a
simulation recovery study on the cluster (container v2.8.0, `stan-env`,
built; 22 pools, 40 settings) comes before any real data; both stages
finished 2026-12-16 (`_data/timeseries-sim-summary.txt`). Paused
(owner, 2026-12-16) until the 2016-2026 samples are sequenced: power
is low with 21 pools, the mixture finds nothing even when calibrated
(`_data/timeseries-sim-ashr-check.txt`), and the null from stage 1 is
too narrow (`_data/timeseries-sim-freqbin.txt`; `TODO.md`). Possible additions: 5
non-SN Mývatn pools (they sample low-abundance generations, incl. the
2011 crash; `_plots/pool-abundance.pdf`), which all passed pool QC
(`_data/pool-qc-extra.txt`, 2026-12-12; SN decisions kept fixed), but
KS-2-09-B is excluded from all analyses (owner, 2026-12-12: its allele
frequencies are far from every SN pool, `_data/nonsn-pool-checks.txt`),
and KS-1-77 is noisier than any SN pool in use, apparently because a
few individuals' DNA dominates (it lacks rare variants, like the noisiest
SN pools; `_data/pool-spectrum-check.txt`; kept, with its own excess
noise, owner, 2026-12-13), and
archived samples from 2016-2026.
Panmixia across Mývatn (`_data/myvatn-site-fst.txt`, 2026-12-10): F_ST
between 2019 sites 0.0004-0.0006, below Mývatn vs. nearby lakes
(0.0009-0.0031). MyKS-19-B behaves as a pool of many males, not its
recorded 7 (`_data/myks-19-b-check.txt`); cause unknown.

## Study facts (from the owner)

- Abundance: `_data/tany-abundances-bysite.csv` (from a collaborator,
  2026-12-16; tracked) has *T. gracilentus* counts per trap and
  generation, 1977-2023 (SN, KS, DR, HE) and 1999-2023 (HA, HT, HY,
  MH, VB); it is better curated than `tany-abundances.csv` (SN only,
  through 2015), whose SN counts differ in 32 of 78 generations
  (1997-2015, mostly lower, by up to 2.3x). Decision (owner,
  2026-12-16): abundance = SN + KS counts summed per generation, then
  log(1 + N) (`_R/abundance-snks.R` → `_data/tany-abundances-snks.csv`,
  `_data/abundance-snks-check.txt`); not Einarsson et al. 2026's
  index (each trap's ln(count + smallest non-zero count) divided by its
  mean, two traps averaged), with which it correlates 0.99 at the 17
  pools. Scripts still read `tany-abundances.csv` until switched
  (`TODO.md`). The annual file `_data/Einarsson_Myvatn_midge_time_series.xlsx`
  (figshare, doi:10.6084/m9.figshare.30471884) stays untracked, as does
  anything derived from it (`_data/einarsson-*`). Our site H is their HA
  (owner, 2026-12-13).
- The time series can be extended through 2026 (abundance, and archived
  samples for some but not all generations; owner, after meeting
  collaborators 2026-12-11).
- Samples are males only; species identity was checked by male genitalia.
  No other *Tanytarsus* species live in Mývatn.
- The adult RNA-seq sample (TanyAdult_S1, whole bodies) is males only,
  like the DNA pools: adult females can't reasonably be told apart by
  species (owner, 2026-12-30). So it says nothing about females or eggs.
- Deep-crash generations (e.g. 1984, 2003–2005, 2011) had too few adults to
  sequence; no further pools can be added, and existing pools can't be
  re-sequenced (no material left).
- Midge community: 37 chironomid species at Mývatn; trap counts in
  Einarsson et al. 2026, *Aquatic Ecology* 60:58 (Table 1;
  doi:10.1007/s10452-026-10294-2; Zotero `WEMS8F4U`). Most abundant in
  traps: *T. gracilentus*, *Cricotopus sylvestris*, *Simulium vittatum*
  (black fly), *Eukiefferiella minor*, *Micropsectra lindrothi*,
  *Procladius islandicus*, *Chironomus islandicus*.
- Trap preservative, by collection year (owner, 2026-12-19): formalin
  before 1996, ethylene glycol 1996-2007, unknown for 2008, propylene
  glycol 2009 on. Formalin cross-links DNA. Of the pools in use only
  SN-2-92 (17 SN pools) and KS-1-77 (21-pool set) are formalin.
- Archived samples were stored in plastic containers in a basement for
  years; some were stored poorly (some dried out), which likely degraded
  DNA. Older samples were probably more affected, but quality doesn't track
  year reliably.
- Four nearby lakes are well connected to Mývatn and site SN (F_ST close
  to 0) and at times have large populations, though far smaller than
  Mývatn's. Mývatn's census size may reach ~1.3e13 adults (owner's rough
  estimate). Mating is in large swarms, so Mývatn is probably panmictic.

See `PROJECT_INDEX.md` for the file map and `TODO.md` for open items.

## Layout

- `_bash/` — cluster pipeline (UW–Madison CHTC, HTCondor); see
  `_bash/README.md`. Each step is a `.sh` + `.sub` pair, numbered in run
  order. Runs inside the Apptainer image built from
  `_bash/_apptainer/tany_time.def` (`/staging/l/lnell/tany_time.sif`).
  Shared shell functions (`helpers.sh`) and scripts are in `_bash/bin/`,
  not in the container: every job transfers that folder and sources
  `bin/helpers.sh`, which puts it first on `PATH` (owner's rule,
  2026-10-31: one copy of each script, in the repo). Small reference sequences for jobs are in `_bash/references/`
  (from `_R/get-mito-refs.R`). Job lists in `_bash/samples/` come from `_R/make-job-lists.R`,
  except the included-pool lists (`time-pools.txt`, `space-pools.txt`),
  which come from `_R/pool-qc.R`.
  `_bash/tests/` holds local checks of pipeline behavior.
  `_bash/00-basecall/` re-basecalls the raw nanopore signal (archive
  `/Volumes/TanyGen5TB/nanopore/ives_fast5.tar.bz2`) with Dorado 0.9.6, the
  last release with R9.4.1 models and FAST5 input; `02-dorado` runs on GPUs
  without the container.
  CHTC disables HTCondor email notification (submissions with
  `notification`/`notify_user` are rejected; 2026-10-23).
  `_bash/check-step.sh <folder>/<step>` (on the submit server) checks a
  step's jobs, run times, outputs, and step-specific results; checks
  should be scripted like this rather than left to manual inspection
  (owner's request, 2026-10-13).
  Software building or installing (container builds, downloads of tools or
  models) runs in an interactive build job (`condor_submit -i` with
  `+IsBuildJob = true`; https://chtc.cs.wisc.edu/uw-research-computing/inter-submit),
  never on the submit server (owner's rule, 2026-10-19).
  `_bash/zzz-old/` (git-ignored, local only) holds old assembly scripts.
  Conda envs: `main-env`, `qc-env`, `gatk-env`, `gatk3-env`, `baypass-env`,
  `kraken-env`, `mito-env`, `sim-env` (msprime; v2.6.0), `indel-env`
  (freebayes; v2.7.0, built as `tany_time_v2.7.0.sif` until
  the ABC jobs finish, then renamed, `TODO.md`), `stan-env` (CmdStan,
  cmdstanr; v2.8.0, built 2026-12-11 as `tany_time_v2.8.0.sif`).
  Pins updated to v2.0.0 on 2026-10-09 (BayPass 3.1, fastp 1.4.0, samtools
  1.24, …); all existing outputs were made with v1.0.0 (BayPass 2.31).
  bbmap stays at 39.28: 40.02's BBMerge silently drops or hangs on paired
  reads (container v2.4.0, 2026-10-29). Check tool outputs, not just exit
  status, when changing pins.
  snape-pooled is built from the DEST-bio fork (original repo deleted).
- `_R/` — current (2025) local R analysis. Run from the repo root.
- `_data/` — small inputs and derived datasets. `*.rds`, `*.gz`, and `*.pdf`
  are git-ignored, so derived `.rds` files exist only locally.
- `_plots/` — figures (git-ignored: PDF, SVG, PNG; owner, 2026-12-18). The HTML report pages there are tracked.
- `_refs/` — reference documents (BayPass v2.31 and v3.1 manuals; git-ignored
  PDFs).
- `_legacy/` — older analyses (mostly 2020–2022) formerly at the repo root (previous
  MAPGD/SNAPE pipeline, spatial FST, admixture, simulations). They read from
  old paths (`~/Box Sync`, `~/Stanford_Drive`, `~/Cornell_Drive`,
  `full-DNA-info.csv`), and their relative paths (`sourceCpp("helpers.cpp")`,
  `_plots/`, `.Rprofile`) assumed the repo root, so they will not run as-is.
  Do not edit unless asked. `_R/crash-test.R` is also legacy (superseded by
  BayPass).

## Data outside the repo

Scripts read large files by absolute path; none are in git.

**Local data folder** (owner's rule, 2026-10-30): cluster outputs that
local analyses need are copied, as soon as they exist, into
`/Volumes/lan_images4/tany_time/<output>/` (e.g., `bam-cov/`, `kraken/`,
`pool-qc/`); if only `LAN_4TB_SSD` is connected, into
`/Volumes/LAN_4TB_SSD/tany_time/` instead. Whenever both drives are
connected, sync the two folders both ways so each holds everything (both
exFAT; add, never delete):
`rsync -rt --update --modify-window=1 /Volumes/lan_images4/tany_time/ /Volumes/LAN_4TB_SSD/tany_time/`,
then the same with the two paths swapped. R scripts find the folder with
`_R/data-dir.R` (`tany_dir()`). Outputs from before this rule (SNAPE,
BLAST, trimmed reports) stay in `~/_data/_tany-time/` until rerun.

| Path | Contents |
|---|---|
| `~/_data/_tany-time/snape/{snape,count}_masked_{time,space,all}/` | Combined SNAPE frequency and read-count sync files |
| `~/_data/_baypass/{baypass-inputs,init,beta}/` | BayPass inputs and outputs (local copy holds only `beta0` runs 1–10) |
| `~/_data/midgenomes/` | Assemblies (`assemblies/<code>_assembly.fasta.gz`; `Ctenta2023` and `Saterr` added 2026-10-12 from NCBI, GCA_963573255.1 and GCA_033063855.1), GO terms, OrthoFinder HOG→GO tables |
| `~/_data/Tgraci_genes.gff3` | Gene annotation |
| `~/_data/_tany-time/blast/` | Protein FASTA (`Tgraci_proteins.faa`), candidate-gene proteins (`Tgraci-funct.faa`), and BLASTP output (`Tgraci-funct-Dmel.csv`) used in `baypass-analysis.R` and `make-time-series-plot.R` (moved from `~/Desktop` 2026-10-13); BLAST database in `~/blastdb/`; `sexsel/`: genome-wide reciprocal BLASTP vs. D. melanogaster (`_R/sexsel-orthologs.R`, 2026-12-03) |
| `~/Library/CloudStorage/Box-Box/tany_time/` | Background records (owner, 2026-12-11; to be organized later): sorting and separation sheets (`tany_identifying/`, the source of the archive and other-lakes CSVs), DNA extraction submissions, yields, and library manifest (`extraction_sequencing/DNA/`), field and lab notes for the 2019 sampling, trap and lake locations, population data, pilot results, assembly sequencing records, `full-DNA-info.csv` and FastQ stats |
| `~/_data/flybase/` | FlyBase FB2026_03 tables (genotype phenotypes, allele descriptions, FBgn↔UniProt, annotation IDs) and the Mummery-Widmer et al. 2009 bristle-screen table, for `_R/sexsel-gene-sets.R` (downloaded 2026-12-04); `fb_synonym` (full gene names) for `_R/baypass-env-top-genes.R` (downloaded 2026-12-08); `gene_association_fb_2026_03.gaf.gz` (GO annotations) for `_R/neurocyto-design.md` (downloaded 2026-12-17) |
| `~/_data/_tany-time/trimmed/trimmed_reports/` | fastp/FastQC per-sample reports and `multiqc_data/` (`sample-qc.R` still points to the old `~/_data/trimmed_reports`) |
| Local data folder (`tany_time/` on lan_images4 or LAN_4TB_SSD; above) | `bam-cov/`: per-pool coverage on *T. gracilentus* contigs (`<pool>_bwa_cov.bed.gz`, from `04-bam-cov`, 2026-10-30 run; read by `_R/sample-qc.R`; older coverage from the previous mapping is on `/Volumes/Lucas512`). `kraken/`: Kraken2 reports from `05-kraken` (`_R/kraken-summary.R`). `pool-qc/`: `03-pool-qc` output (`_R/pool-qc.R`, `_R/mito-contam.R`). `baypass-init/`: `01-baypass-init` outputs (Ω and core-model summaries, 9 subsample runs, 2026-11-05) and `omega-check.tsv` (`02-check-omegas`). `baypass-inputs/`: `00-baypass-inputs` archives (all six, copied 2026-11-05). `baypass-beta/`: `03-baypass-beta` job archives (`.tar`; read by `_R/baypass-analysis.R`; the 2026-12 covariates of `_R/env-design.md` added 2026-12-08). `baypass-pod/`: POD inputs (`_R/baypass-pod-inputs.R`), `04-baypass-pod` outputs, and per-POD-SNP medians of BF and z (`pod-null-stats.rds`, from `_R/baypass-pod-stat-compare.R`) and relative depth (`pod-rel-depth.rds`, from `_R/baypass-snp-depth.R`). `archive-18pools/`: the first 2026-11 BayPass rerun (18 pools, with SN-1-95; `baypass-{inputs,init,beta,pod}`), moved aside 2026-11-19; scripts that analyse it set `ARCHIVE_18POOLS <- TRUE` before sourcing `_R/data-dir.R`. `npstat/`: `02-npstat` outputs of the 18 SN pools (2026-11-12) and the 18 spatial pools (2026-11-20). `snape/`: `01-snape` archives of the 18 SN pools (`_R/abc-inputs.R`; 2026-11-12, MD5s match staging), the 18 spatial pools (2026-11-21), and H-1-11 and KS-1-11 (2026-12-10, MD5s match). `myvatn-fst/`: per-site counts for `_R/myvatn-site-fst.R` (2026-12-10), and caches of `_R/myks-19-b-check.R` (`spectra/`, `myks-check-counts.rds`; 2026-12-11). `abc/`: ABC inputs (`_R/abc-inputs.R`) and `04-diversity` outputs (main-run `sims/`, 2026-11-23; first run in `archive-v1/`). `freebayes/`: `05-freebayes` indel VCFs (all 77 chunks, 2026-12-09). `snp-maxcov/`: `06-snp-maxcov` coverage tables per SN pool (2026-12-10). `indels/`: indel BayPass inputs from `_R/indel-combine.R` (2026-12-10). `dhc1-unmasked/`: unmasked SNAPE counts, CONTIG39 ± 50 kb of the Dhc1 SNP, 17 SN pools (`_R/dhc1-unmasked-extract.sh`, 2026-12-19; LAN_4TB_SSD only so far). `dhc1-reads/`: read pairs around the Dhc1 SNP, 17 SN pools (`_R/dhc1-insertion-reads.sh`, 2026-12-19; LAN_4TB_SSD only so far). `c39_362-unmasked/`, `c39_362-reads/` (21 pools): the same for CONTIG39 ~3.62 Mb; `c45-gap-rna/`: RNA-seq pairs from CONTIG45 ~3.14-3.20 Mb (2026-12-22; LAN_4TB_SSD only so far). `c39-expression/`: unique 31-mers and read counts of `_R/c39-expression.R` (2026-12-30; LAN_4TB_SSD only so far). `anopheles-expression/`: Papa et al. 2017 Tables S1-S3 and the Izquierdo et al. 2019 values for AGAP002835, for `_R/c39-papa-expression.R` (2026-12-30; LAN_4TB_SSD only so far). `chironomid-expr/`: read 1 of 12 public RNA-seq libraries (ENA; ~14 GB) and counts, for `_R/chironomid-expr.R` (2026-12-30; LAN_4TB_SSD only so far). Both drives synced 2026-12-11 |
| `/Volumes/lan_images4/` (external drive, exFAT) | `ont/`: Dorado sup basecalls and summary (`00-basecall/03-combine`); `assembly/{flye,necat,nextdenovo,smartdenovo}/contigs_*.fasta.gz`: 2019 whole-genome assemblies, all from the same individual's nanopore reads (owner, 2026-12-01) (copied from `/Volumes/TanyGen5TB/assembly/` 2026-10-23, MD5s match); `ill/dna/trimmed/` and `rna/trimmed/`: fastp-trimmed DNA-seq pools and RNA-seq (TanyAdult_S1, TanyJuven_S2) as `trimmed_<sample>.tar` (uncompressed) and `.tar.gz`. Guppy 5.0.11 basecalls and raw Illumina reads were deleted from `~/_data/{ont,midgenomes/_sra}/` on 2026-10-23; the owner keeps copies elsewhere |
| Cluster: `/staging/l/lnell/` (was `/staging/lnell/` until 2026-10-13) | Cluster inputs and outputs. Older outputs also exist on ResearchDrive (`pelican://chtc.wisc.edu/researchdrive/arives/CHTC/`); jobs no longer write there (2026-10-14). Since 2026-10-30, `dna/trimmed/` holds only the fastp reports (`trimmed_<pool>.tar.gz`, read by `03-pool-qc`); the trimmed reads (`.tar`) were deleted for space and are on lan_images4 (`ill/dna/trimmed/`). Upload them again before rerunning `02-bwa` or `00-references/01-mitogenome`. Quota: 1,000 GB and 10,000 files; the file limit was hit 2026-12-11 (failing 72 ABC jobs and the container build), and the 2,200 finished ABC `main`/`holdout` outputs were bundled into `dna/abc/sims/abc-main-holdout.tar` (7,897 files after). `dna/abc/` (all ABC outputs) deleted from staging by the owner 2026-12-22, after copying it to ResearchDrive; every file except the 2,675 joined-batch parts (`sims/parts/`) is MD5-identical on LAN_4TB_SSD (`abc/`; the tar's members as separate files). Check with `get_quotas /staging/l/lnell`; bundle finished many-file outputs into tars |
| Cluster: `/home/lnell/tany_time` | Clone of this repo on the submit server; jobs are submitted from it. Edit locally, push, then `git pull` there (`_bash/**/logs/` is git-ignored) |

## Conventions

- R: tidyverse, native pipe `|>`, `\(x)` lambdas, 4-space indent,
  `#'` comment blocks for prose, `# ---- ` section headers with `=*` rules.
- Derived `.rds` saved with `compress = "gz"`.
- Derived datasets are written unconditionally (since 2026-10-13), so they
  match the code after a rerun. Only slow caches are written if absent
  (`_data/bed-summs.rds` in `_R/sample-qc.R`; `allele-freqs-time-crash.rds`
  in legacy `_R/crash-test.R`); delete them to rebuild.
- Contigs are ordered as `factor(contig, levels = paste0("CONTIG", 1:45))`.
- Pool names encode site, generation, and two-digit year, e.g.
  `SN-2-07_S31` = SN, generation 2 (`b`), 2007. Years < 70 are 2000s.
- `.Rprofile` only sets the macOS quartz device size.
- `_R/pool-qc.R` needs the `rrcov` package (installed locally 2026-10-10).
  `poolfstat` 3.1.0 is installed locally too (found 2026-12-10), and
  `cmdstanr` 0.9.0 with CmdStan 2.40.0 (`~/.cmdstan/`, as on the
  cluster) under R 4.6.2 (owner, 2026-12-11; a test model compiled and
  sampled).
- No trailing whitespace in any file written or edited (including script
  outputs; check with `grep -n "[[:space:]]$"`).
- After every prompt, check whether `CLAUDE.md`, `PROJECT_INDEX.md`, and
  `TODO.md` need updating, unless the owner says not to.

# Project index

## Pipeline order

Cluster steps are documented in `_bash/README.md` and each `_bash/*/README.md`;
`_bash/RERUN-CHECKLIST.md` is the step-by-step list for a full rerun, and
`_bash/check-step.sh <folder>/<step>` checks any step's jobs and outputs
(saved output for read mapping, 2026-10-30: `_data/02-bwa-check.txt`).
Job lists (`_bash/samples/`, `_bash/03-select-time/baypass_beta_info.txt`)
are written by `_R/make-job-lists.R`.

1. `_bash/00-basecall/` (cluster, optional; set up 2026-10-14; `02-dorado`
   submitted 2026-10-22):
   `00-setup` (interactive build job: Dorado 0.9.6 + R9.4.1 sup model to
   staging) →
   `01-split-fast5` (330-GB raw-signal archive → 20-file chunks, MD5
   check) → `02-dorado` (GPU, one job per chunk) → `03-combine` (q >= 10
   FASTQ + summary).
   `_bash/00-references/` (cluster, once): `01-mitogenome` (T. gracilentus
   mitogenome from nanopore reads; fails unless COI barcodes match) →
   `02-hologenome` (combined reference: T. gracilentus + 2 *Chironomus* +
   2 Orthocladiinae nuclear genomes, the mitogenome, and COI barcodes of
   trap taxa; fails unless all groups present); `03-silva-db` (SILVA
   Kraken2 database); `04-ont-pi` (SNAPE prior θ; optional).
   `_bash/01-variant-calling/` (cluster): `01-fastp` trim (needed before
   `01-mitogenome`) → `02-bwa` merge overlapping pairs with bbmerge, align
   competitively with `bwa mem` → `03-mpileup` mark duplicates, GATK indel
   realignment, `samtools mpileup` on T. gracilentus contigs; `04-bam-cov`
   (coverage `.bed.gz`); `05-kraken` (Kraken2 on unmapped reads: PlusPF and
   SILVA rRNA; diagnostic). Competitive mapping and Kraken2 added
   2026-10-10; existing outputs mapped to T. gracilentus only. Reference
   steps moved to `00-references/` on 2026-10-13.
2. `_R/tidy-sample-data.R` → `_data/full-sample-info.csv` (pool ID, date,
   lake, site, number of adults, lat/lon).
3. `_R/sample-qc.R`: picks pools with median coverage ≥ 30 (17 of 30 SN time
   pools, 18 spatial pools; lists are in the script). Reason for the cutoff
   is not recorded. The script's report path (`~/_data/trimmed_reports`) is
   stale; reports are now in `~/_data/_tany-time/trimmed/trimmed_reports/`.
4. `_bash/02-allele-freqs/` (cluster; SNAPE helper scripts, now in
   `_bash/bin/`, come from DEST freeze1 and match DESTv3 except
   for uncompressed output and the P(polymorphic) filter in
   `MaskSYNC_snape.py`, which keeps only sites with P ≥ 0.9; DESTv3 masks
   only 0.1 < P < 0.9): `01-snape` (SNAPE-pooled → masked gSYNC; undoes
   softmasking) → `02-npstat`; `03-pool-qc` (per-pool QC metrics) →
   `_R/pool-qc.R` (locally; chooses pools) → `04-combine-syncs` (combines included pools
   into `snape_masked_*` and `count_masked_*` for `time`, `space`, and `all`;
   was `03-combine-snapes` + `04-combine-counts` before 2026-10-09). Since
   2026-10-10 it uses partially masked syncs and keeps sites polymorphic in
   at least one pool; existing outputs required polymorphism in every pool.
   `05-freebayes` calls indels (77 chunks); `06-snp-maxcov` recovers the
   SNP mask's coverage ceilings per pool and contig for masking indels
   (`_R/indel-snp-maxcov.R`) → `_R/indel-combine.R` (indel BayPass inputs).
   Since 2026-10-13, count files assign all reads to the reference in pools
   SNAPE calls confidently monomorphic (P ≤ 0.1).
   BayPass inputs now allow missing data per pool (masked pools → 0 counts).
5. `_R/tidy-pop-abunds.R` → `_data/tany-abundances.csv` (year, generation,
   N, logN = log1p(N)).
6. `_bash/03-select-time/` (cluster):
   - `00-baypass-inputs`: poolfstat filtering, drops SNPs with mean
     reference-allele read proportion outside (0.1, 0.9), writes genotype,
     pool-size, and logN covariate files. 433,360 SNPs in 2025; 528,372-
     1,023,857 by setting in the 2026-11 rerun (18 pools).
   - `01-baypass-init`: Ω (population covariance matrix) on each of 3
     thinned subsamples per setting (since 2026-11-04; a full-set run
     takes ~71 h). Existing Ω is from BayPass 2.31 with 8 threads,
     affected by an Ω-update bug fixed in 2.4 (see `TODO.md`).
   - All three steps run for a grid of missing-data settings
     (`MIN_PROP_POOLS` 0.5, 0.75, 1.0; tags `mp050`/`mp075`/`mp100`;
     0.75 main; since 2026-10-13).
   - `02-check-omegas`: FMD between subsample Ω matrices within each
     setting (diagnostic; PASS/WARN).
   - `03-baypass-beta-indel`: the same model on the two indel sets
     (`03-baypass-beta.sh` with an indel data argument; Ω of SNP mp075
     subsample 1; 100 jobs, 2026-12-10).
   - `03-baypass-beta`: covariate model on each subsample with that
     subsample's Ω (since 2026-11-04; the 2025 runs used Ω from all SNPs);
     results combined locally; 10 runs with different seeds; `-auxmodel`
     with Ising β = 0 (β = 1 dropped 2026-11-04: LD extent unknown); one
     covariate per job (`covariates/`: `hm_logN_6` primary, `logN`,
     `logN_lag1`); 5,000 retained MCMC samples; covariates scaled (3.1
     default). The 2025 runs used Ω from all SNPs, raw logN, β = 0, and
     1,000 samples. Second job list `baypass_beta_env_info.txt` (2026-12-04,
     `_R/env-design.md`): covariates timed by mechanism, mp075 only, 210
     jobs; pools a covariate lacks are dropped by
     `_bash/bin/baypass-drop-pools.sh`.
7. `_R/baypass-check-omegas.R`: FMD distance between the 9 Ω matrices
   from the 2026-11 rerun (`tany_dir("baypass-init")`), within and across
   missing-data settings → `_data/baypass-omega-fmd.csv`. Within settings
   0.22-0.33 (same as `02-check-omegas`); mp050 vs. mp100 0.56-0.64. The
   2025 subsample Ωs disagreed (FMD > 3.7 for subsample 3), so the 2025
   runs used the all-SNP Ω. `_R/baypass-omega-differences.R` →
   `_data/baypass-omega-diffs.txt`: why mp050 and mp100 Ωs differ (the
   read depth of the SNPs each keeps; SN-1-95_S59 contributes most),
   using BayPass inputs in `tany_dir("baypass-inputs")`.
8. `_R/baypass-read-bf.R`: reads the 270 rerun outputs from
   `tany_dir("baypass-beta")`; per SNP, setting, and covariate (subsamples
   stacked), median over 10 runs of the Bayes factor (dB) and of
   |M_Beta| / SD_Beta → `_data/baypass-bf.rds`. Step 5 of
   `_R/baypass-pod-threshold.R` (run with `compare_real <- TRUE`):
   empirical p against the POD null (BF, ties at the ceiling broken by
   z), the null shifted by Δ for P(δ) (`baypass-pdelta-tolerance.R` →
   `_data/baypass-pdelta-shift.csv`), SNPs with median relative depth
   < 0.5 dropped from real data and POD (`baypass-snp-depth.R`), Storey q,
   `beyond_null`, with 2Δ and no shift as sensitivity →
   `_data/baypass-qvalues.rds`. (POD null
   checks: `baypass-pod-diagnose.R`, `baypass-pod-correct.R`,
   `baypass-pod-xtx.R`, `baypass-pod-stat-compare.R`,
   `baypass-pod-spike.R`, `baypass-pdelta-check.R`,
   `baypass-depth-check.R`.)
   `_R/baypass-analysis.R`: candidates at q ≤ 0.10 (flag for q ≤ 0.05;
   q is limited by the POD's size, so BFs are reported instead for now,
   `TODO.md`) →
   `_data/baypass-candidates.rds` (none, 17 pools, 2026-12-01);
   exploratory screen of the regions beyond the null:
   `_R/beyond-null-regions.R`; nearest gene within
   5 kb → `_data/baypass-candidate-genes.rds`. BLASTP against
   *D. melanogaster* UniProt and GO over-representation (`clusterProfiler`)
   still use the 2025 candidates (`candi_funcs_df.rds`).
   `_R/baypass-check-candidates.R` → `_data/baypass-check-candidates.txt`:
   q-value counts, SNPs beyond the null (by runs at the ceiling, grouped
   into regions), and agreement among settings and covariates.
9. `_R/make-time-series-data.R` → `_data/timeseries-data.csv` (candidate SNP
   frequencies × pools, with abundance).
10. `_R/make-time-series-plot.R`: frequency-vs-abundance plots,
    focal genes sox21b and SNF4Aγ → `_plots/focal-freqs.pdf`.
11. Crashes vs. immigration (ABC; design `_R/abc-design.md`, approved
    2026-11-12; main run 2026-11-23): `_R/abc-inputs.R` (2,000 random 10-kb
    windows with ≥ 5,000 unmasked sites in all 18 SN pools; read depths and
    second-allele counts from the per-pool `01-snape` partially masked
    syncs in `tany_dir("snape")`; window choice uses only npstat's
    `length`) → `tany_dir("abc", "abc-inputs.tar.gz")` and
    `_data/abc-inputs.txt` → `_bash/04-diversity/01-abc-sims` (msprime
    simulations and the observed statistics, `_bash/bin/abc-sim.py`,
    `_bash/bin/abc-stats.R`) → `_R/abc-analysis.R` (ABC by random forests,
    `abcrf` 2.0: prior-predictive check, model choice, parameters,
    recovery on held-out simulations, posterior-predictive draws,
    sensitivity → `_data/abc-results.txt`, `_data/abc-*.csv`,
    `_plots/abc-prior-check.pdf`); `_R/abc-misfit.R` (which statistics
    the no-immigration models miss → `_data/abc-misfit.txt`);
    `_R/abc-npstat-check.R` and `_R/abc-error-cluster-check.R` (outside
    checks of the observed rare-allele excess → `_data/abc-npstat-check.txt`,
    `_data/abc-error-cluster-check.txt`); `_R/abc-power-check.R` (power by
    drift size → `_data/abc-power-check.txt`).

## `_R/`

| File | Role |
|---|---|
| `tidy-sample-data.R` | Builds `full-sample-info.csv` from archive and other-lakes sheets |
| `sample-qc.R` | MultiQC + coverage summaries; chooses pools |
| `tidy-pop-abunds.R` | Builds `tany-abundances.csv` |
| `abundance-snks.R` | Abundance from SN + KS summed per generation (`tany-abundances-bysite.csv`, collaborator's file), log(1 + N), compared with the SN-only series and Einarsson et al. 2026's index → `_data/tany-abundances-snks.csv`, `_data/abundance-snks-check.txt` |
| `tidy-freq-data.R` | Biallelic, ≥ 500 bp-thinned SNAPE frequencies with effective sample size → `allele-freqs-time.rds` |
| `snape-helpers.cpp` | Rcpp parsers for SNAPE/count sync strings, distance thinning |
| `crash-test.R` | Legacy: earlier binomial GLMM approach (lme4), superseded by BayPass |
| `data-dir.R` | `tany_dir()`: path in the local data folder (`tany_time/` on lan_images4, else LAN_4TB_SSD; see `CLAUDE.md`) |
| `abc-analysis.R` | ABC by random forests (`abcrf`) on the `04-diversity` simulations: model choice, parameters, recovery, sensitivity → `_data/abc-results.txt`, `_data/abc-*.csv`, `_plots/abc-prior-check.pdf` |
| `pool-excess.R` | Per-pool excess divergence (pool-specific deviation beyond sampling and time) and what it tracks → `_data/pool-excess.txt`, `_plots/pool-excess.pdf` |
| `pool-admixture.R` | f4 tests: are SN pools pulled toward the owner's named lakes (and Mývatn sites in 2019)? → `_data/pool-admixture.txt` |
| `myvatn-site-fst.R` | Pairwise F_ST (Hivert et al. 2018, poolfstat) between Mývatn sites in the same generation (2019; H vs. KS 2011), with SN gen 1 vs. 2 and other-lake pairs for scale → `_data/myvatn-site-fst.{csv,txt}` |
| `myks-19-b-check.R` | Is MyKS-19-B a 7-male pool? Within-pool spectrum vs. pools of 20-80 haplotypes and simulations, mixture fit on 35 pools, divergence profile, DNA yield per male (Box records) → `_data/myks-19-b-check.txt` |
| `ne-model-check.R` | Does drift between SN pools follow trap abundance (Ne ∝ N + m) or time (constant Ne)? NNLS fits of pairwise divergence → `_data/ne-model-check.txt` (`ABUND=snks`: SN + KS abundance → `_data/ne-model-check-snks.txt`) |
| `ne-bound-design.md`, `ne-bound.R` | Lower bound on effective size during the crash generations from pairwise divergence (normal vs. crash drift terms, block bootstrap, placebo timing) → `_data/ne-bound.{txt,csv}`, `_data/ne-bound-const.csv` |
| `plot-connectivity.R` | Talk figure: F_ST between Mývatn sites and Mývatn vs. nearby lakes (2019 pools) → `_plots/connectivity-fst.{pdf,svg}` |
| `plot-dhc1.R` | Talk figure: the Dhc1 SNP's mapped and raw-read frequencies vs. larval abundance and through time → `_plots/dhc1-snp.{pdf,svg}` |
| `dhc1-checks.R` | Post hoc checks of the Dhc1 SNP: association without the small pools and given males per pool; codon change and its place in the protein (BLASTP to fly Dhc1 and human DNAH5) → `_data/dhc1-checks.txt` |
| `dhc1-region.R` | Post hoc: BayPass evidence and pool-frequency correlation of SNPs and indels around the Dhc1 SNP, against random windows → `_data/dhc1-region.txt` |
| `dhc1-haplotype.R` | Post hoc: SNPs whose pool frequencies track the Dhc1 SNP (membership cut from genome-wide pairs), span, haplotype frequency per pool → `_data/dhc1-haplotype.txt`, `_data/dhc1-haplotype-{snps,pools}.csv` |
| `dhc1-magnitude.R` | Post hoc: per-generation change of the Dhc1 SNP between a and b pools of the same year, implied selection coefficient, logN slope with cohort → `_data/dhc1-magnitude.txt` |
| `dhc1-unmasked-extract.sh` | Extracts CONTIG39 ± 50 kb of the Dhc1 SNP from the 17 SN pools' unmasked SNAPE syncs → `tany_dir("dhc1-unmasked")` |
| `dhc1-unmasked.R` | Variants dropped by SNAPE's mask or the BayPass filters near the Dhc1 SNP: linkage to it, and depth tracking its frequency → `_data/dhc1-unmasked.txt` |
| `dhc1-insertion-reads.sh` | Collects read pairs from the Dhc1 SNP ± 1.6 kb and the +5.6 kb SNP cluster from the 17 SN pools' trimmed reads → `tany_dir("dhc1-reads")` |
| `locus-settings.R` | Settings of the single-locus checks (`dhc1-haplotype.R`, `dhc1-unmasked.R`, `dhc1-insertion.R` and their extraction scripts): `locus_name` `dhc1` (default) or `c39_362`; outputs `_data/<locus>-*` |
| `c39-cg3823-notes.md` | Notes on whether the CONTIG39 ~3.62 Mb genes (CG3823 relatives) could affect reproduction: evidence, hypotheses, references |
| `c39-expression.R`, `.sh` | Expression of the 19 CG3823-related genes in the adult (male) and juvenile RNA-seq, vs. 1,000 random genes; counts in `tany_dir("c39-expression")` → `_data/c39-expression.{txt,csv}` |
| `chironomid-expr.R`, `-download.sh`, `-count.sh` | Counterparts of g_7010-7012 in Polypedilum vanderplanki and Chironomus dilutus RNA-seq by sex and stage; reads (ENA) and counts in `tany_dir("chironomid-expr")` → `_data/chironomid-expr.{txt,csv}` |
| `chironomid-sra-search.R` | All chironomid RNA libraries in NCBI's SRA → `_data/chironomid-sra.csv` |
| `n21-evidence-regions.R`, `-genes.R`, `-summary.R`, `-report.R` (`.html.in`, `n21-evidence-notes.json`) | All 21-pool SNP and indel regions >= 30 dB, grouped, with repeat and raw-read checks (`N21_EVIDENCE=1 Rscript _R/n21-snp-raw-reads.R`), genes, evidence, and hypotheses → `_data/n21-evidence*.{csv,txt}`, `_plots/n21-evidence-report.html` (artifact "Best-supported abundance regions"). Run in that order; notes are hand-written |
| `n21-other-regions.R` | All checks of the top 21-pool SNPs in one table, with nearby high-BF SNPs and indels → `_data/n21-other-regions.txt` |
| `c39-genes-n21.R` | Adult-abundance signal per gene at CONTIG39 ~3.62 Mb, 21 pools → `_data/c39-genes-n21.txt` |
| `c39-agam-orthologs.sh` | Best A. gambiae matches of the CONTIG39 ~3.62 Mb cluster (UniProt proteome in `_data/uniprot/`, git-ignored), reverse matches, and OrthoFinder groups → `_data/c39-agam-orthologs.txt` |
| `c39-papa-expression.R` | AGAP002835 and its Anopheles orthologs in reproductive tissue vs. carcass (Papa et al. 2017) and accessory glands vs. testes (Izquierdo et al. 2019), tables in `tany_dir("anopheles-expression")` → `_data/c39-papa-expression.txt` |
| `c39-cg3823-blast.sh` | The CONTIG39 ~3.62 Mb gene cluster vs. fly CG3823 and A. gambiae AGAP002835 → `_data/c39-cg3823-blast.txt` |
| `c39-junction.R` | Non-reference read ends at CONTIG39 ~3.62 Mb (21 pools): tails at the break and rejoin points, consensus, BLASTN against the reference stretch and the assembly → `_data/c39-junction.txt` |
| `c45-gap-blast.R` | CONTIG45 ~3.16 Mb gene-free stretch: BLASTX against fly and T. gracilentus proteins, copies in its own genome, conservation in 9 chironomids and Culicoides → `_data/c45-gap-blast.txt`, `_data/c45-gap-blast-hsps.csv` |
| `c45-gap-repeat.R` | Copies of the sequence around the CONTIG45 ~3.16 Mb SNPs within the stretch (tandem repeat) → `_data/c45-gap-repeat.txt` |
| `c45-gap-rna-reads.sh` | Collects adult and larval RNA-seq pairs from CONTIG45:3,139,000-3,197,000 → `tany_dir("c45-gap-rna")` |
| `c45-gap.R` | Transcription of the CONTIG45 stretch: placement by genome-unique 31-mers, 200-bp coverage, splice junctions vs. annotated introns → `_data/c45-gap-rna.txt`, `_data/c45-gap-rna-bins.csv` |
| `baypass-n21-report-data.R` | Data and page of the 21-pool SNP report (`baypass-n21-report.html.in`) → `_data/baypass-n21-report.json`, `_data/baypass-n21-top-genes.csv`, `_plots/baypass-n21-report.html` (claude.ai artifact "BayPass 21-pool scan") |
| `dhc1-insertion.R` | Insertion check at the Dhc1 SNP: clipped-read junctions, orphan mates, small indels vs. the SNP's frequency → `_data/dhc1-insertion.txt` |
| `dhc1-pair-null.R` | The Dhc1 SNP's a → b changes against all SNPs of similar frequency → `_data/dhc1-pair-null.txt` |
| `plot-ne-crash.R` | Talk figure: SN + KS abundance with crash generations shaded, above effective size through the crashes (`_data/ne-bound.csv`) → `_plots/ne-crash.{pdf,svg}` |
| `cumulative-covariate-check.R` | For a constant-s trajectory model: abundance at t vs. its cumulative sum at the sampled generations, collinearity with time, larval vs. mating timing → `_data/cumulative-covariate-check.txt` |
| `plot-pool-abundance.R` | SN trap log(1 + N) by generation, 1977-2015, with the 17 SN pools (filled) and the 5 non-SN pools predicted to pass QC (open) → `_plots/pool-abundance.pdf` (`ABUND=snks`: SN + KS, 1977-2023 → `_plots/pool-abundance-snks.pdf`) |
| `pool-relatedness.R` | Do high-excess pools carry related individuals? Correlation of per-SNP deviations by distance → `_data/pool-relatedness.txt`, `_plots/pool-relatedness.pdf` |
| `abc-misfit.R` | Observed statistics outside the central 98% of the no-immigration models (M1, M4), with each model's quantile → `_data/abc-misfit.txt` |
| `abc-npstat-check.R` | ABC observed π, θ_W, π / θ_W − 1 vs. npstat (SNAPE SNPs only) in the 2,000 ABC windows; SNAPE call share and rare share of the ABC's segregating sites → `_data/abc-npstat-check.txt` |
| `abc-power-check.R` | Simulations only: M1 vs. M4 detection by total drift over the sampled span, with and without F_ST drift-fit statistics → `_data/abc-power-check.txt` |
| `abc-error-cluster-check.R` | Third/fourth-base reads at >= 2 per site vs. the ABC's independent-error model, and their recurrence across pools → `_data/abc-error-cluster-check.txt` |
| `abc-inputs.R` | ABC inputs: pools, trap counts, 2,000 windows, read depths, observed second-allele counts → `tany_dir("abc")`, checks in `_data/abc-inputs.txt` |
| `timeseries-design.md` | Design (draft, 2026-12-11) of a Stan trajectory model: constant s per unit of a covariate, frequencies following its cumulative sum, per-SNP trend, one Ne, per-pool excess noise; simulation recovery study before real data |
| `abc-design.md` | Design of the ABC test of crashes vs. crashes plus immigration (models, priors, statistics, decision rule); approved by the owner 2026-11-12, before any diversity result was read |
| `baypass-format.R` | Local precursor to `00-baypass-inputs.sh` |
| `baypass-utils.R` | BayPass v3.1 R utilities (`simulate.baypass`, `fmd.dist`, `concatenate_res`, …) with local `concatenate_res` edits |
| `baypass-check-omegas.R` | Ω consistency across subsamples |
| `baypass-omega-differences.R` | Why Ω differs among missing-data settings → `_data/baypass-omega-diffs.txt` |
| `baypass-pod-diagnose.R` | Why the POD Ω re-estimate differs from its source: simulation-only divergence check → `_data/baypass-pod-diagnose.txt` |
| `baypass-pod-correct.R` | Test of a bias-corrected POD Ω (100,000-SNP test PODs; inputs and results) → `_data/baypass-pod-correct.txt` |
| `baypass-pod-stat-compare.R` | Null-only comparison of median BF vs. median abs(M_Beta)/SD_Beta on the PODs (resolution, run-to-run stability, agreement) → `_data/baypass-pod-stat-compare.txt` |
| `baypass-pod-spike.R` | Power test of those statistics on a POD with spiked-in associations (inputs and results) → `_data/baypass-pod-spike.txt` |
| `baypass-pod-gpd-z.R` | Sensitivity (added after the main results): GPD tail fit to the POD null of median z, q-values where it works → `_data/baypass-pod-gpd-z.txt`, `_data/baypass-pod-gpd-z.csv`, `_plots/baypass-pod-gpd-z-qq.pdf` |
| `contig18-locus.R` | Exploratory look at the CONTIG18:373.1-kb locus (below threshold): nearby BayPass statistics, SNP density, read counts and depth, association, genes → `_data/contig18-locus.txt`, `_plots/contig18-locus.pdf` |
| `contig18-flank.R`, `contig18-raw-assoc.R`, `contig18-indel.R`, `contig18-haplotype.R` | CONTIG18 indel haplotype: reads anchored at the locus, raw vs. mapped association, gene/repeat context and A vs. B alignment, BLAST against assemblies → `_data/contig18-*.txt` |
| `baypass-read-bf.R` | Reads the 270 covariate runs: per-SNP median BF and abs(M_Beta)/SD_Beta → `_data/baypass-bf.rds`; with `bf_set <- "env"`, the 210 runs of `env-design.md` → `_data/baypass-bf-env.rds`; with `bf_set <- "n21"`, the 60 21-pool runs → `_data/baypass-bf-n21.rds` (git-ignored) |
| `baypass-pdelta-check.R` | Real vs. POD P(delta) (does the POD null hold for the real data?) → `_data/baypass-pdelta-check.txt` |
| `beyond-null-regions.R` | Exploratory screen of the regions beyond the POD null in mp050 or mp075: BayPass statistics, read depth, haplotype, association, SNP density, genes, diversity, artifact flags → `_data/beyond-null-regions.{txt,csv}`, `_plots/beyond-null-regions.pdf` |
| `baypass-snp-depth.R` | Median relative read depth of every real and POD BayPass SNP, for the low-depth filter in step 5 of `baypass-pod-threshold.R` → `_data/baypass-snp-depth.rds`, `tany_dir("baypass-pod", "pod-rel-depth.rds")`; with `depth_set <- "n21"`, the 21-pool SNPs (no POD) → `_data/baypass-snp-depth-n21.rds` |
| `baypass-depth-overdispersion.R` | XtX and between-pool frequency variance of real vs. POD SNPs by read-depth bin → `_data/baypass-depth-overdispersion.txt` |
| `cnv-depth-screen.R` | Copy-number screen: 1-kb window read depth (GC-corrected) vs. covariates across the 17 SN pools, Efron's empirical null (`locfdr`) → `_data/cnv-depth-screen.{txt,csv}`, `_plots/cnv-depth-screen.pdf` (window cache `_data/cnv-windows/`, local) |
| `cnv-contig32.R` | Fine-scale depth, copy-number ratio, context, and BLAST of the one copy-number candidate (CONTIG32:1,001,000-1,003,000) → `_data/cnv-contig32.txt`, `_plots/cnv-contig32.pdf` |
| `indel-design.md` | Design for testing indels for association (structural-variant option 2); test chunk reviewed, other 76 chunks submitted 2026-12-04; indels as one set |
| `sv-design.md` | Design (draft, 2026-12-18; not started) for structural-variant association (option 3): remapping without split-read or MAPQ filtering, Delly calls, per-pool read counts, BayPass |
| `regions-raw-reads.R` | Raw-read allele counts (anchored reads, no mapping) at the 8 unflagged regions beyond the null, vs. mapped counts; 17 SN and 18 spatial pools → `_data/regions-raw-reads.{txt,csv}` (read cache `_data/regions-reads/`, local) |
| `regions-context.R` | Gene features, repeats, BLAST of both haplotypes to all assemblies, nanopore genotype, and GO terms (T. gracilentus annotation and D. melanogaster BLASTP hits) for the 8 regions → `_data/regions-context.txt`, `_data/regions-go.csv` |
| `freebayes-test-chunk.R` | Review of the freebayes test chunk (CONTIG45_002): record types, duplicates from splitting, lengths, repeats, homopolymers, SN depth, counts passing the design's per-indel filters, genome-scale projection → `_data/freebayes-test-chunk.txt` |
| `sexsel-design.md` | Design of the gene-set test of density-dependent sexual selection (male- and female-fertility, rival-exposure, and bristle-shaft sets; circular permutation; `logN` as negative control); approved by the owner 2026-12-04 |
| `neurocyto-design.md` | Design (draft, 2026-12-17) of a gene-set test for neural and cytoskeletal genes with `logN_larval1`: FlyBase GO sets via best hits, RNA-splicing control, prompting regions excluded, shift and top-1% scores, circular permutation |
| `balsel-design.md` | Design (draft, 2026-12-17): are abundance-tracking SNPs in windows with signatures of long-term balancing selection (π, Tajima's D) more than matched SNPs? 1-kb windows centred on each SNP (θ_π) primary |
| `kraken-crash-design.md` | Design (approved 2026-12-18; section 8 added 2026-12-19): do parasite or microbe reads (Kraken2) predict the next generation's change in abundance beyond current abundance? Exploratory |
| `kraken-crash.R` | That analysis: parasite groups and PlusPF genera (reads per million total) vs. the next generation's change in log(1 + N), given current abundance; Freedman–Lane permutation; figures for taxa near significance → `_data/kraken-crash.{txt,csv}`, `_plots/kraken-crash-<taxon>.{pdf,svg}`, and the same test without the abundance term as a sensitivity (`c_nologN`, `p_nologN`); also load per midge vs. current abundance (design section 8; `test == "load"` rows, `_plots/kraken-load-<taxon>.{pdf,svg}`) |
| `kraken-load-check.R` | Post hoc checks of the load test: males per pool (confounded with abundance), DNA yield, preservative era, sign of slopes across genera → `_data/kraken-load-check.txt` |
| `dna-yields.R` | Per-pool DNA extraction yields from the Box PicoGreen sheet → `_data/dna-yields.csv` |
| `balsel-diversity.R` | θ_π, θ_W, and their ratio in 1-kb windows centred on every BayPass SNP, per pool (17 SN, 18 spatial), from SNAPE counts; per-pool caches in `tany_dir("balsel")` → `_data/balsel-diversity.{rds,txt}` |
| `balsel-test.R` | Balancing-selection test (`balsel-design.md`): top-SNP windows vs. controls matched on frequency, depth, and pools with data; all covariates, settings, pool sets → `_data/balsel-test.{txt,csv}`, cache `_data/balsel-snp-freq.rds` |
| `balsel-bf-gradient.R` | Follow-up, descriptive: BayPass BF vs. 1-kb window θ_π over all SNPs, 5 single-generation covariates, by θ_π decile and within frequency × depth strata → `_data/balsel-bf-gradient.txt` |
| `top10-category-check.R` | How often the genes of the 10 top `logN_larval1` regions would include as many neural or cytoskeletal genes (FlyBase GO) by chance: random genes and circular permutation of the SNP statistics → `_data/top10-category-check.txt` |
| `sexsel-orthologs.R` | Best D. melanogaster BLASTP hit of each T. gracilentus gene (longest protein per gene; reciprocal best hits flagged) → `_data/sexsel-orthologs.{csv,txt}` (BLAST outputs cached in `~/_data/_tany-time/blast/sexsel/`) |
| `sexsel-gene-sets.R` | Male- and female-fertility sets (FlyBase allele phenotypes) and bristle-shaft sets (2009 notum RNAi screen), base rate, genes with SNPs → `_data/sexsel-gene-sets.{csv,txt}` (inputs in `~/_data/flybase/`) |
| `sexsel-geneset-test.R` | Circular-permutation gene-set test of the sets against BayPass empirical p, all settings, covariates, and subsamples; null and power checks → `_data/sexsel-geneset-test.{csv,txt}` |
| `sexsel-covariates.R` | Confound check: abundance covariates vs. water-temperature and δ13C anomalies over the same generations, 17 SN pools (Dryad data of Botsch et al., copied verbatim to `_data/midge-size-dryad.csv`) → `_data/sexsel-covariates.txt` |
| `env-covariate-check.R` | Candidate environmental BayPass covariates from Botsch et al. 2024 (water temperature, δ13C, cohort, time trend; same generation, lag 1, 6-generation mean): missingness, correlations with each other and the abundance covariates, VIFs of candidate joint models, 17 SN pools → `_data/env-covariate-check.txt` |
| `abundance-averaging-check.R` | `hm_logN_6` vs. other summaries of abundance before each pool (arithmetic mean and minimum of log(1 + N) over t−6..t−1, exponentially weighted means, `logN`, `logN_lag1`), 17 SN pools → `_data/abundance-averaging-check.txt` |
| `env-window-check.R` | Autocorrelation of log(1 + N), water-temperature anomaly, and δ13C anomaly (lags 1–12 generations, 1977–2015) and abundance of generations missing δ13C, for choosing covariate windows → `_data/env-window-check.txt` |
| `baypass-env-report-data.R` | Data for the report page (sources `baypass-env-summary.R`; adds the genome positions of each covariate's top 50 SNPs) → `_data/baypass-env-report.json`, and the page `_plots/baypass-env-report.html` from the template `baypass-env-report.html.in` (published as a private claude.ai artifact, 2026-12-08) |
| `baypass-env-top-genes.R` | Genes at each covariate's top 10 regions (overlapping, or nearest within 10 kb) with their best D. melanogaster BLASTP hit (`_data/sexsel-orthologs.csv`) and current FlyBase gene (FB2026_03) → `_data/baypass-env-top-genes.csv`; shown in the report page, not used to rank genes; with `top_regions_file`/`top_genes_file` set, the same for the indel regions |
| `baypass-n21-summary.R` | Median BFs of the 21-pool runs (SN + KS abundance, `mp075n21`; no POD): distributions beside the 17-pool `logN`/`logN_lag1` and their POD null, top 10 regions, the 2026-11 beyond-null regions, the Dhc1 SNP, and agreement with 17 pools → `_data/baypass-n21-summary.txt`, `_data/baypass-n21-top-regions.csv` |
| `baypass-env-summary.R` | Median BFs of the covariates timed by mechanism (mp075; no POD): distributions beside the 2026-11 covariates and their POD null, top 10 regions per covariate, and the 16 beyond-null regions' BFs; depth filter ≥ 0.5 → `_data/baypass-env-summary.txt`, `_data/baypass-env-top-regions.csv`, `_data/baypass-env-beyond-null.csv` |
| `indel-snp-maxcov.R` | SNP-mask coverage ceiling per SN pool and contig, from `06-snp-maxcov` (`tany_dir("snp-maxcov")`), checked against the mask's 95th-percentile rule → `_data/indel-snp-maxcov.csv`, `_data/indel-snp-maxcov.txt` |
| `indel-combine.R` | Indel BayPass inputs, 17 SN pools, mp075 (`indel-design.md` step 2 and decisions 6-9): pool masks from SNP coverage ceilings, one allele per position, repeats, >= 2 reads in >= 2 pools, missing data, SNP frequency filter, relative depth, 5-bp rule; homopolymer set split off → `tany_dir("indels")`, `_data/indel-combine.txt` |
| `indel-raw-reads.R` | Raw-read check of the top indels (`indel-design.md` step 6): reads anchored on unique 20-mers either side of each indel, from each pool's trimmed reads, called indel / reference / other by edit distance, vs. mapped frequencies and the covariate; caches reads in `_data/indel-reads/` → `_data/indel-raw-reads.{txt,csv}`, `_data/indel-raw-reads-summary.csv` |
| `baypass-indel-report-data.R` | Data for the indel report page (sources `baypass-indel-bf.R` and `baypass-env-top-genes.R` on the indel regions; adds the raw-read check) → `_data/baypass-indel-report.json`, `_data/baypass-indel-top-genes.csv`, and the page `_plots/baypass-indel-report.html` from `baypass-indel-report.html.in` (private claude.ai artifact, 2026-12-16) |
| `indel-raw-other-n21.R` | Post hoc: read sequences at anchors where the 21-pool raw-read check disagrees with mapping (sources `indel-raw-reads.R` with `pool_set <- "n21"`, which writes `_data/indel-raw-reads-n21*`) → `_data/indel-raw-other-n21.txt` |
| `n21-top-snps.R` | The 17 SNPs of the two checks below (top 21-pool SNPs passing the repeat screen, plus Dhc1) and a loader for the 21-pool BayPass inputs; sourced by them |
| `n21-snp-raw-reads.R` | Raw-read check of those SNPs in the 21 pools → `_data/n21-snp-raw-reads.{txt,csv}`, `_data/n21-snp-raw-reads-pools.csv` |
| `n21-haplotypes.R` | Linkage check of those SNPs, with 1,000 random SNPs for comparison → `_data/n21-haplotypes.{txt,csv}`, `_data/n21-haplotypes-linked.csv` |
| `n21-repeat-screen.R` | Copies elsewhere in the assembly of the sequence around the top 21-pool SNPs and indels, vs. random ones → `_data/n21-repeat-screen.{txt,csv}`, `_data/n21-repeat-screen-regions.csv` (read by `baypass-n21-report-data.R`) |
| `baypass-n21-indel-report-data.R` | Data and page of the 21-pool indel report (`baypass-n21-indel-report.html.in`): BF distributions, raw-read check, repeat flags, top regions and genes → `_data/baypass-n21-indel-report.json`, `_data/baypass-n21-indel-top-genes.csv`, `_plots/baypass-n21-indel-report.html` (claude.ai artifact "BayPass 21-pool indel scan") |
| `baypass-n21-indel-summary.R` | Median BFs of the 21-pool indel runs (no null): run checks, distributions beside the 17-pool indels and 21-pool SNPs, top regions, agreement with 17 pools, and the CONTIG39 ~3.62 Mb haplotype's indels → `_data/baypass-n21-indel-summary.txt`, `_data/baypass-n21-indel-top-regions.csv`, `_data/baypass-bf-indel-n21.rds` (git-ignored) |
| `baypass-indel-bf.R` | Median BFs of the indel BayPass runs (both sets, mp075, single-generation covariates; no POD): per-run P(δ), distributions beside the SNPs' for the same covariates, by indel length, top 10 regions per set and covariate, and indel BFs near the 16 SNP beyond-null regions → `_data/baypass-bf-indel.rds`, `_data/baypass-indel-summary.txt`, `_data/baypass-indel-top-regions.csv` |
| `env-design.md` | Design of covariate timing by mechanism (decisions 2026-12-04): arithmetic-mean abundance windows ending at t−1 (adult) or t (larval), water temperature, δ13C, and cohort, each its own scan at w = 1 and 6, mp075 only; BF-only reporting without PODs |
| `baypass-depth-check.R` | Share of low-depth SNPs among the top real vs. POD SNPs by BF → `_data/baypass-depth-check.txt` |
| `baypass-pdelta-tolerance.R` | Predicted shift of null BFs from the real vs. POD P(delta) difference, check of that mechanism, and its effect on the POD tail → `_data/baypass-pdelta-tolerance.txt`, and the per-pair shift Δ used in step 5 of `baypass-pod-threshold.R` → `_data/baypass-pdelta-shift.csv` |
| `baypass-pod-xtx.R` | POD vs. real XtX under the same Ω (dispersion check of the POD null) → `_data/baypass-pod-xtx.txt` |
| `baypass-pod-inputs.R` | Simulates PODs (null SNPs) per setting for BF cutoff calibration → `tany_dir("baypass-pod")`, checks in `_data/baypass-pod-inputs.txt` |
| `baypass-pod-threshold.R` | From `04-baypass-pod`: null BF quantiles, expected false positives per cutoff, GPD tail fit (sensitivity), and, with `compare_real <- TRUE`, Storey's q-values for the real SNPs → `_data/baypass-pod-threshold.txt`, `_data/baypass-pod-{null,gpd}.csv`, `_data/baypass-qvalues.rds`, `_plots/baypass-pod-gpd-qq.pdf` |
| `baypass-analysis.R` | Candidate SNPs, gene matching, BLAST, enrichment |
| `baypass-check-candidates.R` | Per setting x covariate: candidates, run consistency, BF ceiling, overlap among settings and covariates (from `baypass-bf.rds`) → `_data/baypass-check-candidates.txt` |
| `make-time-series-data.R` | Builds `timeseries-data.csv` |
| `make-time-series-plot.R` | Candidate frequency vs. abundance plots |
| `make-job-lists.R` | Writes HTCondor job lists in `_bash/samples/` (all pools, candidate pools, coverage-30 sets), `_bash/03-select-time/` (BayPass; reproduces the 2025 seeds), and `_bash/04-diversity/abc_info.txt` (ABC simulation batches; `abc_split.txt`, batches rerun in parts: all `older` M5 and `older` batches held at the 72-h limit, rounds 1-6), and `_bash/02-allele-freqs/freebayes_regions.txt` and `_bash/samples/indel-pools.txt` (indel calling) |
| `pool-qc.R` | Chooses time-series pools from `03-pool-qc` metrics: missing-data limit (0.5), then ROBPCA (`alpha = 0.5`) outlier rule with bootstrap-calibrated threshold (blind to abundance and allele frequencies); spatial pools all included → `_bash/samples/{time,space}-pools.txt`, `_data/pool-qc.csv`, `_data/pool-qc-sensitivity.csv`, `_plots/pool-qc-time.pdf`; needs `rrcov` |
| `baypass-covariates.R` | BayPass covariate (`.txt`) and pool-mask (`.pools`) files: `hm_logN_6`, `logN`, `logN_lag1` (2026-11 rerun) and `logN_adult6`, `logN_larval6`, `wtemp_1`, `wtemp_6`, `d13C_1` (16 pools), `d13C_6`, `cohort` (`env-design.md`) → `_bash/03-select-time/covariates/`, `_data/baypass-covariates.csv` |
| `baypass-covariates-n21.R` | Covariate files for the 21-pool runs (tag `mp075n21`; `samples/trajectory-pools.txt` order): `logN_snks` (t) and `logN_lag1_snks` (t − 1, without KS-1-77) from SN + KS abundance → `_bash/03-select-time/covariates/`, `_data/baypass-covariates-n21.csv` |
| `crash-covariate-drafts.R` | Draft crash covariates for BayPass from abundances only (generations since crash, recovery phase, harmonic-mean logN over the preceding 6 or 10 generations; crash = N < 100), with offset sensitivity → `_data/crash-covariate-drafts.{csv,txt}` |
| `nonsn-pool-checks.R` | Contamination and pool-size checks of the 5 non-SN pools vs. the 17 SN pools: Kraken non-midge reads, mitochondrial index of other trap taxa, mixture fit, sampling-corrected divergence (Δ), per-SNP deviation from the SN mean; counts from the SNAPE archives cached in `tany_dir("nonsn-checks")` → `_data/nonsn-pool-checks.txt`, `_data/nonsn-pool-checks.csv` |
| `nonsn-degradation-check.R` | Is KS-1-77's noise from DNA degradation? fastp insert-size estimates (share of short fragments) of the 22 pools vs. their divergence from the SN pools → `_data/nonsn-degradation-check.txt` |
| `timeseries-pool-excess.R` | Excess noise e_j of the 21 trajectory pools by pairwise-divergence fit (non-SN values for the simulation) → `_data/timeseries-pool-excess.{txt,csv}` |
| `timeseries-sim-inputs.R` | Builds the simulation inputs `tany_dir("tsim", "tsim-inputs.tar.gz")` (pools, true e_j, drift, depths, mean frequencies) → `_data/timeseries-sim-inputs.txt` |
| `timeseries-sim-summary.R` | Summary of the simulation study (`_bash/05-trajectory/`): stage-1 recovery, diagnostics, null cutoffs, false-positive rates, power, mixture calibration → `_data/timeseries-sim-summary.{txt,csv}` |
| `timeseries-sim-freqbin.R` | Simulation study: false-positive rate by minor-allele frequency bin and by pools with data, and with cutoffs per frequency bin; power with both cutoffs → `_data/timeseries-sim-freqbin.txt` |
| `timeseries-sim-ashr-check.R` | Simulation study, diagnostic: `ashr` mixture with the SD of s scaled by the null's z SD (current), the true s = 0 z SD (overall and by frequency bin), or not at all: pi0, calls, lfdr calibration → `_data/timeseries-sim-ashr-check.txt` |
| `timeseries-prior-check.R` | Prior predictive check of the trajectory model at the 21 pools' generations → `_data/timeseries-prior-check.txt`, `_plots/timeseries-prior-check.pdf` |
| `pool-spectrum-check.R` | Few individuals dominating vs. read errors: within-pool share of rare variants at depth 30-60 for the 22 pools and simulated pools of 7-80 haplotypes, vs. divergence from the SN pools; per-pool tables cached in `tany_dir("nonsn-checks", "spectra")` → `_data/pool-spectrum-check.txt` |
| `pool-qc-extra.R` | QC of the 5 non-SN Mývatn pools (`time-pools-extra.txt`) by `pool-qc.R`'s rule refitted to them plus the 30 SN candidates (`POOL_QC_EXTRA`); the refit decides only the new pools, SN pools keep their current decisions (the refit's are reported as `include_refit`); writes no pool list → `_data/pool-qc-extra.csv`, `_plots/pool-qc-time-extra.pdf`; needs `pool-qc-extra.tar` (`03-pool-qc-extra`) |
| `pool-qc-add-sim.R` | Does adding good pools make the QC rule drop SN pools? Adds 5 stand-in pools drawn from the passing SN pools' metrics (as they vary, and SD x 2), reruns `pool-qc.R`'s rule 20 times each → `_data/pool-qc-add-sim.txt`, `_data/pool-qc-add-sim.csv` |
| `pool-qc-diagnose.R` | Why the first pool-QC run kept degraded time pools: counts extreme pools per metric and refits ROBPCA with `alpha = 0.5` (diagnostic; doesn't change the lists) → `_data/pool-qc-diagnose.txt` |
| `pool-qc-rule-sim-alpha.R` | Calibrated ROBPCA rule at `alpha` 0.75 vs. 0.5 on clean, planted, and heavily contaminated (30% outliers) simulated data, n = 21 and 30 → `_data/pool-qc-rule-sim-alpha.csv` |
| `pool-qc-rule-sim.R` | Simulates false-positive and detection rates of outlier-rule variants on clean and planted data → `_data/pool-qc-rule-sim.csv`, `_data/pool-qc-rule-sim-calibrated.csv` |
| `coverage-cutoff-check.R` | Per-pool coverage, duplication, and GC for SN pools with abundance → `_data/coverage-cutoff-check.csv` |
| `get-mito-refs.R` | Fetches T. gracilentus mitochondrial bait/COI and trap-taxon COI barcodes from NCBI → `_bash/references/*.fasta`, `_data/coi-barcode-selection.csv` |
| `kraken-summary.R` | Summarizes Kraken2 reports of unmapped reads (`01-variant-calling/05-kraken`): PlusPF composition (bacteria, fungi, human, etc.; top genera; plot) and SILVA parasite groups per million unmapped and per million total reads (top non-insect eukaryotes) → `_data/kraken-groups.csv`, `_data/kraken-top-genera.csv`, `_plots/kraken-groups.pdf`, `_data/kraken-silva-groups.csv`, `_data/kraken-silva-top-eukaryotes.csv`; first run 2026-10-30 (reports not kept locally) |
| `mito-contam.R` | Per-pool mitochondrial contamination index per trap taxon from `02-bwa` read counts → `_data/mito-contam.csv`; not yet run |
| `get-other-mitogenomes.R` | Fetch NCBI mitogenomes for the hologenome species whose assemblies lack one → `_bash/references/other-mitogenomes.fasta`, `_data/other-mitogenomes.csv` |
| `mito-contig-sites.R` | Sites on CONTIG34 (the assembly's mitochondrial contig) in the time-series allele frequencies and candidates → `_data/mito-contig-sites.txt` |
| `review-checks.R` | Checks of the 2026-10 code-review claims (polarity, shared direction, 1997 dependence, per-run counts, crash sampling) → `_data/review-checks.txt` |

## `_data/`

Tracked CSVs (column descriptions for the two sample sheets are in
`_data/README.md`):

- `tany-from-archive.csv`, `tany-other-lakes.csv`,
  `tany-other-lakes-gps.csv`, `trap_locations.csv`, `biotech_ids.csv` — raw
  sample records.
- `full-sample-info.csv` — combined sample table.
- `chironomid-abundances.csv` → `tany-abundances.csv` — emergence abundance
  by year and generation (SN only, through 2015; being replaced, below).
- `tany-abundances-bysite.csv` — *T. gracilentus* counts per trap and
  generation, 1977-2023 (collaborator's file, 2026-12-16; better
  curated); `tany-abundances-snks.csv` — SN + KS summed (owner's choice,
  2026-12-16).
- `timeseries-data.csv` — 33 SNPs × 17 pools = 561 rows; columns described at
  the end of `make-time-series-data.R`.
- `dna-yields.csv` — per-pool DNA extraction yields (PicoGreen, MAIN round,
  August 2021), from the Box records via `_R/dna-yields.R` (2026-12-19).
- `uniprot/` — UniProt FASTA and region tables for D. melanogaster Dhc1
  isoform F (A0A0B4K648) and human DNAH5 (Q8TE73), downloaded 2026-12-19
  from rest.uniprot.org; read by `_R/dhc1-checks.R`.

Local-only (`.rds`, git-ignored): `bed-summs.rds`, `allele-freqs-time.rds`,
`allele-freqs-time-crash.rds`, `crash-mod{1,3}-cV.rds`, `candi_df.rds`,
`candi_funcs_df.rds` (2025 candidates; no longer written by any script,
still read by the BLAST section and the time-series scripts),
`baypass-bf.rds`, `baypass-candidates.rds`, `baypass-candidate-genes.rds`
(2026 rerun), `goall_map.rds`.

## Current numbers

Exploratory finding (closed 2026-11-21; not a candidate): CONTIG18
~373.1 kb holds an old, ~15%-divergent intronic allele of an LRR gene at
intermediate frequency in every pool across Iceland; mapping undercounts
it and inflated its BayPass evidence ~13x (`_R/contig18-*.R` →
`_data/contig18-*.txt`; summary in `TODO.md`).

2025 runs, from the 2025 version of `_R/baypass-check-candidates.R`
(`_data/baypass-check-candidates.txt`, run 2026-10-09; overwritten when the
2026 version runs):

- 433,360 SNPs tested; 33 candidates (median ≥ 30 dB); saved
  `candi_df.rds` matches.
- Each candidate passes 30 dB in only 5–7 of 10 runs (12, 15, and 6 SNPs
  respectively).
- Maximum Bayes factor in any run is 52.96 dB, shared by the top
  candidates. This is a ceiling: it occurs when a SNP's posterior inclusion
  probability is 1.0 in all 1,000 retained MCMC samples
  (`tany-beta0-run1_summary_betai.out.gz`).

From `_R/review-checks.R` → `_data/review-checks.txt` (run 2026-10-09):

- `freq` in `timeseries-data.csv` tracks the BayPass reference allele at 17
  candidates and the alternative allele at 16; it is not a consistent allele.
- Coded by the allele rarer on average across pools, 33 of 33 candidates have
  that allele more common at low abundance; 52.3% of 100,000 random SNPs do
  (binomial P = 5e-10).
- Without the two 1997 pools (lowest and third-lowest logN), median
  |Pearson r| of candidates with logN drops from 0.58 to 0.27; 6 of 33 stay
  nominally significant (n = 15).
- Single runs give 178–235 SNPs ≥ 30 dB; 1,304 distinct SNPs pass in at
  least one run.
- 0.35% of random SNPs have |r| > 0.7 with logN vs. 0.18% expected for
  independent tests.
- 13 of 30 sequenced SN pools fail the coverage cutoff, including 1988a
  (N = 76). Minimum N among used pools is 246; 17 generations in 1977–2015
  had N < 100.

From `_data/candi_funcs_df.rds`: 26 of 33 candidates fall inside or within
5 kb of a gene (24 unique genes); 8 unique *D. melanogaster* UniProt best hits
at e < 1e-4 (listed with annotations in `baypass-analysis.R`).

## `_bash/tests/`

ABC checks (R; results in `_data/`): `abc-stats-check.R` (statistics on
pools with known diversity: π and θ_W recover θ; temporal F with no drift
by site rule → `_data/abc-stats-check.txt`) and `abc-sim-check.R`
(simulator and statistics with fixed parameters: constant size, a size
drop, immigration, sequencing error → `_data/abc-sim-check.txt`; needs a
python with msprime in `ABC_PYTHON`); `abc-older-check.R` (the `older`
variant: pre-1977 expansion and contraction → `_data/abc-older-check.txt`);
`freebayes-norm-fail-test.sh` (the `bcftools norm/view` step of
`05-freebayes.sh` keeps raw.vcf and norm.err on failure and reports
records with the wrong number of fields; stand-in `bcftools`),
`abc-resume-check.R` (simulation batches resume after a run stops
partway: seeds, kept rows, cut-short last line; stand-in simulator),
`abc-split-check.sh` (`04-diversity/abc-combine-split.sh` and
`check-step.sh` on batches rerun in parts; fake staging, prints PASS/FAIL),
`pool-qc-extra-test.R` (`_R/pool-qc.R` on stand-in metrics rebuilt from
`_data/pool-qc.csv`: the default mode reproduces the pool lists, the
extra mode writes no list → `_data/pool-qc-extra-test.txt`) and
`tsim-recovery-test.R` (trajectory-model pilot: simulate, fit stage 1
and stage 2 with cmdstanr, recovery and timing → `_data/tsim-recovery-test.txt`),
`tsim-drift-check.R` (the simulator's drift covariance matches the
model's → `_data/tsim-drift-check.txt`)
and `pool-qc-extra-mode.sh` (`03-pool-qc.sh extra` on stand-in SNAPE
archives: one row per extra pool, each matching a direct run with the SN
candidates; the default mode's tables unchanged from before the `extra`
mode → `_data/pool-qc-extra-mode-test.txt`).
Local checks of pipeline behavior: `baypass-drop-pools-test.sh`
(`bin/baypass-drop-pools.sh` on toy inputs and, with `INPUTS_DIR` and
`OMEGA_FILE` set, on real inputs; PASS 2026-12-04 on mp075 subsample 1),
`npstat-maxcov.sh` (lowering npstat's
`-maxcov` to the observed maximum leaves output unchanged; →
`_data/npstat-maxcov-check.txt`) and `v2-tool-check.sh` (every tool call
runs with the versions pinned in `_apptainer/*.yml`, and outputs that could
have changed match the v1.0.0 pins; → `_data/v2-tool-check.txt`).
Mitogenome diagnostics (nanopore and trimmed Illumina reads on
`/Volumes/lan_images4/`; cache in
`_data/mito-flye-cache/`): `mito-flye-round1.sh` (round 1 as written and
with `--genome-size`/`--asm-coverage`), `mito-contig-diag.sh` (COI hits,
repeats, read depth along the contig), `mito-round1-options.sh` (trim,
strict recruitment, `--meta`, each through round 2),
`mito-contig-vs-ref.sh` (contigs vs Tanytarsus verralli and T. formosanus
mitogenomes), `mito-long-reads.sh` (are reads > 17 kb mitochondrial),
`mito-illumina-depth.sh` (Illumina depth along the contig and identity to
it and to the COI barcodes), `mito-old-assemblies.sh` (mitochondrial
contigs in the 2019 whole-genome assemblies), `mito-reassemble.sh` (four
assemblers on all mitochondrial reads, with repeat-structure tests),
`mito-cr-span.sh` (control-region length from reads), `mito-depth-by-length.sh`
(depth along the reassembled contig); `mito-features.sh` (shared
helper: locates features from `_bash/references/tgraci-mito-features.fasta`
on a contig) and `mito-features-check.sh`; `mito-copy-number.sh`
(control-region length from depth and from the absence of crossing
reads); `mito-collapse-check.sh` (`mito-collapse.sh` on the contigs at
hand); `mito-round2-check.sh` (Flye round-2 genome-size setting);
`other-mito-check.sh` (mitogenomes in the other hologenome assemblies);
`contig37-spot.sh` (mitochondrial reads piling up on CONTIG37;
→ `_data/contig37-spot.txt`);
`medaka-model-test.sh` (medaka models on the
sup reads vs Illumina);
`dorado-r941-test.sh` (Dorado 0.9.6 sup on the 2019 FAST5 data);
`dorado-sup-check.sh` (combined sup basecalls vs Guppy hac;
→ `_data/dorado-sup-check.txt`);
outputs `_data/mito-*.txt`.

## `_refs/`

`BayPass_manual_v2.31.pdf` (version used for existing results) and
`BayPass_manual_v3.1.pdf` (version in the v2.0.0 container). Local copies;
PDFs are git-ignored.

## `_legacy/`

Older analyses moved from the repo root (2026-10-09); not maintained and not
runnable as-is (see `CLAUDE.md`). Includes sample summaries, spatial FST and
connectivity (`fst-dist.stan`), admixture, temporal diversity, diversity
simulations (`sim_midges.cpp` with the `pcg/` RNG headers), and genome-report
maps. Git-ignored outputs `fst-dist.rds` and `sample_summary.pdf` moved with
them. `cpg-islands.sh` (local TaJoCGI run on the assembly; unfinished, found
only 7 CpG islands) moved here from `_bash/` on 2026-10-09.

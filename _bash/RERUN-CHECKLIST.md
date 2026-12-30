# Cluster rerun checklist

Full rerun of the pipeline with container v2.4.0 (v2.3.0 with bbmap back
to 39.28; v2.3.0 is v2.2.0 plus the sup medaka model). Paths are on CHTC
staging (`/staging/l/lnell/`, written `$S` below) unless noted. Submit each
step from inside its folder after `mkdir -p logs/<step>`. Details for each
step are in that folder's `README.md`.

Steps marked *(parallel)* can run alongside the step before them.

## A. Local preparation

- [x] **A1.** Pull the latest repo (`git pull`) locally and on the submit
      server (`/home/lnell/tany_time`); check `git status` is clean in both.
- [x] **A2.** Regenerate job lists (only needed if samples, QC, or the
      BayPass grid changed): `Rscript _R/make-job-lists.R`.
- [x] **A3.** Make the sample-info tar for BayPass and copy it to
      staging (commands at the top of
      `03-select-time/00-baypass-inputs.sh`) → `$S/tany-sample-info.tar.gz`.

## B. Staging setup (on the transfer/submit server)

- [x] **B1.** Create output folders (only pool QC, Kraken2, and the SILVA
      build create their own):

      ```bash
      S=/staging/l/lnell
      mkdir -p $S/dna/{raw_fq,trimmed,bwa,mpileup,ont,snape,npstat,pool-qc,kraken} \
          $S/dna/baypass/{init,beta} $S/{other-genomes,silva,kraken2-db}
      ```

- [x] **B2.** Confirm inputs already on staging:
  - [x] Raw reads: `$S/dna/raw_fq/<pool>_L002_R{1,2}_001.fastq.gz` for all
        62 pools in `samples/all-pools.txt`:

        ```bash
        while IFS= read -r line; do
          FILE=$S/dna/raw_fq/${line}_L002_R1_001.fastq.gz
          [ ! -f "$FILE" ] && echo "$FILE is missing."
          FILE=$S/dna/raw_fq/${line}_L002_R2_001.fastq.gz
          [ ! -f "$FILE" ] && echo "$FILE is missing."
        done < "/home/lnell/tany_time/_bash/samples/all-pools.txt"
        ```

  - [x] Nanopore reads: `$S/dna/ont/basecalls_guppy-5.0.11.fastq.gz`.
  - [x] Assembly: `$S/Tgraci_assembly.fasta.gz`.
  - [x] Repeats: `$S/Tgraci_repeats_locs.gff3.gz`.
- [x] **B3.** Copy the other assemblies from
      `~/_data/midgenomes/assemblies/` to `$S/other-genomes/`:
      `Cripar_assembly.fasta.gz`, `Ctenta2023_assembly.fasta.gz`,
      `Saterr_assembly.fasta.gz`, `Pakamu_assembly.fasta.gz`:

      ```bash
      cd ~/_data/midgenomes/assemblies
      scp Cripar_assembly.fasta.gz Ctenta2023_assembly.fasta.gz \
        Saterr_assembly.fasta.gz Pakamu_assembly.fasta.gz \
        transfer.chtc:/staging/l/lnell/other-genomes/
      ```

- [x] **B4.** Download the three SILVA 138.2 files into `$S/silva/` (URLs at
      the top of `00-references/03-silva-db.sh`):

      ```bash
      # on cluster:
      cd /staging/l/lnell/silva/
      wget https://ftp.arb-silva.de/release_138_2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
      wget https://ftp.arb-silva.de/release_138_2/Exports/taxonomy/tax_slv_ssu_138.2.acc_taxid.gz
      wget https://ftp.arb-silva.de/release_138_2/Exports/taxonomy/tax_slv_ssu_138.2.txt.gz
      ```

- [x] **B5.** Download Kraken2 PlusPF-16 into `$S/kraken2-db/` from
      https://benlangmead.github.io/aws-indexes/k2, and set
      `KRAKEN_DB_TAR` in `01-variant-calling/05-kraken.sh` to its file
      name (currently a placeholder, `k2_pluspf_16gb.tar.gz`):

      ```bash
      # on cluster:
      cd /staging/l/lnell/kraken2-db/
      wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_16_GB_20260626.tar.gz
      ```


- [x] **B6.** Clone the repo on the submit server (once) and pull before
      each session: `cd /home/lnell && git clone
      https://github.com/lucasnell/tany_time.git`, then
      `cd /home/lnell/tany_time && git pull`. Submit jobs from inside the
      clone; `logs/` folders are git-ignored.

## C. Container

- [x] **C1.** Build the image (`_apptainer/README.md`): copy
      `_apptainer/` files to the submit server, run `_build.sh` in an
      interactive build job → `$S/tany_time.sif`.
- [x] **C2.** Quick check in an interactive job: each environment
      activates (`main-env`, `qc-env`, `gatk-env`, `gatk3-env`,
      `baypass-env`, `kraken-env`, `mito-env`), `/app/bin` scripts are on
      `PATH`, and `medaka tools list_models` (in `mito-env`) shows
      `r941_min_hac_g507` (v2.2.0):

      ```bash
      bash
      . /app/.bashrc
      for f in $(find /app/bin -name "*.py"); do
        which $(basename $f)
      done
      conda activate main-env
      conda deactivate
      conda activate qc-env
      conda deactivate
      conda activate gatk-env
      conda deactivate
      conda activate gatk3-env
      conda deactivate
      conda activate baypass-env
      conda deactivate
      conda activate kraken-env
      conda deactivate
      conda activate mito-env
      medaka tools list_models | grep  --color=always r941_min_hac_g507
      ```

- [x] **C3.** Rebuild as v2.3.0 (medaka model `r941_min_sup_g507` for the
      sup reads, 2026-10-23; `bin/mito-collapse.sh`, 2026-10-26) as in C1,
      then C2 with `grep r941_min_sup_g507` and `which mito-collapse.sh`.
      Needed before F1.
- [x] **C4.** Rebuild as v2.4.0 (bbmap 39.28: 40.02's BBMerge dropped or
      hung on paired reads, so read mapping (G1) produced near-empty BAMs
      or stalled; 2026-10-29) as in C1, then rerun the tool check or
      run `bbmerge.sh --version` (expect 39.28). Needed before G1.
- [x] **C5.** Rebuild as v2.5.0 (2026-10-31): project scripts and
      `helpers.sh` moved from the image to `_bash/bin/`, which every job
      transfers from the repo, so there is one copy of each. Until this
      is built, the v2.4.0 image still holds old copies in `/app/bin`
      and `/app/.bashrc` (jobs that source `bin/helpers.sh` don't use
      them). Build only when no jobs are idle or running, and `git pull`
      on the submit server only then too: jobs read their `.sh` from the
      submit server when they start, so idle jobs submitted before the
      pull would run the new `.sh` without `bin/` and stop. Check
      afterward: `ls /app/bin` fails, and `type require_files` in a bare
      `. /app/.bashrc` shell reports nothing.
      MD5s on 2026-10-31: v2.4.0's `/app/bin` matches the repo for all
      scripts except `pool-qc-files.py` (image copy predates the
      2026-10-30 CONTIG37 change; `03-pool-qc` already transferred the
      repo copy), so the running `01-snape` uses the repo's scripts.
      Rebuilt by the owner 2026-11-02 after `01-snape` finished and the
      submit server pulled `3917bd8`: labels report v2.5.0, `/app/bin`
      is gone, and `/app/.bashrc` defines no project functions.

## D. How to run and check each step

From the step's folder on the submit server: `mkdir -p logs/<step>`, then
`condor_submit <step>.sub`. When the jobs finish (or to check on them while
they run), run `check-step.sh` from the `_bash/` folder:

```bash
cd /home/lnell/tany_time/_bash
./check-step.sh <folder>/<step>
```

It reports finished, failed, running, and unsubmitted jobs; the longest
run time (warning above 54 h; CHTC's limit is 72 h); outputs missing from
staging; and a step-specific summary. Go on only after `RESULT: PASS`.
For steps marked "one first", submit a single job and check its run time
and disk use before submitting the rest. Pick the largest input (worst
case). `condor_submit -queue` fails on a submit file that has its own
`queue` line, so rewrite that line and pipe the result in, e.g. for
`03-mpileup` (the `.sub` file is unchanged):

```
sed 's/^queue readbase from .*/queue readbase in (Lei-19_S13)/' 03-mpileup.sub | condor_submit -
grep -v '^Lei-19_S13$' ../samples/all-pools.txt > logs/03-mpileup/rest.txt
sed 's|^queue readbase from .*|queue readbase from logs/03-mpileup/rest.txt|' 03-mpileup.sub | condor_submit -
```

For submit files that queue several variables, write the chosen lines
to a file in the same format as the job list and queue from it; an inline
`in (a b)` list splits on spaces into separate jobs. E.g., for one
`01-baypass-init` job:

```
grep '^mp050,0$' baypass_init_info.txt > logs/01-baypass-init/first.txt
sed 's|^queue MpTag,Subsample from .*|queue MpTag,Subsample from logs/01-baypass-init/first.txt|' 01-baypass-init.sub | condor_submit -
```

## E. Trimming (`01-variant-calling/`)

- [x] **E1.** `01-fastp` (62 jobs) → `./check-step.sh 01-variant-calling/01-fastp`.
      The trimmed reads (`.tar`) were deleted from staging on 2026-10-30
      after G1 (copies on lan_images4), so this check now reports them
      missing.

## F. References (`00-references/`)

- [x] **F1.** `01-mitogenome` (1 job; needs trimmed reads of
      SN-1-08_S24 from E1; PASS 2026-10-28 with the `mito-collapse.sh`
      fix and round-2 `--genome-size 45k`). It fails by itself, writing
      nothing, unless
      COI barcode MZ659759.1 matches the collapsed mitogenome
      (gene region, unique control-region sides, one repeat unit) →
      `./check-step.sh 00-references/01-mitogenome`.
- [x] **F2.** `02-hologenome` (1 job; drops CONTIG34, the assembly's own
      mitogenome, listed in the `01-mitogenome` output; other species'
      mitogenomes as `mt_<code>__`. PASS 2026-10-28, 0.2 h: 44 target
      contigs, 91,778,304 bp; 17 groups). It fails by itself unless every
      species, the mitogenome, and every barcode group are present →
      `./check-step.sh 00-references/02-hologenome`.
- [x] **F3.** *(parallel with F1–F2)* `03-silva-db` (1 job) →
      `./check-step.sh 00-references/03-silva-db`.
- [x] **F4.** *(optional, parallel)* `04-ont-pi` (1 job) →
      `./check-step.sh 00-references/04-ont-pi` compares the new θ with
      the SNAPE prior in `02-allele-freqs/01-snape.sh` and warns if they
      differ by more than 10%. Rerun on the sup reads 2026-10-23:
      0.008894 (+1.1% vs the old prior 0.0088); THETA in `01-snape.sh` set
      to this value, unrounded, 2026-10-28.

## G. Reads to pileups (`01-variant-calling/`)

- [x] **G1.** `02-bwa` (62 jobs) → `./check-step.sh 01-variant-calling/02-bwa`
      (also tabulates each pool's reads on *T. gracilentus*, other
      species, the mitogenome, and barcodes). First run (2026-10-28,
      container v2.3.0) failed: bbmap 40.02's BBMerge kept ~1-2% of read
      pairs and exited 0 (38 jobs; near-empty BAMs on staging) or hung
      with no CPU use (24 jobs). Remove those jobs, rebuild (C4), and
      rerun all 62; the job now fails if BBMerge loses any pair. Rerun
      submitted 2026-10-29 (v2.4.0, bbmap 39.28): all 62 finished OK
      (2026-10-30; longest 3.7 h), none held, every pool kept all its
      read pairs, 124 of 124 outputs on staging. Per-pool reads by group:
      `_data/02-bwa-check.txt`. The *T. gracilentus* mitogenome takes
      over half of the mapped reads in 6 pools (SN-1-96 88%, SN-2-96
      85%, SN-2-98 75%, H-2-06 72%, KS-1-15-B 57%, SN-1-13 56%); other
      species' nuclear genomes take 43% in SN-2-09 and 20% in H-2-10.
- [x] **G2.** `03-mpileup` (62 jobs, 9+ h each; one first) →
      `./check-step.sh 01-variant-calling/03-mpileup` (also tabulates
      reads after duplicate removal and after realignment, which must
      match, and pileup sizes; added 2026-10-31). Test job
      (Lei-19_S13, largest BAM at 9.6 GB) finished 2026-10-30: 4.7 h,
      3.8 CPUs, 9.0 of 32 GB memory, 45.8 of 50 GB disk; duplicates 19%
      (109.7 million records after removal, same after realignment); no
      errors. Outputs 10.2 GB (pileup 3.3 GB, tar.gz with the realigned
      BAM 6.8 GB). Scaled by BAM size, all 62 need ~280 GB; staging held
      719 of 1,000 GB; the owner deleted `$S/dna/trimmed/` (359 GB;
      only `02-bwa` reads the trimmed reads) and the other 61 were
      submitted 2026-10-30 (cluster 12392440) with `request_disk` raised
      to 60 GB. The deletion also removed the `trimmed_<pool>.tar.gz`
      fastp reports, which `03-pool-qc` (H3) reads for `fastp.json`
      (GC content is a rule metric); the owner restored them from
      lan_images4 the same day (62 files, all fastp 1.4.0, readable).
      All 62 finished OK (2026-10-31): PASS, longest 4.7 h (Lei-19_S13),
      124 of 124 outputs on staging. Reads after duplicate removal equal
      reads after realignment in every pool (6,173 in KS-2-83 to 109.7
      million in Lei-19; counts include reads on other species and the
      mitogenome). Pileups 1 MB (KS-2-83) to 3.3 GB (Lei-19); the pools
      with the most mitochondrial reads (SN-1-96, SN-2-96, SN-2-98,
      H-2-06, KS-1-15-B) have smaller pileups than pools with similar
      read counts.
- [x] **G3.** *(parallel with G2)* `04-bam-cov` (62 jobs) →
      `./check-step.sh 01-variant-calling/04-bam-cov`. Run 2026-10-30
      (cluster 12391034): PASS, longest 0.4 h. Spot check of the smallest
      and largest outputs (KS-2-83, Lei-19): each covers all 44
      *T. gracilentus* contigs end to end (91,778,304 bp); mean depth
      0.012 and 220. Four near-empty pools (KS-2-83, KS-2-90, SN-1-82,
      SN-2-91) have outputs under 1 MB. Copied to
      `/Volumes/lan_images4/tany_time/bam-cov/` (62 files, `gzip -t` OK);
      `_data/bed-summs.rds` rebuilt from them (`_R/sample-qc.R`): median
      depth 0-231 (time series coverage-30 pools 36-163). In the pools
      with the most mitochondrial reads, ~150-270 bp at
      CONTIG37:2,739,348 reach 0.66-2.2 million reads (SN-2-96,
      KS-1-15-B); `samtools mpileup` caps depth at 8,000 and `01-snape`
      masks each pool's sites above its 95th coverage percentile.
- [x] **G4.** *(parallel with G2)* `05-kraken` (1 job, all pools) →
      `./check-step.sh 01-variant-calling/05-kraken` (pools classified so
      far, warnings). Run 2026-10-30 (cluster 12391035): PASS, 1.2 h, all
      62 pools classified with both databases. Summarized with
      `_R/kraken-summary.R` → `_data/kraken-*.csv`,
      `_plots/kraken-groups.pdf`. The SILVA host denominator is empty (see
      `TODO.md`, Parasites with Kraken2); replaced by reads per million
      unmapped and per million total reads.

## H. Allele frequencies (`02-allele-freqs/`)

- [ ] **H1.** `01-snape` (62 jobs) → `./check-step.sh 02-allele-freqs/01-snape`
      (also lists contigs where SNAPE reported errors). Submitted
      2026-10-31; PASS 2026-11-02: 62 of 62 OK, 62 outputs, no contigs
      with SNAPE errors listed. Run times 0.2 h (KS-2-83) to 7.0 h
      (SN-2-07), median ~4 h. Pileup size only loosely predicts run
      time: KS-2-90 (11 MB pileup) took 2.0 h, like H-2-10 (170 MB),
      and Lei-19 (largest, 3.3 GB) took 5.2 h.
- [x] **H2.** `02-npstat` (62 jobs; after H1, since it reads each
      pool's `snape/<pool>_snape.tar`; can run alongside H3–H6) →
      `./check-step.sh 02-allele-freqs/02-npstat`. Submitted 2026-11-02
      (first jobs with `_bash/bin/` transferred from the repo; no
      `helpers.sh` errors). The first 19 outputs had a broken header:
      it was copied from CONTIG1's output, which is missing when CONTIG1
      has no SNPs in a pool (18 of 19), so the first data row was joined
      to `sequence`. Fixed 2026-11-02 (fixed header; contigs without
      output skipped; `check-step.sh` checks the header and tabulates
      contigs, windows, and windows with S > 0 per pool). Also since
      2026-11-02, a contig with no SNPs in a pool gets its windows with
      S = 0 (empty SNP file; `tests/npstat-empty-snp.sh`) instead of none,
      matching windows without SNPs on other contigs. Rerun all 62 with
      the fix (running jobs removed by the owner). Rerun 2026-11-02
      (cluster 12397444): 61 of 62 finished (largest reported disk use
      40 GB, MyBR-19); Blik-19 held for going over its 50-GB disk
      request. `request_disk` raised to 100 GB. Blik-19 released with
      100 GB and finished. Lei-19 and MyKS-19-B (two of the three
      largest) exited 2 with an empty `.err` right after the pileup
      conversion: most likely the scratch disk filled while splitting
      the pileup (the split's `awk` exits 2, and a full disk leaves no
      room for the error message); rerun both with 100 GB. Of the other
      60: 44 contigs and ~9,185 windows in most pools (no covered sites
      only on CONTIG34), > 99% of windows with S > 0; the 10
      low-coverage pools have 0-7 contigs and almost no S > 0; KS-1-15-B,
      SN-1-00, and SN-1-96 have S > 0 in only 77-84% of windows.
      Lei-19 and MyKS-19-B reran with 100 GB (2026-11-02): PASS, all 62
      OK, both with 44 contigs (all but CONTIG34) and no npstat errors.
      (The pool QC job's slot disk is an LVM volume with a hard size,
      consistent with a full disk, not a hold, ending those two jobs.)
- [x] **H3.** `03-pool-qc` (1 job) → `./check-step.sh 02-allele-freqs/03-pool-qc`.
      Since 2026-10-30 it reads every candidate pool's whole BAM to count
      reads on the CONTIG37 stretch, so it runs longer than before. Submitted
      2026-11-02; PASS, 3.4 h (SNP metrics: time set 55 min, space set
      ~40 min), empty `.err`, 48 candidate pools. Lowest *T. gracilentus*
      share of reads: SN-2-91, SN-1-82, SN-2-13-B, SN-2-09 (< 2%; < 11%
      of reads mapped); SN-1-96, SN-2-10, SN-2-96 (8-9%: mitochondrial in
      SN-1-96 and SN-2-96, unmapped in SN-2-10, 14% mapped).
- [ ] **H4.** Locally: download `$S/dna/pool-qc/pool-qc.tar` and extract it
      to `pool-qc/` in the local data folder (`_R/data-dir.R`; see
      `CLAUDE.md`); run `Rscript _R/pool-qc.R` (writes
      `_bash/samples/{time,space}-pools.txt` by the pre-set outlier rule)
      and `Rscript _R/mito-contam.R`. After G4, extract
      `$S/dna/kraken/kraken.tar` to `kraken/` in the local data folder and
      run `Rscript _R/kraken-summary.R`. Commit and push the pool lists.
      Run 2026-11-02: the first rule kept time pools with every site
      masked (`TODO.md`, Pool inclusion); revised the same day (missing-
      data limit 0.5, then ROBPCA with `alpha = 0.5`; spatial pools get no
      QC). Lists: 18 time pools (the rule's 17, which equal
      `time-pools-cov30.txt`, plus SN-1-95 by the owner's override) and
      all 18 spatial pools.
- [x] **H5.** On the submit server, `git pull` (gets the pool lists).
- [x] **H6.** `04-combine-syncs` (1 job) →
      `./check-step.sh 02-allele-freqs/04-combine-syncs`.
      Run 2026-11-02 (cluster 12397925): PASS, 15.9 h (the script's old
      ~17-min estimate per combine was far off). Sites polymorphic
      (P >= 0.9) in at least one pool: time 8,143,198, space 8,111,855,
      all 13,180,371 of 91,827,299; SNAPE and count files agree. Pools:
      18 time (with SN-1-95), 18 space (with Tjornin), 36 all. Time
      sites with data in all 18 pools (`_noblanks`): 4,273,858 (52%).

## I. BayPass (`03-select-time/`)

- [ ] **I1.** `00-baypass-inputs` (3 jobs) →
      `./check-step.sh 03-select-time/00-baypass-inputs` (fails if a
      setting keeps no SNPs).
      Before the first run on the new SNP set: `request_memory` raised
      from 8 to 24 GB (8.1 million input sites). Note the SNPs kept per
      setting before I2: BayPass run time grows with the number of SNPs,
      and the 25-50 h estimate came from 433,360 SNPs.
      Run 2026-11-03 (cluster 12398878): PASS, longest 0.3 h, peak memory
      6.1 GB. 1,989,893 SNPs read (18 pools); with data in >= 50/75/100%
      of pools: 1,831,055 / 1,684,550 / 901,915; kept (mean reference
      proportion in (0.1, 0.9)): mp050 1,023,857, mp075 955,748, mp100
      528,372 (thinned subsamples ~341k, ~319k, ~176k). `.err` showed
      `min_prop_pools: command not found`: a backtick in an R comment
      inside the unquoted heredoc was run by bash; harmless (comment
      text only), removed.

- [x] **I2.** `01-baypass-init` (9 jobs: 3 settings x 3 thinned
      subsamples, each with its own Ω) →
      `./check-step.sh 03-select-time/01-baypass-init`. PASS 2026-11-05
      (cluster 12414001): 9 of 9 exit 0, empty `.err`, every BayPass log
      reached "Analysis completed". BayPass time per job: mp050 19.3,
      20.3, and 31.8 h; mp075 18.2-20.3 h; mp100 9.9-10.4 h (above the
      13-24 h scaled from SNP counts; mp050-sub3 ran 50% longer than
      its siblings on the same input size, so node speed varies).
      Switched from
      full SNP sets to subsamples 2026-11-04 (owner), after the test
      below.
      Test job 2026-11-03 (cluster 12398989): submitted with
      `queue ... in (mp050 0)`, which made two jobs. Job .0 got
      `mp050` and an empty subsample: it runs the right analysis
      (all SNPs, the sub0 seed) but names its output
      `baypass-init-mp050-sub`; used to time the full-set run. Job .1
      (`0`, no subsample) fails at `require_files`. The script now
      rejects a subsample other than 0-3.
      Progress after 19.9 h (2026-11-04, `condor_ssh_to_job`): pilot runs
      took ~3.2 min per 100 iterations; MCMC sampling at 26% (~28,000 of
      102,000 iterations done), BayPass ETA 2 d 2.7 h more: ~71 h total
      (~2.5 s per iteration on 1,023,857 SNPs, 7.5 of 8 CPUs busy).
      That is at CHTC's 72-h limit. Scaled by SNPs: mp075 ~66 h,
      mp100 ~37 h, thinned subsamples (~176k-341k SNPs) ~13-24 h, all
      for the core (Ω) model.

- [x] **I3.** `02-check-omegas` (1 job) →
      `./check-step.sh 03-select-time/02-check-omegas` (PASS or WARN on
      FMD between subsample Ωs within each setting; diagnostic only).
      PASS 2026-11-05: pairwise FMD mp050 0.22-0.29, mp075 0.25-0.32,
      mp100 0.29-0.33 (all < 0.5). `omega-check.tsv` copied to the local
      data folder (`baypass-init/`).
- [x] **I4.** `03-baypass-beta` (270 jobs: 3 settings x 3 subsamples x
      3 covariates x 10 runs, Ising β = 0 only; one first, as its speed
      isn't measured) →
      `./check-step.sh 03-select-time/03-baypass-beta`.
      Timing job submitted 2026-11-05 (cluster 12427786): first line of
      `baypass_beta_info.txt` (mp050, sub1, `hm_logN_6`, run 1), queued
      from `logs/03-baypass-beta/first.txt`. Check its ETA with
      `condor_ssh_to_job` after ~1 day; if near 72 h, lower `NVAL` or
      the subsample size before submitting the other 269.
      Progress 2026-11-06 08:52 (`condor_ssh_to_job`): 18.7 h running,
      MCMC sampling (step 3/3) at 77%, ~14 min per 1%, BayPass ETA
      5.4 h: ~24 h total, ~1.25x the same subsample's core-model run
      (19.3 h). Scaled from I2: mp050 ~24-40 h, mp075 ~23-25 h, mp100
      ~12-13 h, all under 72 h.
      Finished 2026-11-06 (23.7 h BayPass time; exit 0; empty `.err`).
      Output checked: `_summary_betai.out.gz` has 341,286 SNPs (all of
      sub1) with `BF(dB)` column; covariate in the archive and
      `_covariate.std` match `_data/baypass-covariates.csv` in pool
      order; acceptance rates after the last pilot run 0.25-0.56.
      Results of this run: 409 SNPs ≥ 20 dB, 88 ≥ 30 dB, 28 at the
      ceiling 59.96 dB (PIP = 1 in every sample; 52.96 dB with 1,000
      samples); P(delta) mean 0.010.
      All 270 PASS 2026-11-09 (`check-step.sh`): exit 0, 270 of 270
      outputs on staging (55 GB); longest 30.7 h
      (mp050-sub2-logN_lag1-beta0-run3). Copied 2026-11-09 to
      `baypass-beta/` on both drives via `transfer.chtc` (MD5s match
      staging).
- [ ] **I5.** `04-baypass-pod` (93 jobs: 3 settings x 3 covariates x 10
      runs on 400,000-SNP PODs, ~28 h each (up to ~46 h on a slow node),
      plus 3 core-model runs, ~22 h; ~21,000 CPU-hours) for the BF cutoff
      (`TODO.md`). Memory request 4 GB (the test job used 1.5 GB).
      Written 2026-11-07; tested locally on stand-in inputs only (POD
      generation and the threshold script) until the test job below.
      1. With a data drive connected: `Rscript _R/baypass-pod-inputs.R`
         (~1 min; seeded) and read `_data/baypass-pod-inputs.txt` (POD vs.
         real missing data, depth, and frequency spectrum). Done
         2026-11-09: 400,000 SNPs per setting (of 500,000 simulated, ~98%
         passed filters); missing-data rate and median depth match the real
         SNPs; frequencies slightly less extreme (10% quantile of mean
         reference proportion 0.160 vs. 0.150-0.152; median minor-allele
         frequency 0.273-0.277 vs. 0.266-0.270). Archive (45 MB, MD5
         57875bff5683e94e3f2a44d7d7cddf9b) on both drives.
      2. Upload: `rsync -t /Volumes/lan_images4/tany_time/baypass-pod/baypass-pod-inputs.tar.gz login.chtc:/staging/l/lnell/dna/baypass/`.
         Done 2026-11-09 via `transfer.chtc` (MD5 matches).
      3. On the submit server, one job first (mp100, `hm_logN_6`, run 1):
         ```
         cd ~/tany_time && git pull && cd _bash/03-select-time
         mkdir -p logs/04-baypass-pod
         grep '^1,[0-9]*,mp100,hm_logN_6,' baypass_pod_info.txt > logs/04-baypass-pod/first.txt
         sed 's|^queue \(.*\) from .*|queue \1 from logs/04-baypass-pod/first.txt|' 04-baypass-pod.sub | condor_submit -
         ```
         and once it passes, the other 92 (`grep -v -x -F -f
         logs/04-baypass-pod/first.txt baypass_pod_info.txt >
         logs/04-baypass-pod/rest.txt`, same `sed` with `rest.txt`).
         Test job submitted 2026-11-09 (cluster 12441040; ~28 h expected
         at 400,000 SNPs; per-SNP speed was the same across settings in I2). It
         tests the covariate path only; the 3 core-model jobs run untested
         with the rest.
         Test job PASS (2026-11-12 check): 32.8 h, exit 0, empty `.err`;
         archive has `_summary_betai.out.gz` (400,000 SNPs, `BF(dB)`
         column), `_summary_pi_xtx.out.gz` (400,000), `Pdelta`, beta
         params, covariate, and the sub1 Ω. Memory used 1.5 GB of 24 GB,
         disk 3.9 GB of 20 GB; requests lowered to 4 GB and 8 GB for the
         other 92.
         Other 92 submitted 2026-11-12 (cluster 12454572); all 92 running
         before the container was rebuilt as v2.6.0, so every POD job ran
         on v2.5.0.
      4. `./check-step.sh 03-select-time/04-baypass-pod`; copy the `.tar`
         files to `tany_dir("baypass-pod")`; `Rscript
         _R/baypass-pod-threshold.R`.
         PASS 2026-11-17: 93 of 93 (longest 41.2 h); copied to both drives
         (MD5s match staging). Threshold script steps 1-4 run
         (`_data/baypass-pod-threshold.txt`): Ω re-estimated from the PODs
         vs. the Ω they were simulated from has FMD 1.04-1.13 (> 0.5, the
         usual "close"), though off-diagonals correlate at 0.997-0.998 and
         the trace is 2-2.4% lower; diagonals are 0.83-1.05x. The GPD tail
         fit fails its criteria in 7 of 9 setting x covariate pairs, mostly
         from excess POD SNPs at the BF ceiling. Step 5 (q-values) not run:
         waiting for the owner's decisions on both.
         Diagnosis (local, simulation only; `_R/baypass-pod-diagnose.R` →
         `_data/baypass-pod-diagnose.txt`, mp075): the POD simulation keeps
         the divergence Ω implies (moment Δ / Δ(Ω) 0.93-1.02 by pool; Beta
         π no better), so the loss happens when BayPass re-estimates Ω:
         its diagonal comes back low mainly for pools with little drift
         (Spearman 0.68 with the source diagonal). Next step discussed
         before any cluster run.
      5. Correction test (owner, 2026-11-17; `_R/baypass-pod-correct.R` →
         `_data/baypass-pod-correct.txt`): 100,000-SNP test PODs per
         setting from the source Ω and from Ω rescaled per pool by
         BayPass's shortfall; inputs uploaded (MD5
         cd348dabe4f6639496b89afb4b4e431b). Submit
         `05-baypass-pod-test` (6 jobs), then `./check-step.sh
         03-select-time/05-baypass-pod-test`, copy the `.tar` files to
         `tany_dir("baypass-pod")`, rerun the script for part 2.
         Submitted 2026-11-17, with job priority 15 (`condor_prio`) so they
         start ahead of the queued ABC jobs. PASS 2026-11-18 (6 of 6,
         longest 9.0 h); archives copied to both drives (MD5s match).
         Result: the correction fails its rule in all settings (FMD base 1.28-1.51, corrected 1.28-1.55). It
         lifts the low diagonals (min ratio 0.88 → 0.97-0.98) but
         overshoots the bulk (median log generalized eigenvalue +0.13 vs.
         +0.02-0.04 for base); FMD comes mostly (83-95%) from 3 directions
         where the re-estimate has up to ~3x the real Ω's variance, the same
         with or without the correction.
      6. Dispersion check (owner, 2026-11-18; `_R/baypass-pod-xtx.R` →
         `_data/baypass-pod-xtx.txt`): XtX of POD vs. real SNPs, both
         under the subsample-1 Ω (covariate runs, run 1; XtX only, no
         BFs). POD / real ratio of the median 0.999-1.000 and of the 90th
         percentile 1.002-1.004 in all 9 setting x covariate pairs: match
         (criterion 0.95-1.05, fixed before reading). The current PODs
         are kept; the correction route is dropped.
      7. Test statistic (owner, 2026-11-18): median BF vs. median
         |M_Beta| / SD_Beta (z), or BF with ties at the ceiling broken by
         z. Null checks (`_R/baypass-pod-stat-compare.R` →
         `_data/baypass-pod-stat-compare.txt`): z has no ties at the top
         (BF: 7-11 null SNPs at the ceiling for `hm_logN_6`), is steadier
         across runs (ICC 0.67-0.84 vs. 0.45-0.54), and picks nearly the
         same top null SNPs (top-100 overlap 0.98-1.00). Power test
         (`_R/baypass-pod-spike.R`): spiked mp075 POD uploaded (MD5
         59cd319e763537bcf86b60ec63336380); submit
         `06-baypass-pod-spike` (10 jobs; submitted 2026-11-18), then
         `./check-step.sh 03-select-time/06-baypass-pod-spike`, copy the `.tar` files to
         `tany_dir("baypass-pod")`, rerun the script for part 2.
         PASS 2026-11-19 (10 of 10, longest 7.6 h); copied to LAN_4TB_SSD
         (MD5s match). Result (`_data/baypass-pod-spike.txt`): the three
         statistics have the same power (1,000 spiked: 318-320 found at
         q <= 0.05, 345-347 at q <= 0.10; FDR 0.048 and 0.099; power 0-1%
         for |beta| < 0.035, 99% for |beta| > 0.11). But the null depends on
         the dataset: with 1% spiked, BayPass's estimated share of
         associated SNPs, P(delta), is 0.021 vs. 0.0126 in the null POD,
         and null SNPs' BF and z rise with it (BF median -3.8 vs. -6.4,
         99th percentile 13.3 vs. 11.6), so the comparison uses the spiked
         POD's own null SNPs. For the real analysis, the POD null holds
         only if real P(delta) is about the null POD's.
      8. Real P(delta) check (owner, 2026-11-19; AUX model only, no
         standardization; `_R/baypass-pdelta-check.R` →
         `_data/baypass-pdelta-check.txt`; P(delta) only read from the
         real runs): mean real P(delta) at or below the highest POD run's
         in 9 of 9 setting x covariate pairs, and below the POD mean in
         all (by 1-15%): the POD null stands, slightly conservative.

## J. After the rerun

- [x] **J1.** Update `_R/baypass-analysis.R` and
      `baypass-check-candidates.R` (`baypass-check-omegas.R` done
      2026-11-05) for the new output names, the
      missing-data grid, and combining the 3 subsamples (positions from
      each job's `snpdet.sub<k>`). Done 2026-11-06; tested with
      `allow_partial <- TRUE` on the timing job (88 candidates, as on the
      cluster). To run: copy all 270 `.tar` to `tany_dir("baypass-beta")`,
      then `baypass-analysis.R` (up to the BLAST section) and
      `baypass-check-candidates.R`.
- [x] **J1b.** Run `baypass-analysis.R` (up to the BLAST section) and
      `baypass-check-candidates.R` only after the POD q-values exist
      (I5; owner, 2026-11-09), with the candidate rule switched to q.
      Done 2026-11-19: `_R/baypass-read-bf.R` (reading split out of
      `baypass-analysis.R`), step 5 of `_R/baypass-pod-threshold.R`,
      `baypass-analysis.R` (q ≤ 0.10), `baypass-check-candidates.R`. No
      candidates at q ≤ 0.10 in any setting x covariate; see `TODO.md`.
- [ ] **J2.** Continue with the review steps in `TODO.md`.

## K. BayPass rerun without SN-1-95 (owner, 2026-11-19)

SN-1-95's allele frequencies point to contamination with other samples
(`_R/sn-1-95-check.R` → `_data/sn-1-95-check.txt`), so the owner's override
that kept it is revoked and it's dropped from all analyses. `_R/pool-qc.R`
now writes 17 time pools to `_bash/samples/time-pools.txt` (the 18-pool
list is `time-pools-18.txt`). Rules are unchanged: candidates by Storey
q-values (q ≤ 0.05 and 0.10) from empirical p-values against PODs, median
BF with ceiling ties broken by median z, `beyond_null` flags, no GPD for
candidates. The first rerun's outputs are moved aside (owner,
2026-11-19), so the new ones take the usual names. Drives: both
`tany_time/archive-18pools/` (`baypass-{inputs,init,beta,pod}`). Local:
`_data/archive-18pools/` (BayPass `.rds` files, the 18-pool covariate files
and `baypass-covariates.csv`). Scripts that analyse the first rerun set
`ARCHIVE_18POOLS <- TRUE` (`_R/data-dir.R`). Committed text outputs of the
first rerun are in git history (last at commit `02b6f83`). Staging: see K0.

- [x] **K0.** On the submit server, move the first rerun's outputs aside
      (done 2026-11-19; checked):
      ```
      S=/staging/l/lnell/dna
      mkdir -p $S/archive-18pools/snape
      mv $S/baypass $S/archive-18pools/baypass
      mv $S/snape/{snape,count}_masked_{time,space,all}.tar $S/archive-18pools/snape/
      mkdir -p $S/baypass/{init,beta,pod}
      # HTCondor logs of the first rerun, so check-step.sh sees only new jobs:
      cd ~/tany_time/_bash
      mv 02-allele-freqs/logs/04-combine-syncs 02-allele-freqs/logs/04-combine-syncs-18pools
      for d in 00-baypass-inputs 01-baypass-init 02-check-omegas 03-baypass-beta \
          04-baypass-pod 05-baypass-pod-test 06-baypass-pod-spike; do
          [ -d 03-select-time/logs/$d ] && mv 03-select-time/logs/$d 03-select-time/logs/$d-18pools
      done
      ```

- [x] **K1.** `Rscript _R/make-job-lists.R` and `Rscript
      _R/baypass-covariates.R` (17 pools); check `git diff`. Done
      2026-11-19 (covariate files now 17 values; job lists unchanged).
- [x] **K2.** `02-allele-freqs/04-combine-syncs` (time set; 17 pools).
      Submitted 2026-11-19 (cluster 12597746); the first run took ~16 h.
      PASS 2026-11-20 (10.4 h): time set 7,869,842 sites, space 8,111,855,
      all 12,940,196.
- [x] **K3.** `03-select-time/00-baypass-inputs` → `01-baypass-init` →
      `02-check-omegas` → `03-baypass-beta` (270 jobs).
      Inputs PASS 2026-11-20 (0.2 h): SNPs kept mp050 1,019,795, mp075
      964,052, mp100 596,437 (18 pools: 1,023,857; 955,748; 528,372);
      copied to both drives (`tany_dir("baypass-inputs")`, MD5s match).
      Update `n_real` in `_R/baypass-pod-threshold.R` before K5.
      Init submitted 2026-11-20 (cluster 12630621, 9 jobs); PASS
      2026-11-22 (longest 29.3 h, mp075-sub1). Copy the outputs (1.8 GB)
      to `tany_dir("baypass-init")` when a drive is connected.
      Check-omegas PASS 2026-11-22: FMD within settings mp050 0.17-0.20,
      mp075 0.20-0.22, mp100 0.28-0.31 (18 pools: 0.22-0.33).
      Beta (270 jobs; 4 GB memory, 10 GB disk) submitted 2026-11-22;
      PASS 2026-11-24 (longest 30.6 h, mp050-sub1-logN-beta0-run4).
      Outputs (54 GB) copied to LAN_4TB_SSD (`tany_dir("baypass-beta")`,
      MD5s match).
- [x] **K4.** PODs: `_R/baypass-pod-inputs.R` (new Ω) → `04-baypass-pod`.
      Init outputs copied to LAN_4TB_SSD (MD5s match) 2026-11-22. POD
      inputs built 2026-11-22 (`_data/baypass-pod-inputs.txt`: 400,000
      SNPs per setting, ~98% of simulated pass the filters; missing data
      and depth match the real SNPs) and uploaded (MD5
      40005f6a71d571c66cf8f5a16daa9b72). `n_real` in
      `_R/baypass-pod-threshold.R` updated to the 17-pool counts. POD
      jobs (93) submitted 2026-11-22; PASS 2026-11-24 (longest 37.1 h,
      mp100-hm_logN_6-run2). Outputs (1.7 GB) copied to LAN_4TB_SSD
      (`tany_dir("baypass-pod")`, MD5s match).
- [x] **K5.** Local checks and results, as in I5 and J1b:
      `_R/baypass-pod-threshold.R`, `_R/baypass-pod-xtx.R`,
      `_R/baypass-pod-stat-compare.R`, `_R/baypass-pdelta-check.R`,
      `_R/baypass-read-bf.R`, step 5 of `_R/baypass-pod-threshold.R`,
      `_R/baypass-analysis.R`, `_R/baypass-check-candidates.R`.
      Done 2026-11-24 (POD only): `_R/baypass-check-omegas.R` (17-pool
      FMD within settings 0.17-0.31), threshold steps 1-4, and
      stat-compare. POD vs. simulated Ω: FMD 0.76-0.90 (18 pools:
      1.04-1.13). POD medians at the BF ceiling: 0-3 per pair (18 pools:
      up to 11, all hm_logN_6). GPD fit works in 4 of 9 pairs (18 pools:
      2); the rule (no GPD in step 5) is unchanged.
      Also done 2026-11-24: `_R/baypass-pod-xtx.R` (POD/real XtX ratios
      0.999-1.012, match in 9 of 9) and `_R/baypass-pdelta-check.R`:
      **the POD null fails its criterion in 5 of 9 pairs** (real mean
      P(δ) above the POD maximum), including `hm_logN_6` in all three
      settings (e.g. mp050: real 0.00432, POD max 0.00404; 18 pools: 9
      of 9 held). By the rule, step 5 waits for the owner's decision.
      `_R/baypass-read-bf.R` was also run (writes `_data/baypass-bf.rds`,
      270 of 270 outputs found); nothing in it has been looked at.
      Owner (2026-11-26): add a tolerance to the P(δ) rule, justified
      independently of the result. `_R/baypass-pdelta-tolerance.R` →
      `_data/baypass-pdelta-tolerance.txt` (P(δ) only, no real BF):
      BayPass's BF scales with odds(P(δ)), so the real P(δ) predicts null
      BFs 0.39 dB too low at most (mp050 hm_logN_6); the mechanism holds
      within the POD at the 99th percentile (slope 0.99); shifting the
      POD null by that much raises its tail counts at most 1.12-fold
      (1.30 with twice the shift). Owner (2026-11-30): correct the null
      by Δ instead of a tolerance (no shift where Δ <= 0; 2Δ and none as
      sensitivity; `_data/baypass-pdelta-shift.csv`). Done 2026-11-30:
      step 5, `_R/baypass-analysis.R`, `_R/baypass-check-candidates.R`.
      No SNP at q <= 0.10 in any pair with Δ or 2Δ (smallest q 0.110,
      mp075 hm_logN_6; π0 = 1 in all). Without the shift, 20 (mp050) and
      22 (mp075) hm_logN_6 SNPs reach q <= 0.10 (smallest q 0.092),
      mainly because Storey's π0 estimate drops to 0.73 and 0.84 (with
      π0 = 1, smallest q 0.127 and 0.110). SNPs beyond the null: 1-22
      per pair; the CONTIG18 cluster (373,124-373,206) again for
      hm_logN_6 in mp050 and mp075.
      A depth-stratified null (2026-11-30) was tried and removed
      (2026-12-01). Instead SNPs with median relative depth < 0.5 are
      dropped from real data and POD (owner, 2026-12-01): no SNP at
      q <= 0.10 (smallest q 0.115). Details in `TODO.md`.
      These q-values are limited by the POD's size (smallest p 2.5e-6);
      until a larger POD is run (not now, owner 2026-12-03; costs in
      `TODO.md`), results are reported as median BFs and `beyond_null`,
      not q-values.

## L. Covariates timed by mechanism (`_R/env-design.md`, owner 2026-12-04)

- [x] **L1.** Local: `_R/baypass-covariates.R` (covariate and `.pools`
      files), `_R/make-job-lists.R` (`baypass_beta_env_info.txt`, 210
      jobs: mp075 x 3 subsamples x 7 covariates x 10 runs),
      `_bash/tests/baypass-drop-pools-test.sh` (PASS 2026-12-04, also on
      the real mp075 subsample-1 inputs with `d13C_1`: 321,351 SNPs, 16
      pools). Commit and push, then `git pull` on the submit server.
- [x] **L2.** `03-baypass-beta` with the new list:
      `condor_submit InfoFile=baypass_beta_env_info.txt 03-baypass-beta.sub`
      (from `_bash/03-select-time/`). Check the first `d13C_1` job's
      `.out` reports "Pools used: 16" and the others 17. Check with
      `BETA_INFO=baypass_beta_env_info.txt ./check-step.sh 03-select-time/03-baypass-beta`.
      Copy outputs to `tany_dir("baypass-beta")` on both drives.
      Submitted 2026-12-04 (cluster 12755990); PASS 2026-12-08 (210 of
      210; per-covariate medians 27.4-28.8 h, longest 39.6 h,
      mp075-sub1-d13C_6-run2; 7 jobs restarted after the ap2001 outage
      of 2026-12-06/07). `d13C_1` jobs used 16 pools, the rest 17.
      Outputs (210 x ~238 MB) copied to both drives via `transfer.chtc`
      2026-12-08 (MD5s match staging).
- [x] **L3.** Local BF-only summaries (no PODs; `_R/env-design.md`,
      section 6): `bf_set <- "env"; source("_R/baypass-read-bf.R")`
      (210 of 210 outputs) → `_R/baypass-env-summary.R`
      (`_data/baypass-env-summary.txt`; 2026-12-08).

## M. Indel BayPass runs (`_R/indel-design.md`, owner 2026-12-09)

- [x] **M1.** Local: `_R/indel-combine.R` → `tany_dir("indels")`
      (173,464 non-homopolymer, 36,385 homopolymer indels, mp075;
      `_data/indel-combine.txt`) and `indel-inputs_mp075.tar.gz`;
      `_R/make-job-lists.R` → `baypass_beta_indel_info.txt` (100 jobs).
- [ ] **M2.** Upload `indel-inputs_mp075.tar.gz` to
      `/staging/l/lnell/dna/baypass/` (check its MD5). Done 2026-12-10;
      first submission (cluster 12813848) failed on macOS `._` files in
      the archive (logs in `logs/03-baypass-beta-indel/fail1/`); script
      fixed, archive rebuilt without them or extended attributes and
      replaced before any job started (MD5
      c19cf327eb930e06bc34a84c095367dc); resubmitted as cluster 12814503
      at priority 10. Its first job (homopolymer, `cohort`, beta 0,
      run 1) passed every step on 2026-12-10 with "Pools used: 17", so
      the `._` fix works. From
      `_bash/03-select-time/`: `mkdir -p logs/03-baypass-beta-indel`,
      then `condor_submit 03-baypass-beta-indel.sub`. Check the first
      `d13C_1` job reports "Pools used: 16" (done 2026-12-16: all 20
      `d13C_1` logs show 16 populations, the other 80 show 17). Check with
      `./check-step.sh 03-select-time/03-baypass-beta-indel`; copy
      outputs to both drives via `transfer.chtc`.
- [ ] **M3.** Indel PODs (`_R/indel-design.md`, step 4), when the owner
      wants q-values; not before the January 2027 talk (owner,
      2026-12-16).


## N. 21-pool BayPass runs with SN + KS abundance (owner, 2026-12-16)

Pools: the 17 SN pools plus H-1-11, H-1-06, KS-1-77, KS-1-11
(`samples/trajectory-pools.txt`; KS-2-09-B excluded). Abundance: SN + KS
counts summed per generation, log(1 + N) (`_R/abundance-snks.R`). Tag
`mp075n21`. Covariates: `logN_snks` (larval, t) and `logN_lag1_snks`
(adult, t - 1; without KS-1-77) only (`_R/baypass-covariates-n21.R`).
The SN-only results stay as they are; the January 2027 talk reports the
21-pool ones (owner, 2026-12-30). All SNP runs (N1-N6) finish before any indel job (N7-N9). Run from
the submit server, in each step's folder, after `git pull`.

- [x] **N1.** (Passed `check-step.sh` 2026-12-18: 3.3 h, 21 pools,
      9,221,240 of 91,827,299 sites written. Submitted 2026-12-17 as cluster 12856352, owner; the four
      archives were there; staging 846 of 1,000 GB, 8,668 files.) Check that `/staging/l/lnell/dna/snape/` has
      `<pool>_snape.tar` for H-1-11_S9, H-1-06_S42, KS-1-77_S47, and
      KS-1-11_S45 (SNAPE ran on all non-SN pools 2026-10-31). From
      `02-allele-freqs/`: `mkdir -p logs/04-combine-syncs-time21`, then
      `condor_submit 04-combine-syncs-time21.sub` (one set; the 3-set job
      took 15.9 h). Check with
      `./check-step.sh 02-allele-freqs/04-combine-syncs-time21` (21 pools).
- [x] **N2.** (Passed `check-step.sh` 2026-12-18: 0.2 h; 1,966,614 SNPs
      read, 1,677,344 with data in >= 75% of the 21 pools, 962,809 kept
      (17-pool mp075: 964,052); 21 pool sizes and the SN + KS larval
      abundance in the inputs match `covariates/logN_snks.txt`.
      Changed 2026-12-18: the abundance file now comes with
      the job from `_data/`, so the staging sample-info tar is unchanged
      and no upload is needed. Submitted 2026-12-18 as cluster 12859089,
      owner.) From
      `03-select-time/`: `condor_submit InfoFile=baypass_inputs_n21_info.txt
      00-baypass-inputs.sub`. Check with
      `INPUTS_INFO=baypass_inputs_n21_info.txt ./check-step.sh 03-select-time/00-baypass-inputs`.
- [x] **N3.** (Submitted 2026-12-18 as cluster 12859117, owner.)
      `condor_submit InfoFile=baypass_init_n21_info.txt
      01-baypass-init.sub` (3 jobs; mp075 took 18-20 h with 17 pools).
      Check with `INIT_INFO=baypass_init_n21_info.txt ./check-step.sh
      03-select-time/01-baypass-init`.
      2026-12-19: PASS, 3 of 3 finished OK (25.4, 28.7, 33.5 h; longest
      mp075n21-sub1), 3 outputs on staging; outputs and the n21 inputs
      copied to LAN_4TB_SSD (`baypass-init/`, `baypass-inputs/`; MD5s
      match), to lan_images4 at the next sync.
- [ ] **N4.** `condor_submit Tags=mp075n21 02-check-omegas.sub`; check
      with `OMEGA_TAGS=mp075n21 ./check-step.sh 03-select-time/02-check-omegas`.
      Submitted 2026-12-19 as cluster 12862039. PASS 2026-12-19
      (FMD between subsamples 0.26-0.29, all < 0.5).
- [x] **N5.** `condor_submit InfoFile=baypass_beta_n21_info.txt
      03-baypass-beta.sub` (60 jobs). Submitted 2026-12-19 in two
      clusters so the `logN_snks` jobs run first (owner): job list split
      with grep into `logs/03-baypass-beta/n21-logN_snks.txt` and
      `n21-logN_lag1_snks.txt` (30 each; git-ignored), `logN_snks` as
      cluster 12862055 with `-append "priority = 10"`, then
      `logN_lag1_snks` as cluster 12862056 (priority 0). Staging before:
      849 of 1,000 GB, 8,676 files.
      2026-12-21: 54 finished outputs copied to LAN_4TB_SSD
      (`baypass-beta/`, MD5s match staging); the last 6 (5 `logN_snks`,
      1 `logN_lag1_snks`) still running.
      2026-12-22: PASS, 60 of 60 finished OK (`logN_lag1_snks` 21.2-37.5 h,
      median 32.8; `logN_snks` 23.6-40.2 h, median 33.2; longest
      sub3-logN_snks-run8); logs report 21 pools for `logN_snks` and 20
      for `logN_lag1_snks`, as expected. All 60 outputs on LAN_4TB_SSD
      (MD5s match); to lan_images4 at the next sync. The first `logN_lag1_snks` job
      should report 20 pools used, the `logN_snks` jobs 21. Check with
      `BETA_INFO=baypass_beta_n21_info.txt ./check-step.sh
      03-select-time/03-baypass-beta`; copy outputs to both drives.
- [x] **N6.** Locally: depth filter and median-BF summary for
      `mp075n21` (scripts to adapt: `_R/baypass-snp-depth.R`,
      `_R/baypass-read-bf.R`).
      Done 2026-12-22: `bf_set <- "n21"` / `depth_set <- "n21"` modes →
      `_data/baypass-bf-n21.rds`, `_data/baypass-snp-depth-n21.rds`;
      summary `_R/baypass-n21-summary.R` → `_data/baypass-n21-summary.txt`
      (948,927 SNPs after the depth filter; all 60 runs read).
- [x] **N7.** Indels, after N6: `06-snp-maxcov` coverage ceilings for
      the 4 non-SN pools. (Correction 2026-12-22: freebayes called only
      `samples/indel-pools.txt`, the 17 SN + 18 spatial pools, not the 4
      non-SN pools; their indels need calling before N8, which stopped
      on this check.)
      From `02-allele-freqs/`: `condor_submit
      PoolFile=../samples/n21-extra-pools.txt 06-snp-maxcov.sub` (4 jobs;
      the list comes from `_R/make-job-lists.R`). Check with
      `MAXCOV_POOLS=n21-extra-pools.txt ./check-step.sh
      02-allele-freqs/06-snp-maxcov`.
      Submitted 2026-12-22 as cluster 12866699; PASS 2026-12-22 (4 of 4,
      0.1 h each; 44 contigs with unmasked sites per pool); outputs
      copied to LAN_4TB_SSD (`snp-maxcov/`, MD5s match).
- [x] **N8.** `_R/indel-combine.R` with the 21 pools (mp075 rule),
      inputs `indel-inputs_mp075n21.tar.gz`.
      Prepared 2026-12-22: `pool_set <- "n21"` in `_R/indel-combine.R`
      and `_R/indel-snp-maxcov.R` (`_data/indel-snp-maxcov-n21.csv`
      written; the 17 SN pools' rows match the 17-pool file). Blocked:
      the freebayes VCFs lack H-1-11, H-1-06, KS-1-77, and KS-1-11.
      Owner (2026-12-22): rerun freebayes on all 77 chunks with the 21
      pools called together (not only the 4 at known sites: a different
      calling for 4 mostly low-abundance pools could mimic association).
      - [x] N8a. From `01-variant-calling/`: `condor_submit
        PoolFile=../samples/n21-extra-pools.txt 06-bam-index.sub` (the 4
        BAMs had no index). Check: `BAM_INDEX_POOLS=n21-extra-pools.txt
        ./check-step.sh 01-variant-calling/06-bam-index`. Cluster
        12866983, PASS 2026-12-22.
      - [x] N8b. From `02-allele-freqs/`: `condor_submit
        PoolFile=../samples/trajectory-pools.txt OutTag=n21
        05-freebayes.sub` (77 jobs → `dna/freebayes-n21/`; the 35-pool
        calls stay in `dna/freebayes/`). Check: `FB_TAG=n21
        ./check-step.sh 02-allele-freqs/05-freebayes`. Copy to
        `freebayes-n21/` on both drives. Submitted 2026-12-22 as cluster
        12866986 (staging before: 865 of 1,000 GB, 8,748 files). Job .39
        (CONTIG37_002) held at the 6 GB memory limit, as in the 35-pool
        run; raised to 16 GB with `condor_qedit` and released
        2026-12-22 (that run's peak was 11.9 GB). 59 finished chunks' VCFs
        (+ .csi) copied to LAN_4TB_SSD `freebayes-n21/` 2026-12-22 (MD5s
        match; 21 samples per VCF). PASS 2026-12-22: 77 of 77 (median
        3.2 h, longest 7.6 h, CONTIG45_004), 154 of 154 outputs,
        1,445,689 indel records (35-pool run: 1,982,932); all 154 files
        on LAN_4TB_SSD `freebayes-n21/` (MD5s match staging).
      - [x] N8c. Locally: `pool_set <- "n21"` in `_R/indel-combine.R`
        (reads `tany_dir("freebayes-n21")`). Done 2026-12-23
        (`_data/indel-combine-n21.txt`): 1,445,689 records → 215,427
        (17 pools: 209,849); non-homopolymer 179,187, homopolymer 36,240;
        42 columns per genobaypass row; `indel-inputs_mp075n21.tar.gz`
        in `tany_dir("indels")`. The 6-bp insertion on the CONTIG39
        ~3.62 Mb haplotype is in the set (3,623,023 left-aligned,
        mean frequency 0.12, 21 pools).
- [x] **N9.** Indel beta runs with Ω of `mp075n21` subsample 1, the
      same two covariates.
      Set up 2026-12-23: job list `baypass_beta_indel_n21_info.txt`
      (`_R/make-job-lists.R`; 2 sets x 2 covariates x 10 runs = 40),
      `indel-inputs_mp075n21.tar.gz` uploaded to
      `/staging/l/lnell/dna/baypass/` (MD5 matches). From
      `03-select-time/`: `condor_submit
      InfoFile=baypass_beta_indel_n21_info.txt 03-baypass-beta-indel.sub`.
      Check: `INDEL_INFO=baypass_beta_indel_n21_info.txt ./check-step.sh
      03-select-time/03-baypass-beta-indel`. Submitted 2026-12-23 as
      cluster 12870249 (staging before: 865 of 1,000 GB, 2,035 files).
      PASS (checked 2026-12-29): 40 of 40 (hp 2.7-4.3 h, nonhp
      18.1-26.1 h); 21 pools used for `logN_snks`, 20 for
      `logN_lag1_snks`; outputs (3.6 GB) on LAN_4TB_SSD `baypass-beta/`
      (MD5s match), to lan_images4 at the next sync. Median BFs:
      `_R/baypass-n21-indel-summary.R` →
      `_data/baypass-n21-indel-summary.txt`.

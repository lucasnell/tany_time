# `04-diversity/`: crashes, immigration, and neutral diversity

ABC test of whether neutral diversity through the SN time series needs
immigration from an unsampled source, beyond local size changes that follow
the trap counts. The design (models, priors, statistics, decision rule,
sensitivity runs) is fixed in `../../_R/abc-design.md` (approved
2026-11-12). Simulations use msprime (`sim-env`, container v2.6.0);
statistics and the observed data use R (`baypass-env`, for poolfstat).

| Step | Does | Jobs | Output (`/staging/l/lnell/dna/abc/`) |
|---|---|---|---|
| `01-abc-sims` | One batch of 25 simulations for one model (`../bin/abc-sim.py` → `../bin/abc-stats.R`: per-pool template sampling, pool-seq reads at the observed depths, then the 258 statistics), or the observed statistics (model `observed`) | 2,201 (`abc_info.txt`): observed; per model (M1-M5), 400 reference batches (10,000 simulations; batches 1-4 are the pilot) and 40 held-out batches (1,000) | `sims/abc-<variant>-<model>-b<batch>.tsv.gz`; `abc-observed-stats.tsv` |

The finished `main` and `holdout` outputs (2,200 files) are bundled on
staging as `sims/abc-main-holdout.tar` (2026-12-11, for the 10,000-file
quota; MD5s of all members checked against the originals, which were
then deleted). Identical copies are in the local data folder
(`abc/sims/`), which `_R/abc-analysis.R` reads. Extract one with
`tar -xf abc-main-holdout.tar abc-main-M1-b1.tsv.gz`. Quota failures on
2026-12-11: 72 `older` jobs resubmitted as cluster 12819877
(`logs/01-abc-sims/requota.txt`).

## Inputs

`abc-inputs.tar.gz`, from `_R/abc-inputs.R` (local; reads the `02-npstat`
and per-pool `01-snape` outputs of the 18 SN pools from the local data
folder), uploaded to `/staging/l/lnell/dna/abc/`. It holds pools,
trap counts, the 2,000 chosen 10-kb windows, read depth at every site of
those windows (`depth.bin`), observed second-allele counts, and the
priors (`abc-priors.csv`; `abc-priors-mu.csv` for the mutation-rate
sensitivity run).

## Checks

Local, before submitting: `../tests/abc-stats-check.R` (statistics on pools
with known diversity) and `../tests/abc-sim-check.R` (simulator and
statistics with fixed parameters; needs a python with msprime 1.4.4).
On the cluster: `./check-step.sh 04-diversity/01-abc-sims` (rows per output,
time per simulation by model, observed statistic count).

## Run

Pilot first: the observed job and batch 1 of each model (6 jobs; done
2026-11-16, 100 simulations each, mean 9-34 min per simulation by model):
```
cd ~/tany_time && git pull && cd _bash/04-diversity
mkdir -p logs/01-abc-sims
grep -E '^main,(observed,0|M[1-5],1),' abc_info.txt > logs/01-abc-sims/first.txt
sed 's|^queue \(.*\) from .*|queue \1 from logs/01-abc-sims/first.txt|' 01-abc-sims.sub | condor_submit -
```

Then the rest (everything but the pilot batches and the observed job):
```
grep -v -E '^main,(observed,0|M[1-5],1),' abc_info.txt > logs/01-abc-sims/rest.txt
sed 's|^queue \(.*\) from .*|queue \1 from logs/01-abc-sims/rest.txt|' 01-abc-sims.sub | condor_submit -
```

Simulations are saved as they finish (since 2026-12-04): each row goes
to `sims/partial/abc-<variant>-<model>-b<batch>.tsv` on staging, a
restarted job resumes after the last finished seed, and the finished
batch is gzipped to `sims/` (`01-abc-sims.sh`; `abc-stats.R`,
`resume_rows`; local check `../tests/abc-resume-check.R`). So a batch
evicted or held at CHTC's 72-h limit loses at most the simulation in
progress; release a held one to continue it:
```
condor_release <cluster>.<proc>
```
Splitting (below) is still useful to run one batch's simulations in
parallel.

Batches held at CHTC's 72-h limit: add them to `abc_split` in
`_R/make-job-lists.R` (a new round), run it locally, push, and `git pull`
here. That writes `abc_split.txt` (all parts; `check-step.sh` counts the
parts' jobs in place of the batch's) and `abc_split_submit.txt` (the
rounds in `abc_split_submit_rounds`): each batch as jobs of `n_part`
simulations with the batch's seeds. Remove the held jobs, then submit the
parts:
```
condor_rm <cluster>.<proc> ...
sed 's|^queue \(.*\) from .*|queue \1 from abc_split_submit.txt|' 01-abc-sims.sub | condor_submit -
```
When they pass `check-step.sh`, join them into the batches' outputs
(`sims/abc-<variant>-<model>-b<batch>.tsv.gz`; parts moved to
`sims/parts/`):
```
./abc-combine-split.sh
```
Local check of both scripts (from the repo root):
`bash _bash/tests/abc-split-check.sh`.

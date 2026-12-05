#'
#' Local check that ABC simulation batches resume after a run stops
#' partway (`_bash/bin/abc-stats.R`: `run_sims`, `resume_rows`). Uses a
#' stand-in simulator (a shell script) and stand-in read sampling and
#' statistics, so it needs no msprime and checks only the bookkeeping:
#' which seeds run, rows kept, header written once.
#'
#'   1. A full run of 5 simulations: header + seeds 10-14.
#'   2. A run that fails at seed 12 keeps seeds 10-11; the rerun does only
#'      12-14 and writes no second header.
#'   3. A last line cut short (run stopped while writing) is dropped and
#'      that simulation rerun.
#'   4. A file from other simulations (seeds not from seed0) stops the run
#'      and is left unchanged.
#'   5. A finished file: no simulations run.
#'   6. A file holding only part of the header: removed, all rerun.
#'
#' Usage (from the repo root): Rscript _bash/tests/abc-resume-check.R
#' Prints PASS or FAIL per check; exits 1 on any failure.
#'

source("_bash/bin/abc-stats.R")

tmp <- tempfile("abc-resume")
dir.create(tmp)
calls <- file.path(tmp, "calls.txt")

#' Stand-in simulator: records the seed it was called with, fails for
#' seed $FAIL_SEED, writes the files `run_sims` reads.
fake_sim <- file.path(tmp, "fake-sim.sh")
writeLines(c(
    "while [ $# -gt 0 ]; do",
    "    case $1 in --seed) seed=$2 ;; --out) out=$2 ;; esac; shift",
    "done",
    sprintf("echo ${seed} >> %s", calls),
    "[ \"${seed}\" == \"${FAIL_SEED}\" ] && exit 1",
    "printf 'param\\tvalue\\nmodel\\tM1\\nseed\\t%s\\nne\\t5\\n' ${seed} > ${out}.params.tsv",
    "touch ${out}.pos.bin ${out}.counts.bin"), fake_sim)
Sys.setenv(ABC_PYTHON = "/bin/bash", ABC_SIM_PY = fake_sim)
sim_reads <- function(...) list(alt = NULL, dep = NULL)
compute_stats <- function(...) c(s1 = 1.5, s2 = 2.5)
setup <- list(L = 1L, P = 1L, tmpl_prior = NULL)

run <- function(f, seed0 = 10L, n = 5L, fail = "") {
    Sys.setenv(FAIL_SEED = fail)
    if (file.exists(calls)) file.remove(calls)
    ok <- tryCatch({
        suppressMessages(run_sims(tmp, setup, "M1", seed0, n, f))
        TRUE
    }, error = function(e) FALSE)
    list(ok = ok, calls = if (file.exists(calls)) as.integer(readLines(calls))
         else integer(0))
}
seeds_in <- function(f) {
    x <- read.delim(f, colClasses = "character")
    as.integer(x$seed)
}
n_fail <- 0L
check <- function(name, cond) {
    cat(if (cond) "PASS " else "FAIL ", name, "\n", sep = "")
    if (!cond) n_fail <<- n_fail + 1L
}

f1 <- file.path(tmp, "b1.tsv")
r <- run(f1)
check("1 full run", r$ok && identical(seeds_in(f1), 10:14) &&
          length(readLines(f1)) == 6L)

f2 <- file.path(tmp, "b2.tsv")
r <- run(f2, fail = "12")
check("2a run stops at seed 12, keeps 10-11",
      !r$ok && identical(seeds_in(f2), 10:11))
r <- run(f2)
check("2b rerun does 12-14 only, one header",
      r$ok && identical(r$calls, 12:14) && identical(seeds_in(f2), 10:14) &&
          sum(grepl("^model\t", readLines(f2))) == 1L)

f3 <- file.path(tmp, "b3.tsv")
x <- readLines(f1)
cat(paste0(x[1:3], "\n", collapse = ""), substr(x[4], 1, 10), sep = "",
    file = f3)
r <- run(f3)
check("3 cut-short line dropped and rerun",
      r$ok && identical(r$calls, 12:14) && identical(seeds_in(f3), 10:14) &&
          identical(readLines(f3), readLines(f1)))

f4 <- file.path(tmp, "b4.tsv")
invisible(file.copy(f1, f4))
before <- readLines(f4)
r <- run(f4, seed0 = 20L)
check("4 other simulations: stops, file unchanged",
      !r$ok && length(r$calls) == 0L && identical(readLines(f4), before))

r <- run(f1)
check("5 finished file: nothing run", r$ok && length(r$calls) == 0L &&
          identical(seeds_in(f1), 10:14))

f6 <- file.path(tmp, "b6.tsv")
cat("model\tse", file = f6)
r <- run(f6)
check("6 partial header: rerun all", r$ok && identical(r$calls, 10:14) &&
          identical(readLines(f6), readLines(f1)))

cat("(temporary folder left for inspection: ", tmp, ")\n", sep = "")
if (n_fail > 0L) {
    cat("FAIL:", n_fail, "check(s)\n")
    quit(status = 1)
}
cat("ALL PASS\n")

#'
#' Per-pool DNA extraction yields, from the Box records (2026-12-19).
#'
#' Source: `~/Library/CloudStorage/Box-Box/tany_time/extraction_sequencing/
#' DNA/yields/extractions-11Aug-yields.xlsx`, sheet 1 (PicoGreen,
#' 2021-08-03, the MAIN round of 89 extractions). The same numbers appear
#' in the library-prep manifest (`input-samples/library_preps-Full Ives
#' Manifest_20210902.xlsx`), which also gives the extraction date; a few
#' samples were re-extracted in the 11Aug round, none of them pools used
#' here.
#'
#' Yield (ng) = stock concentration (ng/uL) x 80 uL. It measures DNA
#' recovered from a pool, not reads: pools with few males or degraded
#' archived tissue give less.
#'
#' Writes `_data/dna-yields.csv` (pool without the _S suffix, extraction
#' round and date, concentration, yield). Box is not tracked; this file is.
#'

library(tidyverse)
library(readxl)

box <- path.expand("~/Library/CloudStorage/Box-Box/tany_time")
dna <- file.path(box, "extraction_sequencing/DNA")
stopifnot(dir.exists(dna))

yields <- read_excel(file.path(dna, "yields/extractions-11Aug-yields.xlsx"),
                     sheet = 1, .name_repair = "unique_quiet") |>
    select(pool = `Sample ID`, conc_ng_ul = `Stock conc.`,
           yield_ng = `yield (ng)`, reextracted = `Re-extracted`) |>
    filter(!is.na(pool))

man <- read_excel(file.path(dna,
                            "input-samples/library_preps-Full Ives Manifest_20210902.xlsx"),
                  sheet = 1, .name_repair = "unique_quiet") |>
    select(pool = `Sample ID`, extraction = `Extraction date`,
           conc_man = `Concentration (ng/uL)`, yield_man = `Yield (ng)`) |>
    filter(!is.na(pool))

out <- yields |>
    left_join(man, by = "pool") |>
    mutate(conc_check = abs(conc_ng_ul - conc_man) < 1e-6)

#' The 21 pools of the trajectory set, for a direct check.
traj <- read_lines("_bash/samples/trajectory-pools.txt") |>
    str_remove("_S[0-9]+$")
sub <- out |> filter(pool %in% traj)
stopifnot(nrow(sub) == length(traj), all(sub$conc_check),
          all(is.na(sub$reextracted)))

out |>
    select(pool, extraction, conc_ng_ul, yield_ng, reextracted) |>
    arrange(pool) |>
    write_csv("_data/dna-yields.csv")

cat(nrow(out), "pools;", sum(!is.na(out$reextracted)), "re-extracted;",
    nrow(sub), "of the 21 trajectory pools found, none re-extracted.\n")
cat("Trajectory-pool yield (ng): min", signif(min(sub$yield_ng), 3),
    "median", signif(median(sub$yield_ng), 3),
    "max", signif(max(sub$yield_ng), 3), "\n")

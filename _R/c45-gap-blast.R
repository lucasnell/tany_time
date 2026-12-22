#'
#' Coding potential and conservation of the gene-free stretch around the
#' CONTIG45 ~3.163-3.164 Mb SNPs (owner's request, 2026-12-22): ranks 1
#' and 6 of the 21-pool `logN_snks` top regions, the only top regions with
#' no annotated gene within 10 kb. Is the stretch an unannotated gene, or
#' could the SNPs sit in a conserved non-coding (possibly regulatory)
#' element? Post hoc; descriptive.
#'
#' Stretch: CONTIG45:3,151,900-3,186,178, the 34.3-kb gap between genes
#' g_9331 and g_9332. SNPs: 3,163,085 and 3,164,371.
#'
#'   1. Coding potential: BLASTX of the stretch against the D.
#'      melanogaster proteome (`~/blastdb/Dmel_UniProt`) and the T.
#'      gracilentus proteins (`Tgraci_proteins.faa`), e <= 1e-5.
#'   2. Copy number in its own genome: BLASTN (megablast) of the stretch
#'      against the T. gracilentus assembly; hits outside the stretch with
#'      >= 90% identity over >= 100 bp mark repeated sequence.
#'   3. Conservation: BLASTN (dc-megablast, e <= 1e-5) of the stretch
#'      against 9 other chironomid assemblies and one ceratopogonid
#'      (Culicoides sonorensis, outgroup). An HSP counts if >= 50 bp long
#'      and not overlapping an annotated repeat
#'      (`Tgraci_repeats_locs.gff3`) or a BLASTX hit (from 1). Reported
#'      per species: such HSPs, and whether any covers a SNP or lies
#'      within 500 bp of one.
#'
#' Temporary BLAST databases go to a temporary folder. Writes
#' `_data/c45-gap-blast.txt` and `_data/c45-gap-blast-hsps.csv`.
#'

library(Biostrings)
library(tidyverse)

out <- "_data/c45-gap-blast.txt"
ctg <- "CONTIG45"
gap <- c(3151900L, 3186178L)
snps <- c(3163085L, 3164371L)
bin <- "/usr/local/ncbi/blast/bin"
asm_dir <- "~/_data/midgenomes/assemblies"
species <- c(Bantar = "Belgica antarctica", Cmarin = "Clunio marinus",
             Cripar = "Chironomus riparius",
             Ctenta2023 = "Chironomus tentans",
             Pakamu = "Polypedilum akamusi", Ppemba = "Polypedilum pembai",
             Pstein = "Parochlus steinenii",
             Pvande = "Polypedilum vanderplanki",
             Saterr = "Smittia aterrima",
             Csonor = "Culicoides sonorensis (Ceratopogonidae)")

tmp <- tempfile("c45blast")
dir.create(tmp)
asm <- readDNAStringSet(file.path(asm_dir, "Tgraci_assembly.fasta.gz"))
names(asm) <- str_remove(names(asm), "\\s.*$")
q <- DNAStringSet(subseq(asm[[ctg]], gap[1], gap[2]))
names(q) <- sprintf("%s_%i_%i", ctg, gap[1], gap[2])
qf <- file.path(tmp, "gap.fa")
writeXStringSet(q, qf)
tg_fa <- file.path(tmp, "Tgraci.fa")
writeXStringSet(asm, tg_fa)
rm(asm)
snp_q <- snps - gap[1] + 1L

fmt6 <- "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"
cols6 <- c("qseqid", "sseqid", "pident", "length", "qstart", "qend",
           "sstart", "send", "evalue", "bitscore")
run_blast <- function(prog, args) {
    x <- system2(file.path(bin, prog), c(args, "-outfmt", shQuote(fmt6)),
                 stdout = TRUE)
    if (length(x) == 0) return(tibble(
        qseqid = character(), sseqid = character(), pident = double(),
        length = integer(), qstart = integer(), qend = integer(),
        sstart = integer(), send = integer(), evalue = double(),
        bitscore = double()))
    read_tsv(I(x), col_names = cols6, col_types = "ccdiiiiidd")
}

# ---- 1. Coding potential ----
bx_dmel <- run_blast("blastx", c("-query", qf, "-db",
                                 path.expand("~/blastdb/Dmel_UniProt"),
                                 "-evalue", "1e-5"))
tgp <- file.path(tmp, "tgprot.faa")
writeXStringSet(readAAStringSet("~/_data/_tany-time/blast/Tgraci_proteins.faa"),
                tgp)
bx_tg <- run_blast("blastx", c("-query", qf, "-subject", tgp,
                               "-evalue", "1e-5"))
bx <- bind_rows(bx_dmel |> mutate(db = "D. melanogaster"),
                bx_tg |> mutate(db = "T. gracilentus"))

# ---- 2. Copies in its own genome ----
system2(file.path(bin, "makeblastdb"),
        c("-in", tg_fa, "-dbtype", "nucl", "-out", file.path(tmp, "Tgraci")),
        stdout = FALSE)
self <- run_blast("blastn", c("-query", qf, "-db", file.path(tmp, "Tgraci"),
                              "-evalue", "1e-10")) |>
    filter(!(sseqid == ctg & pmin(sstart, send) >= gap[1] - 10 &
                 pmax(sstart, send) <= gap[2] + 10),
           pident >= 90, length >= 100)

# ---- 3. Conservation ----
reps <- read_tsv("~/_data/midgenomes/repeats/Tgraci_repeats/Tgraci_repeats_locs.gff3",
                 comment = "#", col_names = FALSE, col_types = "ccciiccc-") |>
    filter(X1 == ctg, X5 >= gap[1], X4 <= gap[2]) |>
    transmute(start = X4 - gap[1] + 1L, end = X5 - gap[1] + 1L)
overlaps <- \(s, e, iv) any(iv$start <= e & iv$end >= s)
bx_iv <- bx |> transmute(start = pmin(qstart, qend), end = pmax(qstart, qend))

cons <- imap(species, \(sp, code) {
    fa <- file.path(tmp, paste0(code, ".fa"))
    system(sprintf("gzip -dc %s > %s",
                   shQuote(path.expand(file.path(asm_dir,
                                                 paste0(code, "_assembly.fasta.gz")))),
                   shQuote(fa)))
    system2(file.path(bin, "makeblastdb"),
            c("-in", fa, "-dbtype", "nucl", "-out", file.path(tmp, code)),
            stdout = FALSE)
    h <- run_blast("blastn", c("-task", "dc-megablast", "-query", qf,
                               "-db", file.path(tmp, code),
                               "-evalue", "1e-5"))
    unlink(c(fa, list.files(tmp, paste0("^", code, "\\."), full.names = TRUE)))
    h |> mutate(code = code, species = sp)
}) |>
    list_rbind()
cons <- cons |>
    mutate(in_repeat = map2_lgl(qstart, qend, \(s, e) overlaps(s, e, reps)),
           in_blastx = map2_lgl(qstart, qend, \(s, e) overlaps(s, e, bx_iv)),
           counted = length >= 50 & !in_repeat & !in_blastx,
           near_snp = map2_lgl(qstart, qend, \(s, e)
                               any(snp_q >= s - 500 & snp_q <= e + 500)),
           covers_snp = map2_lgl(qstart, qend, \(s, e)
                                 any(snp_q >= s & snp_q <= e)),
           g_start = qstart + gap[1] - 1L, g_end = qend + gap[1] - 1L)
unlink(tmp, recursive = TRUE)

per_sp <- tibble(code = names(species), species = unname(species)) |>
    left_join(cons |>
                  group_by(code) |>
                  summarize(hsps = n(), counted = sum(counted),
                            counted_bp = sum(length[counted]),
                            near_snp = sum(counted & near_snp),
                            covers_snp = sum(counted & covers_snp),
                            .groups = "drop"), by = "code") |>
    mutate(across(c(hsps, counted, counted_bp, near_snp, covers_snp),
                  \(v) replace_na(v, 0L)))

# ---- Write ----
cons |>
    select(code, species, g_start, g_end, length, pident, evalue, sseqid,
           sstart, send, in_repeat, in_blastx, counted, near_snp,
           covers_snp) |>
    arrange(code, g_start) |>
    write_csv("_data/c45-gap-blast-hsps.csv")

show <- function(x) {
    if (nrow(x) == 0) cat("  (none)\n") else
        print(as.data.frame(x), row.names = FALSE)
}
sink(out)
cat("Coding potential and conservation of CONTIG45:", gap[1], "-", gap[2],
    " (34.3-kb gene-free stretch;\nSNPs ", paste(snps, collapse = ", "),
    "; `_R/c45-gap-blast.R`, 2026-12-22). Post hoc, descriptive.\n",
    sep = "")
cat("Annotated repeats in the stretch: ", nrow(reps), " (",
    sum(reps$end - reps$start + 1), " bp). SNPs in a repeat: ",
    paste(map_lgl(snp_q, \(p) overlaps(p, p, reps)), collapse = ", "),
    ".\n", sep = "")

cat("\n== 1. BLASTX of the stretch (e <= 1e-5); positions on CONTIG45\n\n")
show(bx |> transmute(db, hit = sseqid, from = pmin(qstart, qend) + gap[1] - 1L,
                     to = pmax(qstart, qend) + gap[1] - 1L, length, pident,
                     evalue) |> arrange(from))

cat("\n== 2. Copies elsewhere in the T. gracilentus genome (>= 90% identity,",
    ">= 100 bp)\n\n")
show(self |> transmute(from = qstart + gap[1] - 1L, to = qend + gap[1] - 1L,
                       hit = paste0(sseqid, ":", pmin(sstart, send)),
                       length, pident) |> arrange(from) |> head(30))
cat("SNPs inside such a hit: ",
    paste(map_lgl(snp_q, \(p) any(self$qstart <= p & self$qend >= p)),
          collapse = ", "), "\n", sep = "")
cat("Total such hits: ", nrow(self), "; stretch positions covered: ",
    if (nrow(self) == 0) 0 else
        length(unique(unlist(map2(self$qstart, self$qend, seq)))), " bp.\n",
    sep = "")

cat("\n== 3. Conservation (dc-megablast, e <= 1e-5). counted: HSPs >= 50 bp",
    "outside\nrepeats and BLASTX hits; near_snp: counted HSPs within 500 bp",
    "of a SNP; covers_snp:\ncounted HSPs spanning a SNP\n\n")
show(per_sp)
cat("\nCounted HSPs (positions on CONTIG45):\n")
show(cons |> filter(counted) |>
         transmute(code, g_start, g_end, length, pident, evalue,
                   near_snp, covers_snp) |>
         arrange(g_start, code))
sink()
cat(readLines(out), sep = "\n")

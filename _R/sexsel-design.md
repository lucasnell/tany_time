# Gene-set design: density-dependent sexual selection

Status: approved by the owner, 2026-12-04, before any gene set was
compared with BayPass results; ortholog rule chosen the same day (one-way
best hits). Changes after approval are listed at the end with dates and
reasons.

Question: do genes for male reproduction track past abundance more than
other genes do?

Prompt: 4 of the 6 abundance-associated genes with a fly match have
fertility-related FlyBase annotations (`TODO.md`, fertility-annotation
note). Owner's idea: mating or sperm competition is fiercer in
high-abundance years.

## 1. What the test can and can't show

- Genotypes are fixed at conception. Whether or not trapped males had
  mated (unknown; owner, 2026-12-03), mating in generation t changes allele
  frequencies only in generation t+1 onward, in both sexes for autosomal
  loci. It could bias generation t's sample only if a male's chance of
  being trapped depended on his mating behaviour. Emergence traps catch
  males on emergence, so this is assumed small.
- A set association is a prediction of the hypothesis, not a measure of
  mating success. Without a contrast set that behaves differently, it can't
  separate sexual selection from other selection on reproduction
  (fecundity, condition).
- BayPass Bayes factors carry no direction, so the test can't separate
  "more competition at high density" from "mate scarcity at low density"
  (Kokko and Rankin 2006, Phil. Trans. R. Soc. B 361:319).
- Per-SNP q-values are limited by the POD's size (`TODO.md`, larger POD).
  A set test pools evidence over many SNPs and depends less on the tail
  the POD can't resolve. Its power is unknown; a null result is not
  evidence against.

## 2. Orthologs

`_R/sexsel-orthologs.R` → `_data/sexsel-orthologs.csv`,
`_data/sexsel-orthologs.txt`.

- Longest protein per gene on each side: *T. gracilentus* transcripts
  grouped by `geneID` in `~/_data/Tgraci_genes.gff3`; *D. melanogaster*
  isoforms in `~/blastdb/Dmel_UniProt` (UniProt UP000000803, 2025-09-22)
  grouped by `GN=` gene name.
- BLASTP, e ≤ 1e-10. Each *T. gracilentus* gene takes its best fly hit
  (highest bit score; one-way best hit, many-to-one; owner, 2026-12-04).
  Genes without a hit are in no set and not in the background.
  Reciprocal best hits (RBH) are flagged but not required.
- Result: 10,779 of 14,548 genes have a best hit (7,854 fly genes);
  7,387 are RBH. Of the region genes, Dhc1 and mRpL46 are RBH; CG1105,
  CG3823, pippin, and FASN3 are one-way best hits whose fly gene's best
  hit is another *T. gracilentus* paralog.
- Gene names are mapped to FlyBase IDs (FBgn) and CG numbers with the
  FlyBase ID tables (section 3 downloads).

## 3. Gene sets

Built from phenotypes and screens rather than GO terms (owner,
2026-12-03: the fertility links were found through phenotypes).
`_R/sexsel-gene-sets.R` → `_data/sexsel-gene-sets.csv`,
`_data/sexsel-gene-sets.txt`.

Inputs (downloads need the owner's approval; to `~/_data/flybase/`, with
the release number recorded):

- FlyBase allele phenotypes (`allele_phenotypic_data_fb_<release>.tsv.gz`)
  and the allele → gene and FBgn ↔ UniProt / CG tables of the same
  release.
- Mummery-Widmer et al. 2009, *Nature* 458:987, Supplementary Table 2,
  genome-wide notum RNAi screen (owner's copy,
  `~/Desktop/41586_2009_BFnature07936_MOESM305_ESM.xls`; copied to
  `~/_data/flybase/`).
- Mohorianu et al. 2017, *RNA* 23:1048, genes whose expression changed
  after exposure to rival males (supplementary table; owner to supply).

Sets (each restricted to genes with a best hit):

| Set | Rule | Background |
|---|---|---|
| Male fertility (primary) | Any allele with phenotype class "male sterile", "male semi-sterile", or "male fertility defective" | All genes with a best hit |
| Female fertility (contrast) | Same for "female …", minus genes in the male set | All genes with a best hit |
| Rival exposure | Differentially expressed after rival exposure at the study's own threshold | Genes with a best hit the study measured, if the table lists them; else all genes with a best hit |
| Bristle shaft (trichogen) | In the 2009 screen, `Bristle_morphology_defects`, `Loss_of_bristles`, or `Hair_cell_duplication` in ≥ 5 scored flies in ≥ 1 line | Genes with a best hit tested in the screen |

Notes on the bristle screen (checked 2026-12-03):

- It scores notum bristle development, not fertility or mating. CG1105's
  "trichogen" annotation likely comes from it (bristle morphology in 7 of
  10 flies in line 28305, 2 of 10 in line 28308).
- Lines for one gene often disagree (RNAi off-target and efficiency
  effects). Sensitivity: ≥ 5 scored flies in every line of the gene.
- The `Homozygous` column ("steril" in 969 lines) is the fertility of the
  homozygous insertion line, not a knockdown phenotype. It is not used.
- 1,450 of the 11,435 screened genes have bristle morphology defects in at
  least one fly.
- Link to mating is indirect: male chironomids find females in swarms by
  sound through plumose antennal hairs, and *Drosophila* courtship uses
  sensory bristles; the screen scores neither. Enrichment of this set alone
  isn't evidence of sexual selection.

Notes on the rival-exposure study (Mohorianu et al. 2017,
doi:10.1261/rna.059246.116): RNA-seq of male head-thorax and abdomen 2,
26, and 50 h after exposure to rival males. Most changes were early, in
sensory genes of the head-thorax; fewer in the abdomen. The authors
suggest different, functionally equivalent genes responded in different
replicates, so the gene list may be noisy. A gene whose expression
responds to rivals is plastic; that doesn't mean its sequence variants are
under sexual selection.

Size rule: a set with < 30 genes carrying SNPs is reported but not
tested. This depends only on set size, not on BayPass results.

## 4. Base rate

Share of genes with a best hit in each set, and in any of the fertility or bristle
sets, beside the 4 of 6 that prompted the test (`TODO.md` item (1)). In
`_data/sexsel-gene-sets.txt`.

## 5. Test

`_R/sexsel-geneset-test.R` → `_data/sexsel-geneset-test.csv`,
`_data/sexsel-geneset-test.txt`.

- SNP statistic: `p_emp` in `_data/baypass-qvalues.rds` (empirical p
  against the POD null shifted by Δ for P(δ); SNPs with median relative
  depth < 0.5 already dropped). Sensitivity: `p_emp_x2` and `p_emp_none`.
- Gene window: gene ± 2 kb. Transcripts with the same `geneID` (e.g. `anno1` and
  `anno2` models of one locus) form one gene; overlapping genes each use
  their own window.
- Gene score: mean −log10(`p_emp`) of window SNPs. Secondary: −log10 of
  the minimum `p_emp`.
- Set score: mean gene score over set genes with ≥ 1 SNP. Enrichment: set
  score / background score.
- Null: 10,000 circular permutations. SNP statistics of one run (setting ×
  covariate × subsample) are shifted along the concatenated contigs by a
  random offset, with gene windows fixed. This keeps linkage, SNP density,
  and SNPs per gene. Permutation p = (1 + # permuted ≥ observed) /
  (1 + 10,000).
- Male − female: difference in enrichment, with the same permutations.

Covariates (owner, 2026-12-03): selection through mating changes
frequencies only through earlier generations.

- `hm_logN_6` (generations t−6 to t−1): primary.
- `logN_lag1` (t−1): sensitivity.
- `logN` (t): negative control. Enrichment here points to larval viability
  or conditions in generation t, or to trapping that depends on mating
  behaviour, not to selection through mating. Over the 17 pools,
  r(`hm_logN_6`, `logN`) = −0.39 and r(`logN`, `logN_lag1`) = 0.22
  (`_R/baypass-covariates.R`).

Runs: 3 covariates × mp050, mp075, mp100 × 3 thinned subsamples, every
result reported. Subsamples are summarised by their median and range,
not selected.

Sensitivity: excluding the windows of the 8 regions in `TODO.md`, so the
result doesn't rest on the genes that prompted it. No gene is removed
from a set by hand.

## 6. What counts as support

- Support: male-fertility or rival-exposure set enriched (permutation
  p ≤ 0.05, median over subsamples) for `hm_logN_6` in at least 2 of the
  3 settings, male − female difference > 0 in the same settings, and not
  enriched only in `logN`.
- Male and female sets both enriched: selection on reproduction in
  general, not specifically sexual.
- Only `logN` enriched: not selection through mating.
- Bristle set enriched alone: not evidence of sexual selection.
- Dhc1's evidence is only with `logN` (p 0.2–0.4 with the other two), so it
  isn't counted among the prompting cases; mRpL46, FASN3, and CG1105 remain,
  each with weak raw-read support (`TODO.md`).

## 7. Confounds

`_R/sexsel-covariates.R` → `_data/sexsel-covariates.txt`. If past
abundance moved with past temperature or food in these 17 generations, an
association could be selection by temperature or food on reproduction,
with density a correlate. Water-temperature anomaly and δ13C (food index)
per generation from the Dryad data of Botsch et al.
(doi:10.5061/dryad.79cnp5j2m; copied to `_data/midge-size-dryad.csv`) are
summarised over the same generations as each abundance covariate and
correlated with it, with missing generations counted. With 17 points only
large |r| is informative. High |r|: density can't be separated from that
variable here (separating it would need BayPass runs with those
covariates). Low |r|: rules out these two variables only. Wing length is
not used: it responds to density, temperature, and food, and as a mean of
trapped males it says nothing about which males mated.

## 8. Checks

- The ortholog table recovers the region genes (CG1105, CG3823, Dhc1, pippin, mRpL46,
  FASN3) with the matches in `_data/regions-context.txt`.
- CG1105 is in the bristle set at the threshold above.
- Set sizes, overlaps, and genes with ≥ 1 SNP printed per set.
- Null: 100 random background sets of the primary set's size give roughly
  uniform permutation p.
- Spike: `p_emp` in the primary set's windows replaced by draws from the
  observed top 1%, to give a rough sense of power.
- Row counts match `baypass-qvalues.rds` per setting × covariate ×
  subsample.

## Changes after approval

2026-12-04, implementation details fixed while building the sets, before
any set was compared with BayPass results:

- Ortholog rule: one-way best hits (owner), replacing RBH.
- FlyBase FB2026_03 has no "male fertility defective" class. Male set:
  "male sterile", "male semi-sterile", or "sterile"/"semi-sterile"
  qualified "male"/"male limited". Female set likewise, plus "female
  sterile germline-dependent". Unqualified "sterile" is not used.
- Alleles map to genes through FlyBase's allele table, else the gene
  symbol before "[" (RNAi and other transgenic alleles are not in that
  table). Alleles from cDNA overexpression constructs ("UAS.c" in the
  superscript) are dropped. All Dmel genes of the alleles in a phenotyped
  genotype get the phenotype.
- Bristle screen: a gene is "tested" if ≥ 1 of its lines has bristle
  scores (lethal lines have none); CG numbers (release 5.7) map to current
  genes through current, then secondary, annotation IDs.
- Region sensitivity: genes whose window comes within 5 kb of one of the 8
  regions are dropped from sets and backgrounds.
- Permutations: SNP statistics are rotated along the SNP order (contigs
  concatenated), so window SNP ranges stay fixed.
- Power check: a share f (1, 2, 5, 10%) of SNPs in the male set's windows
  get statistics drawn from the run's top 1%.
- Rival-exposure set (owner supplied the supplementary tables,
  2026-12-04): Tables S3A (head-thorax) and S3B (abdomen) list genes with
  |offset fold change| > 0.5 between rival and no-rival males in at least
  one of two replicates. Primary (`rival`): same direction in both
  replicates (UU or DD) at any time point in either body part; 433 fly
  genes, 334 *T. gracilentus* genes. Sensitivity (`rival_any`): every
  listed gene (2,175 fly genes, 1,706 *T. gracilentus* genes). Fixed
  before the set was compared with BayPass results. The tables list only
  DE genes, so the background is all genes with a best hit. The support
  rule applies to `rival` as to the male-fertility set; male − female is
  computed only for the fertility sets.
- Of the region genes, only FASN3 is in `rival`. mRpL46's link to rival
  exposure comes from Ellis and Carney 2011 (listed in Mohorianu et al.
  Table S8B), not from Mohorianu et al.'s own DE tables.

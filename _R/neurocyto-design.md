# Gene-set design: neural and cytoskeletal genes and larval abundance

Status: draft, 2026-12-17, for the owner's review. Written before any
gene set was compared with BayPass results (set sizes below use
annotations only). Changes after approval are to be listed at the end
with dates and reasons.

Question: beyond the genes that prompted it, do neural or cytoskeletal
genes carry more evidence of association with larval abundance
(`logN_larval1`) than other genes?

Prompt (owner, 2026-12-17): the genes nearest the 10 top `logN_larval1`
regions are mostly neural or cytoskeletal (Dhc1, kat-60L1, Cyfip, Neto;
`TODO.md`, starvation item). The categories were named after seeing
these genes, so the test must not rest on them (section 4).

## 1. What the test can and can't show

- A set result says whether association evidence is concentrated in a
  category across the genome. It doesn't say which genes are under
  selection or why, and BayPass BFs carry no direction.
- The two categories are broad and overlap (section 3). A result for
  one doesn't exclude the other.
- Power is unknown; a null result is not evidence against.

## 2. Annotation

- Orthologs: one-way best BLASTP hits, e ≤ 1e-10
  (`_data/sexsel-orthologs.csv`; `_R/sexsel-design.md`, section 2),
  mapped from UniProt to FlyBase genes (FBgn) with FlyBase FB2026_03
  `fbgn_NAseq_Uniprot` (lowest FBgn where several, as before), falling
  back to the fly gene's current FlyBase symbol (`fb_synonym`) where the
  UniProt entry isn't in that table (227 genes, Neto among them; rule
  added 2026-12-17 for `_R/top10-category-check.R`).
- GO: FlyBase FB2026_03 `gene_association.fb`
  (`~/_data/flybase/gene_association_fb_2026_03.gaf.gz`, downloaded
  2026-12-17, owner approved). Annotations with a `NOT` qualifier or
  evidence `ND` are dropped; all other evidence codes are kept. Each
  term is extended to its ancestors with GO.db 3.23.1, so a gene is in a
  set if any of its terms is the set's term or a descendant of it.
- Background: *T. gracilentus* genes with a fly best hit that has at
  least one GO annotation (10,186 genes) and at least one SNP in its
  window. Genes without a hit or without GO are in no set and not in
  the background.

## 3. Sets

Fixed before seeing any result. Sizes: *T. gracilentus* genes (before
the SNP requirement and the exclusion of section 4).

| Set | GO terms | Genes |
|---|---|---|
| Neural (primary) | nervous system development (GO:0007399) or synapse (GO:0045202) | 1,583 |
| Cytoskeletal (primary) | cytoskeleton organization (GO:0007010) or microtubule-based process (GO:0007017) | 819 |
| Control | RNA splicing (GO:0008380) | 289 |

The four component terms are reported too, but only the two primary sets count toward support. Neural and
cytoskeletal share 328 genes. The control set has no predicted link to
abundance; it shows whether any well-annotated category of this size
looks enriched (in the sexual-selection test, both male- and
female-fertility genes came out borderline enriched).

## 4. Excluding the prompting genes

The 10 prompting regions: the top 10 `logN_larval1` regions of
`_data/baypass-env-top-regions.csv` (mp075). Every gene whose window
(section 5) lies within 10 kb of one of them is removed from the sets
and the background, in every setting and subsample. This includes the 10
nearest genes the categories were named from (Dhc1, CG7365, kat-60L1,
Cyfip, Dsp1, Neto, Hs3st-A, CG7248, Saft, and one gene without a fly
hit).

What this asks: whether the rest of the tail, outside the regions that
were already seen, still favours these categories. The prompting genes
would otherwise make the sets look enriched by construction. The test
with them included is reported alongside, labelled as not independent.

Limit of the sparse score with this exclusion: it can detect further
strong genes in a category, not confirm the ones already seen. If the
pattern is only the prompting genes themselves, the test will find
nothing, and it can't tell that case from no pattern.

## 5. Test

Reuses `_R/sexsel-geneset-test.R` (`_R/sexsel-design.md`, section 5),
with the sets above.

- SNP statistic: `p_emp` in `_data/baypass-qvalues.rds` (empirical p
  against the POD null shifted for P(δ); SNPs with median relative depth
  < 0.5 already dropped).
- Gene window: gene ± 2 kb; transcripts with the same `geneID` form one
  gene.
- Primary score, sparse (owner, 2026-12-17: the signal may be in a few
  genes): the number of set genes among the top 1% of background genes,
  ranked by −log10(minimum `p_emp`) in the window (~100 genes; about 16
  neural and 8 cytoskeletal genes expected by their share of the
  background). The 1% cutoff is fixed; 0.5% and 2% are reported as
  sensitivity, not used for support.
- Secondary score, shift: mean over set genes of the gene score, mean
  −log10(`p_emp`) of the window's SNPs; enrichment = set mean /
  background mean. Reported, not used for support.
- Null: 10,000 circular permutations per run: the run's SNP statistics
  are shifted along the concatenated contigs by a random offset, with
  gene windows fixed. This keeps linkage, SNP density, and SNPs per
  gene, so longer genes (more SNPs, a higher maximum by chance) are
  compared with themselves. Permutation p = (1 + # permuted ≥ observed)
  / (1 + 10,000).
- Covariates: `logN` (`logN_larval1`, generation t; primary) and
  `logN_lag1` (`logN_adult1`, t − 1; reported for comparison).
  `hm_logN_6` is not used (owner, 2026-12-17).
- Runs: mp050, mp075, and mp100 × 3 thinned subsamples; every result
  reported. Subsamples are summarised by their median and range, not
  selected.

## 6. What counts as support

Fixed before running. With 2 primary sets and the sparse score only, a
primary result counts at permutation p ≤ 0.025 (0.05 / 2).

- Support for a pattern: neural or cytoskeletal set, sparse score, with
  the prompting genes excluded, p ≤ 0.025 (median over subsamples) for
  `logN_larval1` in at least 2 of the 3 settings, and the control set not
  meeting the same rule.
- Control set also enriched: the result reflects a general bias of
  annotated categories, not neural or cytoskeletal genes.
- Enriched only with the prompting genes included: no pattern beyond
  the genes already seen.
- Enriched for `logN_adult1` as well: reported as such; it doesn't
  change the rule for `logN_larval1`.

## 7. Outputs

`_R/neurocyto-geneset-test.R` (or `_R/sexsel-geneset-test.R` with these
sets as an option) → `_data/neurocyto-gene-sets.csv`,
`_data/neurocyto-geneset-test.{csv,txt}`.

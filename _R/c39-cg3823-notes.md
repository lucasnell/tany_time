# Could the CONTIG39 ~3.62 Mb genes affect reproduction?

Notes, 2026-12-30. The region is the best-supported one for adult abundance
(`logN_adult1`, the parents' generation, t − 1) in the 21-pool BayPass scan.
It isn't a significant result: these runs have no null.

**Short answer:** no study found links these genes, or insect CRAL-TRIO
proteins in general, to reproduction. The routes below are hypotheses. In our
RNA-seq, two of the three genes are mainly expressed in juveniles, not adult
males; females and eggs weren't sampled. The mosquito relative
AGAP002835 is expressed in male accessory glands, which make seminal fluid; this
is the only reproductive link found, and it is by expression only. Its ortholog
is g_7008, which is outside the associated haplotype.

## The genes

- The associated haplotype spans three neighbouring copies of a gene family
  (g_7010, g_7011, g_7012) and g_7013 (`_data/c39_362-haplotype.txt`). Its
  rarer form carries a strongly diverged stretch between g_7012's 3′ end and
  ~340–430 bp upstream of g_7011, where a g_7011 promoter could be
  (`_data/c39-junction.txt`). So a change in expression is as plausible as a
  change in protein. Neither has been tested.
- The rarer form is more common after abundant parent generations.
- **The signal is at g_7011 and g_7012, not g_7010** (21 pools,
  `_data/c39-genes-n21.txt`). Largest BF: g_7011 27.8 dB, the gap between them
  49.6, g_7012 29.2, just past g_7012 58.5 (the top SNP), but g_7010 7.3 and
  g_7013 4.9. g_7010 is at the haplotype's edge: 5-7 of its 32 SNPs are linked
  to the lead SNPs.
- Best fly match: CG3823 (FBgn0029863). 19 *T. gracilentus* genes have CG3823
  as their best match: 12 in this tandem cluster (CONTIG39 3.606–3.641 Mb), 6
  more ~1 Mb away on CONTIG39 (4.66–4.68 Mb), and 1 on CONTIG42.
- **They aren't CG3823's direct counterparts** (`_data/c39-cg3823-blast.txt`):

  | *T. gracilentus* gene | Identity to CG3823 | Identity to AGAP002835 |
  |---|---|---|
  | g_7008 | 41% | 41% |
  | g_7009 | 43% | 38% |
  | g_7017 | 39% | 43% |
  | **g_7010** | 32% | 28% |
  | **g_7011** | 33% | 30% |
  | **g_7012** | 32% | 31% |

  *Anopheles gambiae* AGAP002835's best fly match is CG3823 (46%). What is
  known about either gene may not hold for g_7010–7012.
- **AGAP002835 is the closest *A. gambiae* match to g_7010 and g_7011, but not
  their ortholog** (`_data/c39-agam-orthologs.txt`). g_7012 matches it and
  AGAP002559 equally well (142 bits each). AGAP002835 is the best *A. gambiae*
  match of nearly every copy in the cluster; its own best match is g_7008, and
  OrthoFinder puts g_7008 with its *A. stephensi* counterpart, one copy per
  species. AGAP002559's ortholog is on CONTIG41 (76% identical).
- OrthoFinder places g_7010 in one group, and g_7011 with g_7012 in another,
  both with chironomid genes only (14 species, 3 of them mosquitoes). So they
  probably have no one-to-one mosquito counterpart: copies made in the midge
  lineage, or ones too diverged to place.

## What the protein family does

- All have a CRAL-TRIO (Sec14-like) domain, which carries small fat-soluble
  molecules inside cells. Family members bind retinal, inositol lipids, or
  vitamin E, but little is known about what the insect proteins bind [1].
- CG3823's functions in FlyBase (phosphoinositide binding, lipid transfer
  between membranes, late endosome) are all inferred from similarity.
- VectorBase and UniProt call AGAP002835 "alpha-tocopherol transfer
  protein-like" or "CRAL-TRIO domain-containing". The vitamin E part is weak:
  of the family members tested, only the true vitamin E transfer protein bound
  it strongly enough to be its likely carrier [2].

## Evidence bearing on reproduction

| Evidence | Direction |
|---|---|
| The fly CG3823 insertion allele KG09752 is viable and fertile (FlyBase) | Against, for CG3823 |
| CG3823 expression is low in testis (index −1.18; FlyBase) | Against a testis role, for CG3823 |
| Association is with the parents' abundance, not the larvae's | Allows a role in mating or in what parents pass on; doesn't show one |
| Literature searches (2026-12-30) for CRAL-TRIO with ovary, eggs, testis, seminal fluid, mating, or juvenile hormone in insects | Nothing found |

## Possible routes (hypotheses, most to least plausible)

1. **Seminal fluid or accessory-gland function in males.** Added after the
   *Anopheles* data below, which are its only support. The timing fits (mating
   happens in the parents' generation), but g_7012 and g_7010 are barely
   expressed in our adult males, so it would have to act through g_7011, and
   AGAP002835's ortholog is g_7008, outside the haplotype.
2. **Egg provisioning.** Moving lipids or antioxidants into eggs, or out of the
   stores that supply them. It would matter most if adults feed little, so that
   eggs depend on larval reserves (not checked for *T. gracilentus*).
   Crowded or food-limited generations could then favour different alleles.
   AGAP002835 is nearly absent from female reproductive tissue, so for the
   family this could only work through other tissues.
3. **Hormone or pheromone chemistry.** These molecules are fat-soluble too.
   Juvenile hormone controls egg production in many insects, but flies and
   mosquitoes rely more on ecdysteroids [3]. Nothing found ties CRAL-TRIO
   proteins to either.
4. **Vision during swarming.** The fly relative PINTA carries the visual pigment
   and is needed for vision [4]. PINTA is a different family member, so this is
   the weakest link.

A role unrelated to reproduction is just as possible, e.g., parents' condition
or lipid use, with the timing reflecting something that changes along with the
parents' abundance. So is chance.

## Expression in *T. gracilentus*

Script `_R/c39-expression.R`, output `_data/c39-expression.txt`. One RNA-seq
library per stage (whole-body adult males; juveniles), so this describes the
two libraries and isn't a test. Reads were assigned by sequence unique to each
copy. Percentiles are among 980 random control genes.

| Gene | Adult male reads (percentile) | Juvenile reads (percentile) | Bias (>= 4-fold) |
|---|---|---|---|
| g_7010 | 92 (32) | 229 (24) | None |
| g_7011 | 471 (52) | 4,470 (75) | Juvenile, ~5-fold |
| g_7012 | 9 (12) | 1,982 (60) | Juvenile, ~100-fold |

- **g_7012 is nearly silent in adult males** (below the 10-read cutoff for
  "expressed"), so a role in adult males is unlikely.
- **g_7011 is mainly juvenile**, but adult males express it at a middling
  level, so a male role isn't ruled out.
- **g_7010 is low in both.**
- Juvenile bias is common (28% of controls), so it isn't special to this
  region. Other copies in the cluster are adult-biased (g_7014, g_7015,
  g_7016, and g_7019), so the copies differ in when they are used.
- This leans away from a role in adult males and towards one in juveniles,
  e.g., lipid use or storage during growth. That could still affect
  reproduction through the reserves adults emerge with. It says nothing about
  females, ovaries, or eggs, or about tissue.
- Not controlled: the haplotypes carried by the RNA-seq animals are unknown,
  and reads from a copy that differs from the assembly are partly missed.

## Expression of AGAP002835 in *Anopheles gambiae*

From VectorBase's "RNA-Seq Transcription Summary" graph (owner, 2026-12-30).
Values were read off the graph by eye, and its points don't name the samples.
TPM: transcripts per million.

| Samples | log2(TPM + 1) | ~TPM |
|---|---|---|
| Antennae and maxillary palps (Hodges 2014) | 3.9, 5.7 | 14, 52 |
| Chemosensory appendages, both sexes (Pitts 2011) | 2.9-7.5 | 6-180 |
| Whole body, blood-meal study (Vannini 2014) | 3.3 | 9 |
| Male reproductive organs (Izquierdo 2019) | 2.1, 5.1 | 3, 33 |
| Testes, unmated and mated (Pitts 2014) | 1.0, 1.3 | 1, 1.5 |
| Sex tissues vs. carcass (Papa 2017) | two groups: 0-0.7 and 3.4-6.3 | 0-0.6 and 10-80 |
| Gut regions, sugar-fed females (Hixson 2022) | 0-0.2 | ~0 |

- Highest in some chemosensory samples; near zero in gut.
- The source tables name the samples (`_R/c39-papa-expression.R` ->
  `_data/c39-papa-expression.txt`):

| Reproductive samples | Expression |
|---|---|
| Male accessory glands vs. testes (Izquierdo 2019) | 32.5 vs. 3.3 TPM |
| *A. gambiae* (Papa 2017): female carcass, female reproductive tissue, male carcass, male reproductive tissue | 13, 0.5, 12, 37 CPM (counts per million) |

- **AGAP002835 is expressed in male accessory glands, ~10 times more than in
  testes, and is nearly absent from female reproductive tissue.** Accessory
  glands make most of the seminal fluid.
- Papa et al. class it as male-reproductive ("specific" in *A. gambiae* and
  *A. albimanus*, "strong" in *A. arabiensis*, unbiased in *A. minimus*). In
  *A. gambiae*, 684 of 10,712 expressed genes (6%) are in the "specific" class.
- It isn't restricted to that tissue: carcass and antennae express it too.
- Expression in a gland doesn't show that the protein is in seminal fluid or
  affects fertility.
- AGAP002835's ortholog is g_7008, not g_7010-7012 (28-31% identical), so this
  says little about them. g_7008 is expressed in our adult males (73rd
  percentile) and juveniles (61st), and is outside the haplotype. In *T. gracilentus*, g_7012 is nearly silent in adult males and
  g_7010 is low; g_7011 is the only one of the three at a middling level. The
  adult-male-biased copies nearby (g_7014, g_7015, g_7016, and g_7019) fit a
  male role better, but the haplotype doesn't include them.

## What would help

1. Expression of each copy in dissected male accessory glands and testes.
2. Expression of g_7010–7012 in females, ovaries, or eggs. The existing adult
   RNA sample is males only, because adult females can't be told apart by
   species.
3. Expression by haplotype: does the diverged stretch change g_7011's
   expression?
4. The 2016–2026 samples, to test whether the haplotype follows the parents'
   abundance again. This comes before any functional work.

## RNA-seq from other chironomids

NCBI SRA search of 2026-12-30 (`_R/chironomid-sra-search.R` ->
`_data/chironomid-sra.csv`). Counterparts are from OrthoFinder
(`_data/c39-agam-orthologs.txt`). *Polypedilum* and *C. dilutus* are analysed
below; the others aren't.

| Study | Species | Useful libraries | Counterparts |
|---|---|---|---|
| SRP256509 | *Belgica antarctica* | Male and female accessory glands (2 each), whole males (3), females before (3) and after (3) laying | g_7010 (Bant005172); none for g_7011 and g_7012 |
| DRP002405 | *Polypedilum vanderplanki* | Eggs, larvae, pupae, adult male, adult female (1 each) | g_7010 (Pvan013115); g_7011 and g_7012 share one (Pvan011991) |
| SRP153591 | *Chironomus dilutus* | Four larval instars, pupae, adult male, adult female (1 each) | Through *C. tentans*: g_7010 (Cten013898); g_7011 and g_7012 (Cten018468, Cten018469) |
| ERP112475 | *Clunio marinus* | Head and abdomen of males, females, and larvae (2 each) | g_7010 (four copies); none for g_7011 and g_7012 |
| SRP580857 | *Propsilocerus akamusi* | Fat body, midgut, Malpighian tubules, hemolymph (1 each) | g_7010 (Paka013309); none for g_7011 and g_7012 |

No ovary or testis libraries were found. *Polypedilum* and *C. dilutus* matter
most, because only they cover g_7011 and g_7012, where the signal is.

### Results: *Polypedilum* and *C. dilutus*

`_R/chironomid-expr.R` -> `_data/chironomid-expr.txt`. Whole bodies, one library
per stage or sex, so not a test. Scaled reads (percentile among ~1,000 control
genes):

| Counterpart of g_7011 and g_7012 | Eggs | Larvae | Pupae | Male | Female |
|---|---|---|---|---|---|
| *Polypedilum* Pvan011991 | 16 (37) | 100 (58) | 8 (30) | 256 (80) | 13 (42) |
| *C. dilutus* copy 1 (Cten018468) | - | 127 (66) | 290 (80) | 568 (90) | 265 (77) |
| *C. dilutus* copy 2 (Cten018469) | - | 108 (64) | 9 (32) | 58 (57) | 26 (46) |

Larvae: 4th instar for *C. dilutus*.

- All three are higher in males than females: ~20-fold in *Polypedilum*, but
  ~2-fold in *C. dilutus*, below the preset 4-fold cutoff. In *Polypedilum*, 21%
  of control genes pass the same male-over-female cutoff.
- Low in *Polypedilum* females and eggs, so no sign of loading into eggs. Those
  eggs already express hemoglobin at larval levels, so they include late embryos
  and say little about what mothers deposit.
- *T. gracilentus* differs: g_7011 and g_7012 are higher in juveniles than in
  adult males; two of these three counterparts are higher in males than larvae
  (2.6- and 4.5-fold).
- Label checks passed except one: sperm-tail genes (tektins) weren't higher in
  the *Polypedilum* male (0.6-fold). Yolk protein was 137-fold higher in the
  female, so the sexes aren't swapped, but that male may have had little active
  testis.
- **Conclusion: this doesn't tell us what g_7011 and g_7012 do.** The
  stage pattern differs between *T. gracilentus* and these midges, and between
  the two *C. dilutus* copies, so expression in relatives can't be carried over.
  With one library each, real differences between species can't be told from
  differences in the samples. No female *T. gracilentus* were sequenced, so the
  male-over-female pattern can't be checked in the species of interest.

## Wording for the talk

"A cluster of lipid-carrier genes of unknown function." Don't claim a
reproductive role.

## References

Read as abstracts only.

1. Smith & Briscoe 2015, *Insect Biochem. Mol. Biol.* 62:168–173.
   [Molecular evolution and expression of the CRAL_TRIO protein family in insects](https://consensus.app/papers/details/w:3dc768e9-68a3-44ef-9bfe-8a8c1cf431e2/)
2. Panagabko et al. 2003, *Biochemistry*.
   [Ligand Specificity in the CRAL-TRIO Protein Family](https://consensus.app/papers/details/w:d31a6bf1-9bea-4fee-b160-873cdaf3fd0a/)
3. Roy et al. 2017, *Annu. Rev. Entomol.*
   [Regulatory Pathways Controlling Female Insect Reproduction](https://consensus.app/papers/details/w:7568704e-0eaf-443c-bf33-32656141fa5e/)
4. Macias-Muñoz et al. 2017, *Genome Biol. Evol.*
   [Copy Number Variation and Expression Analysis Reveals a Nonorthologous Pinta Gene Family Member Involved in Butterfly Vision](https://consensus.app/papers/details/w:1a5990ca-05ad-4c39-9aa2-25b6ad6ba755/)

Gene records: [FlyBase FBgn0029863](https://flybase.org/reports/FBgn0029863),
[UniProt Q9W408](https://www.uniprot.org/uniprotkb/Q9W408) (CG3823),
[UniProt Q7QCW6](https://www.uniprot.org/uniprotkb/Q7QCW6) (AGAP002835),
[VectorBase AGAP002835](https://vectorbase.org/vectorbase/app/record/gene/AGAP002835).

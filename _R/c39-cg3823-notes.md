# Could the CONTIG39 ~3.62 Mb genes affect reproduction?

Notes, 2026-12-30. The region is the best-supported one for adult abundance
(`logN_adult1`, the parents' generation, t − 1) in the 21-pool BayPass scan.
It isn't a significant result: these runs have no null.

**Short answer:** no study found links these genes, or insect CRAL-TRIO
proteins in general, to reproduction. The routes below are hypotheses. In our
RNA-seq, two of the three genes are mainly expressed in juveniles, not adult
males; females and eggs weren't sampled.

## The genes

- The associated haplotype spans three neighbouring copies of a gene family
  (g_7010, g_7011, g_7012) and g_7013 (`_data/c39_362-haplotype.txt`). Its
  rarer form carries a strongly diverged stretch between g_7012's 3′ end and
  ~340–430 bp upstream of g_7011, where a g_7011 promoter could be
  (`_data/c39-junction.txt`). So a change in expression is as plausible as a
  change in protein. Neither has been tested.
- The rarer form is more common after abundant parent generations.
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

1. **Egg provisioning.** Moving lipids or antioxidants into eggs, or out of the
   stores that supply them. It would matter most if adults feed little, so that
   eggs depend on larval reserves (not checked for *T. gracilentus*).
   Crowded or food-limited generations could then favour different alleles.
2. **Hormone or pheromone chemistry.** These molecules are fat-soluble too.
   Juvenile hormone controls egg production in many insects, but flies and
   mosquitoes rely more on ecdysteroids [3]. Nothing found ties CRAL-TRIO
   proteins to either.
3. **Vision during swarming.** The fly relative PINTA carries the visual pigment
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

## What would help

1. VectorBase expression data for AGAP002835: ovary, females before and after
   a blood meal, males vs. females, and before vs. after mating. It is only
   28–31% identical to g_7010–7012, so it speaks to the family.
2. Expression of g_7010–7012 in females, ovaries, or eggs. The existing adult
   RNA sample is males only, because adult females can't be told apart by
   species.
3. Expression by haplotype: does the diverged stretch change g_7011's
   expression?
4. The 2016–2026 samples, to test whether the haplotype follows the parents'
   abundance again. This comes before any functional work.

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

# TODO

## Next

- [x] **Raw-read and linkage checks of the top 21-pool SNPs (done
      2026-12-30).** The 16 top-10 SNPs that passed the repeat screen,
      plus Dhc1 (`_R/n21-top-snps.R`); rules in the script headers, set
      before running. Raw reads (`_R/n21-snp-raw-reads.R` →
      `_data/n21-snp-raw-reads.txt`; "holds" = every usable anchor has
      raw-mapped r >= 0.7 and at least two-thirds of the mapped r with
      abundance): larval, holds for CONTIG39:3,418,261 and Dhc1; partly
      CONTIG45:10,372,897, CONTIG37:3,153,966, CONTIG44:7,363,697; fails
      CONTIG44:8,095,639 (raw r 0.45-0.49 vs. 0.85) and
      CONTIG45:8,316,876 (allele on a diverged haplotype, whose sequence
      gives 0.38-0.49 vs. 0.68). Adult, holds for CONTIG39 ~3.62 Mb,
      CONTIG39:2,621,670, CONTIG44:4,204,463, CONTIG44:10,849,538,
      CONTIG43:1,725,172, CONTIG33:1,770,736; partly CONTIG36:186,849 and
      CONTIG31:198,421; fails CONTIG8:86,310; CONTIG41:4,594,922 fails by
      the rule (70% of reads "other"), but the assembly's sequence there
      follows the mapped frequency (r -0.96) and abundance (0.77).
      Linkage (`_R/n21-haplotypes.R` → `_data/n21-haplotypes.txt`; |r| >=
      0.70, >= 3 linked SNPs = haplotype): 10 of 17 are haplotypes, as
      are 54% of random SNPs; only CONTIG39 ~3.62 Mb has many high-BF
      linked SNPs (13 of 27 >= 20 dB; <= 2 elsewhere). Both are
      in the 21-pool SNP report page (artifact) with numbered notes.
      Owner, 2026-12-30: the Dhc1 association is dismissed as chance.
      All checks together (2026-12-31, `_data/n21-other-regions.txt`):
      besides CONTIG39 ~3.62 Mb, only CONTIG44:10,849,538 (adult; in the
      Patched-related gene) passes everything, with thinner support
      (2 amino-acid changes 3 bp apart; r -0.61; 9.8 dB with 17 pools);
      CONTIG39:2,621,670 (adult; intergenic) has one linked SNP but a
      high-BF indel 57 bp away that also holds in raw reads.
      Extended to all 105 regions >= 30 dB (2026-12-31,
      `_data/n21-evidence.txt`; the top-10 larval list had been cut among
      ~12 regions tied at the BF ceiling): 41 pass the repeat and raw-read
      checks (32 larval, 9 adult); only CONTIG39 ~3.62 Mb has many linked
      strong variants. Summary page: `_plots/n21-evidence-report.html`.
- [ ] **What could the CONTIG39 ~3.62 Mb genes do (owner,
      2026-12-30)?** g_7010-7012 are CRAL-TRIO (Sec14-like) proteins,
      which carry small lipids inside cells; best fly match CG3823, whose
      best A. gambiae match is AGAP002835 (46%). But the closest T.
      gracilentus relatives of both are other copies in the cluster
      (g_7008, g_7009, g_7017; 38-43%), not these (28-33%), so function
      can't be read across (`_data/c39-cg3823-blast.txt`; notes in
      `_R/c39-cg3823-notes.md`). No study found
      links insect CRAL-TRIO proteins to reproduction; fly CG3823 mutants
      are viable and fertile, and it's low in testis (FlyBase). Expression
      (done 2026-12-30, `_data/c39-expression.txt`; one library per stage,
      adults all males): g_7012 is nearly silent in adult males and
      ~100-fold higher in juveniles, g_7011 ~5-fold higher in juveniles,
      g_7010 low in both. Leans away from an adult-male role; females and
      eggs not sampled. In Anopheles, AGAP002835 is expressed in male
      accessory glands (~10x testes) and nearly absent from female
      reproductive tissue (`_data/c39-papa-expression.txt`): the only
      reproductive link found, by expression. But AGAP002835's ortholog is
      g_7008, outside the haplotype; g_7010-7012 group with chironomid
      genes only (`_data/c39-agam-orthologs.txt`). In
      Polypedilum and Chironomus dilutus (done 2026-12-30,
      `_data/chironomid-expr.txt`; one library each), the g_7011/7012
      counterparts are higher in males than females (~20-fold and
      ~2-fold) and low in Polypedilum females and eggs: but T.
      gracilentus has the opposite male vs. juvenile pattern, so this
      doesn't show what g_7011 and g_7012 do. Belgica accessory glands not run
      (cover only g_7010, which has no signal, `_data/c39-genes-n21.txt`).
- [x] **1. Report page for the 21-pool indels (done 2026-12-30).**
      `_plots/baypass-n21-indel-report.html`
      (`_R/baypass-n21-indel-report-data.R`; private claude.ai artifact
      "BayPass 21-pool indel scan"), with the raw-read results and repeat
      flags below.
- [x] **1b. Raw-read check of the top 21-pool indels (done 2026-12-30).**
      `pool_set <- "n21"` in `_R/indel-raw-reads.R` →
      `_data/indel-raw-reads-n21.txt` (40 indels, 21 pools). Most hold
      up: median raw-mapped r 0.79-0.85; median |r| with the covariate
      falls from 0.65-0.68 mapped to 0.50-0.56 raw, same sign 87-95%.
      At 20 of 78 anchors raw and mapped disagree; the reads there
      (`_R/indel-raw-other-n21.R` → `_data/indel-raw-other-n21.txt`, post
      hoc) mostly carry the indel on a haplotype with other changes
      nearby, whose share matches the mapped frequency. Not to be
      interpreted: CONTIG20:300,597 (top larval; no read has the
      assembly's allele), and by the repeat screen CONTIG41:4,559,667
      (top adult) and CONTIG32:1,864,107. Weak in raw reads:
      CONTIG44:6,630,796 (r -0.17 and -0.21 vs. -0.59 mapped) and
      CONTIG37:508,473. The 13-bp insertion on the CONTIG39 ~3.62 Mb
      haplotype (3,622,018) isn't specific to the rare haplotype: ~60%
      of reads carry it (mapped: 12%) and its raw frequency doesn't track
      abundance (r 0.00); the one insertion-bearing sequence that does
      (12% of reads, r 0.79) is the rare haplotype found from read ends.
- [x] **2. Repeat screen of the top 21-pool SNPs and indels (done
      2026-12-30).** `_R/n21-repeat-screen.R` →
      `_data/n21-repeat-screen.txt`; rule set beforehand: >= 1 copy
      elsewhere covering the position, >= 100 bp at >= 90% identity.
      Four of the top 10 larval SNP regions are in repeated sequence and
      shouldn't be interpreted: CONTIG45:3,164,371 and 3,163,085 (27
      tandem copies each), CONTIG35:254,650 (1 copy, 98%), and
      CONTIG39:3,228,242 (1 copy, 100%, within 10 kb). None of the adult
      SNP regions, including CONTIG39 ~3.62 Mb. Indels: CONTIG41:4,559,667
      (top adult; 1 copy, 92%) and CONTIG32:1,864,107 (1 copy, 90%).
      Over the top 50 lists repeats aren't clearly in excess of random
      SNPs (10% larval, 0% adult vs. 5%). Flagged in the artifact
      "BayPass 21-pool scan". The 17-pool top SNPs won't be screened: the
      January 2027 talk reports the 21-pool results (owner, 2026-12-30).
- [ ] **ABC: low-cost checks only (owner, 2026-12-16).** Immigration
      is no longer claimed (owner, 2026-12-16: withdrawn until the error
      model is fixed), and the ABC stays out of the January 2027 talk;
      the owner judges the crash question likely unanswerable with this
      dataset, so only low-cost checks follow. Power check
      (`_R/abc-power-check.R` → `_data/abc-power-check.txt`; reference
      table only, no observed statistics): M1 vs. M4 out-of-bag error
      0.43 with the 235 statistics, 0.41 with 26 drift statistics added
      (fits of pairwise F_ST to trap-count drift, as
      `_R/ne-model-check.R`), 0.40 with those alone. Crash-driven Ne is
      detected only when the drift it causes over the sampled span,
      D = Σ 1 / (2 Ne_g), is >= 1e-3 (P(called M1) 0.68 vs. 0.12 for
      constant Ne at that D; 0.82 vs. 0 at D >= 0.01); below 1e-3 the
      forest is at chance (0.55-0.58 for both). D >= 1e-3 from the
      2003-2005 crash needs Ne of roughly <= 1,500 in its lowest
      generations. The drift fits of `_data/ne-model-check.txt` imply
      D ≈ 3-5e-4 (constant Ne: 1.17e-5 × 46; trap-count models:
      c × Σ 1 / (N + m)), below that threshold. Grouped crash-driven
      (M1, M2, M5) vs. constant (M3, M4): error 0.35, but constant is
      called crash-driven 82% of the time (M2 vs. M3 are
      indistinguishable), so it's uninformative.
      Earlier record (2026-12-15):
      Decide how to handle the ABC result (owner; first item,
      2026-12-15). The `older` variant (one size change before 1977)
      gives P(immigration) 0.872, below the design's 0.9 rule, so the
      main run's support for immigration rests on a constant size before
      1977 (`_data/abc-results.txt`, section 7; details under the ABC
      item below). Options: (a) report it as unresolved: immigration is
      favoured only if size was constant before 1977; (b) posterior
      predictive checks of `older` (needs the fixed-parameter job mode,
      `abc-sim.py --fix`, not written); (c) run the other variants
      (`power`, `widen`, `mu`); (d) leave the ABC out of the January 2027
      talk. Decided 2026-12-16 (above): (d); (b) and (c) on hold, as
      they aren't low-cost (cluster time, and the error model would need
      fixing first).
      Outside checks (2026-12-15): the rare-allele excess that carries
      the immigration result depends on which sites count as segregating.
      npstat (SNAPE SNPs only) gives π / θ_W − 1 > 0 in all 17 pools; the
      ABC statistics, < 0 in 14 (`_data/abc-npstat-check.txt`; 14-24% of
      the ABC's segregating sites aren't SNAPE calls, 65-83% of those rare
      in most pools). Sequencing errors cluster at sites: >= 2 reads of a
      third or fourth base occur 9-34x as often as the simulations' error
      model gives, and 7,449 such sites recur in >= 2 pools vs. 2.8
      expected (`_data/abc-error-cluster-check.txt`); 60-80% of them are at
      SNAPE SNPs (maybe real third alleles), and a site-specific error
      recurring in all pools becomes the second allele, so this can't
      size the effect on the ABC statistics. The gap to explain is ~0.1 in
      rare share (~40,000 sites per pool). Open: an error model with
      per-site rates, or statistics robust to it (e.g., minor allele >= 3
      reads, or minor allele frequency >= 0.05 only).

- [ ] **Trajectory model paused (owner, 2026-12-16) until the
      2016-2026 samples are sequenced.** The simulation study finished
      (details under the trajectory item): per-SNP fits behave, but
      power is low with 21 pools (s = 0.02: 0.32-0.40 at alpha 0.01;
      s <= 0.01: <= 0.09), and the `ashr` mixture finds nothing at 1%
      selected SNPs even when its null is calibrated. Needed before any
      real-data run: a null of the right width (false positives
      1.1-1.2x nominal at 0.01, up to 2x at 0.001, because the null
      from the stage-1 estimates is too narrow; options: drift from
      outside the model, e.g. the pairwise estimate of
      `_R/ne-model-check.R` re-estimated per simulated replicate, or
      stage-1 uncertainty carried into the null; not chosen). Not
      before the January 2027 talk. Still pending: sync LAN_4TB_SSD to
      lan_images4 (`balsel/`, `tsim/`, `abc/sims/` older outputs,
      `pool-qc-extra/`, `nonsn-checks/`, `baypass-beta/`, 3 SNAPE
      archives).

- [ ] **Results for the January 2027 talk (owner, 2026-12-17: wants
      results to present, estimates rather than more yes/no tests).**
      - Effective size through the crashes (`_R/ne-bound-design.md`,
        `_R/ne-bound.R` → `_data/ne-bound.txt`): pairwise divergence
        fit with drift split into normal and crash generations (SN + KS
        < 1,000: 12 generations in 1992-2015), 1-Mb block bootstrap.
        Harmonic-mean Ne over the crash generations: ~14,000 (mp050) to
        17,000 (mp075), one-sided 97.5% lower bound ~9,300-10,400; over
        the 4 deepest generations (SN + KS < 100) >= ~3,200-3,600;
        drift in normal generations estimated at 0 (Ne_normal >=
        ~37,000-78,000). Placebo (added after the first results): random
        sets of 12 generations fit almost as well (p 0.07-0.14), so the
        data don't show that drift is concentrated in the crashes; the
        result is the bound, i.e. even attributing all drift to the
        crashes, Ne stayed above ~9,000 while the traps caught
        <= ~300 midges per generation.
      - Connectivity figure (`_R/plot-connectivity.R` →
        `_plots/connectivity-fst.{pdf,svg}`): 2019 pools only; F_ST
        between Mývatn sites 0.0004-0.0006, Mývatn vs. nearby lakes
        0.0009 (Svartárvatn, 33 km) to 0.0031 (Víkingavatn, 55 km),
        rising with distance.
      - Dhc1 figure (`_R/plot-dhc1.R` → `_plots/dhc1-snp.{pdf,svg}`):
        frequency vs. larval abundance, mapped r = -0.82, raw reads
        -0.78 and -0.79; time series beside it.
        Checks (`_R/dhc1-checks.R` → `_data/dhc1-checks.txt`,
        2026-12-19, post hoc): not carried by the small pools (14
        pools of 40 males r = -0.79; slope given log(males per pool)
        -0.104 vs. -0.101 without; leave-one-out r -0.76 to -0.87).
        The SNP is synonymous (GTT/GTA, Val 2956; Val in fly Dhc1 and
        human DNAH5), in the AAA4 motor domain by alignment to DNAH5.
        Figure retitled "A synonymous SNP in Dhc1" (2026-12-19).
        Neighbours (`_R/dhc1-region.R` → `_data/dhc1-region.txt`): 13
        of Dhc1's other 355 SNPs have BF >= 10 dB and 3 >= 20 dB
        (genome 99.9th percentile 18 dB), from -1 kb to +6 kb; none
        beyond the null; no indel within 20 kb above 8 dB.
        Haplotype (`_R/dhc1-haplotype.R` → `_data/dhc1-haplotype.txt`;
        membership |r| >= 0.73 with the focal SNP, the genome 99th
        percentile for SNPs 1-20 kb apart; rule set before running):
        only the SNP 72 bp away (r 0.96, BF 23 dB, also synonymous,
        Phe) is linked by the rule; 3 SNPs at +5.6 kb (r -0.77 to
        -0.85) fall just short (bin P 0.0013 vs. 0.001). The other
        high-BF neighbours have r 0.43-0.68, about what shared
        association with logN alone gives, so the data can't say
        whether they are the same haplotype partly broken by
        recombination or separate signals. No ~7-kb haplotype claim:
        the figure stays on the single SNP, caption naming the 72-bp
        neighbour. Linked BF is expected under drift too.
        Size of changes (`_R/dhc1-magnitude.R` →
        `_data/dhc1-magnitude.txt`, 2026-12-19): in the 5 years with
        a and b pools, T rises a → b each time (b always less
        abundant); mean change in logit frequency 1.41 (SE 0.34) per
        generation, i.e. T carriers ~4x as fit, far beyond codon-usage
        selection (Ne s ~ 1 in Drosophila). If real, the cause is a
        linked variant of very large effect or something not captured
        by pool frequencies, not the synonymous site's translation.
        logN slope unchanged with cohort in the model (-0.096 vs.
        -0.101). Out-of-sample test: the 2016-2026 samples should show
        T higher in low-abundance generations.
        Filtered linked variant? (`_R/dhc1-unmasked.R` →
        `_data/dhc1-unmasked.txt`, unmasked SNAPE counts +/- 50 kb):
        of 1,897 variant sites dropped before BayPass and testable,
        2 pass the linkage cut, both rare (max frequency 0.17 and
        0.21), too rare to drive changes of ~0.4; 30 untestable, none
        within 1 kb; no 500-bp window's depth tracks the SNP (max |r|
        0.65), so no deletion haplotype. Not excluded: insertions or
        sequence absent from the reference. Vs. all SNPs
        (`_R/dhc1-pair-null.R` → `_data/dhc1-pair-null.txt`): its a → b
        changes are at the 99.96th percentile (mean |change|) and 4 of
        237,153 similar-frequency SNPs move as consistently, but it was
        picked for its association with logN, which is lower in every
        b, so this isn't independent evidence. Leading reading: the
        extreme of ~1M tests (no SNP at q <= 0.10), with an unmapped
        linked insertion the remaining biological option.
        Insertion check (`_R/dhc1-insertion-reads.sh`,
        `_R/dhc1-insertion.R` → `_data/dhc1-insertion.txt`, 2026-12-19):
        read pairs from the SNP +/- 1.6 kb and the +5.6 kb cluster,
        17 pools, placed by reference 31-mers. No junction (clipped
        reads; 8 found, |r| <= 0.49), orphan-mate bin (|r| <= 0.48),
        or small indel (|r| <= 0.45) tracks the SNP. No linked insertion
        there; the remaining reading is chance. Settled until the
        2016-2026 samples.
      - CONTIG39 ~3.62 Mb (owner, 2026-12-22; top with adult abundance
        with 17 and 21 pools; same scripts, `locus_name <- "c39_362"`,
        `_R/locus-settings.R`; focal SNP 3,621,862, the region's highest
        17-pool BF). A real haplotype, unlike Dhc1: 37 linked SNPs over
        4.8 kb (3,619,052-3,623,859; median pairwise |r| 0.75), across
        three tandem CG3823 paralogs (g_7010-7012; CG3823: predicted
        lipid-binding, late endosome; viable and fertile mutants) and
        g_7013; haplotype r with logN_lag1 -0.83, -0.83 without the focal
        SNP (`_data/c39_362-haplotype.txt`). Rarer form 0.01-0.34, more
        common after abundant parent generations. 32 more linked SNPs
        were dropped before BayPass, mostly by the 10% mean-frequency
        cutoff; no depth signal (`_data/c39_362-unmasked.txt`). Insertion
        check on 21 pools (`_data/c39_362-insertion.txt`): reads turn
        non-reference at 3,621,960 (98 bp from focal; 17 pools, ~10% of
        reads, |r| 0.82) and a 6-bp insertion at 3,623,026 (|r| 0.88)
        ride on the haplotype. The non-reference read ends
        (`_R/c39-junction.R` → `_data/c39-junction.txt`; 251 reads
        leaving the reference at 3,621,960, 790 rejoining at 3,622,019)
        are a divergent version of the same stretch, not foreign inserted
        sequence: their consensus is 83% identical to the reference over
        100 bp (with ~13 bp net extra length) and 95% over 105 bp, the
        two overlap (95%), and nothing else in the assembly matches. So
        the rarer haplotype carries an old, strongly diverged allele, as
        at CONTIG18, between g_7012's 3' end and ~340-430 bp upstream of
        g_7011 (both on the minus strand), where a promoter of g_7011
        would be. Reads from such an allele map poorly, which may
        distort the mapped frequencies (raw-read r 0.71-0.77 vs. mapped
        0.89 at 3,623,088).
      - CONTIG45 ~3.163-3.164 Mb, the only 21-pool top regions with no
        gene within 10 kb (`logN_snks` ranks 1 and 6; 17-pool BF 9.4 and
        5.1). They sit in a 34.3-kb gene-free stretch (top 0.7% of
        intergenic gaps; gene number g_9330 missing). No BLASTX hit to fly
        or T. gracilentus proteins; 8.9 kb of the stretch is multi-copy;
        conserved non-coding blocks shared with Chironomus and
        Polypedilum lie 4-17 kb away, none within 500 bp of a SNP
        (`_R/c45-gap-blast.R` → `_data/c45-gap-blast.txt`). Adult and
        larval RNA-seq (`_R/c45-gap-rna-reads.sh`, `_R/c45-gap.R` →
        `_data/c45-gap-rna.txt`): the flanking genes are expressed and
        spliced, the gap isn't (median 0 reads per measurable 200-bp
        bin, no spliced reads); but the SNPs' own neighbourhood has few
        genome-unique 31-mers, so it can't be measured there. No sign of
        an unannotated gene; nothing marks a regulatory element either.
        **Correction (2026-12-29):** both SNPs are inside a tandem
        repeat array, 3,160,611-3,166,010, with 28 other copies of the
        sequence at each SNP (88-100% identity; `_R/c45-gap-repeat.R` →
        `_data/c45-gap-repeat.txt`); the BLAST check had counted only
        copies outside the stretch. Reads can't be assigned to one copy,
        so these BFs (and CONTIG45:3,164,363's, d13C_1) aren't
        interpretable: drop the locus.
      - Ne figure (`_R/plot-ne-crash.R` → `_plots/ne-crash.{pdf,svg}`;
        owner, 2026-12-18): SN + KS abundance with crash generations
        shaded and pool generations marked, above Ne (log scale): crash
        estimate ~14,000 (> 9,300), 4 deepest generations > 3,200, other
        generations > 78,000 (mp050; `_data/ne-bound.csv`).
      - All talk figures are written as SVG (and PDF) (owner, 2026-12-18).

- [ ] **Microbes and parasites before midge declines (owner,
      2026-12-18; exploratory).** Design note `_R/kraken-crash-design.md`
      (approved 2026-12-18; section 8 added 2026-12-19): 21 QC-passed pools; outcome change in
      log(1 + N) (SN + KS) from t to t + 1, conditioning on log(1 + N)_t
      (the cycle); 9 primary groups (SILVA parasite groups, Wolbachia,
      Spiroplasma, viruses) plus an exploratory genus scan; Freedman–Lane
      permutation; figures for taxa near significance (owner).
      Approved and run 2026-12-18 (`_R/kraken-crash.R` →
      `_data/kraken-crash.{txt,csv}`). Primary: only 3 of 9 groups had
      >= 10 reads in >= 5 pools (Wolbachia, Spiroplasma, Microsporidia);
      none near significance (p 0.35-0.82). Viruses, Apicomplexa,
      Entomophthorales, mites, nematodes, oomycetes too sparse.
      Exploratory, 54 genera: 3.7% at p <= 0.05 (chance: 5%); smallest
      Rahnella, p = 0.009, q = 0.50, c > 0 (more reads before a *rise*),
      reads in only 6 pools and the fit leans on SN-2-99 (change +4.9);
      figure `_plots/kraken-crash-rahnella.{pdf,svg}`. Nothing here
      predicts declines.
      Sensitivity added 2026-12-19 (owner): the same test without
      log(1 + N)_t, as `c_nologN`/`p_nologN`. It changes nothing (the
      same 2 of 57 at p <= 0.05, Rahnella and Janthinobacterium, both
      still c > 0). The term stays because delta depends on
      log(1 + N)_t through the cycle (12% of its variance over
      1977-2023, 5% in these 21 pools), not to correct x: x is a load
      per midge, so a taxon that merely tracks midge numbers is flat
      (owner, 2026-12-19). 8 of 57 taxa flip the sign of c between the
      two, all with p >= 0.1 both ways, so the flips are noise.
      - [x] **Load per midge vs. current abundance (owner, 2026-12-19;
        section 8 of the design note; approved and run 2026-12-19,
        mapping rate a check only).** Samples are rinsed males, so x is
        a load per midge; x ~ log(1 + N)_t, permutation p, BH q
        (`_data/kraken-crash.txt`, last section). Spiroplasma lower
        load at high abundance: b = -0.114 log10 units per unit
        log(1 + N), p 0.015, q 0.044 (3 testable groups); unchanged
        with mapping rate or year added, every leave-one-out b < 0.
        Genus scan: 11% at p <= 0.05 (5% by chance), nearly all b < 0,
        smallest Aspergillus p 0.005, q 0.27. Post hoc
        (`_R/kraken-load-check.R` → `_data/kraken-load-check.txt`): the
        4 pools of 14-24 males are all low-abundance generations
        (rho 0.63); with log(males) added Spiroplasma b -0.092, p 0.12;
        in the 17 pools of 40 males b -0.027, p 0.55 (those pools span
        log(1 + N) 8.4-12.4 only, missing every low-abundance
        generation). The genera near p 0.05 (Bradyrhizobium,
        Paraburkholderia, Caldimonas, Aspergillus) lose their slope with
        pool size too. But DNA yield (owner, 2026-12-19;
        `_data/dna-yields.csv` from the Box PicoGreen sheet via
        `_R/dna-yields.R`; all 21 from the MAIN round, none
        re-extracted, 8-2,410 ng) does not: with log(yield) or
        log(yield per male) added, Spiroplasma b -0.115, p 0.016-0.020,
        and Aspergillus p 0.006-0.010. Yield correlates with abundance
        at only 0.30 (males per pool 0.63), so if low DNA input were the
        cause, yield should have absorbed it. Preservative era (owner,
        2026-12-19; formalin, ethylene glycol, 2008 unknown, propylene
        glycol: 2, 10, 2, 7 pools) doesn't absorb it either: with era
        added Spiroplasma b -0.130, p 0.004 and Aspergillus p 0.007,
        era itself never significant (F p 0.13-0.89), and abundance
        doesn't differ across eras (Kruskal-Wallis p 0.62). The two
        formalin pools do have near-zero Spiroplasma and Wolbachia and
        are both high-abundance, which would bias b downward, but era
        gives them their own intercept and b gets stronger, not
        weaker. Male count and yield
        disagree, and with 21 pools (4 of them small) abundance and pool
        size can't be separated. Context: across
        1977-2023, the change to t + 1 correlates with log(1 + N)_t at
        r = -0.35 (p = 0.0006, 93 transitions), but +0.23 (p = 0.32) in
        the 21 pools; the decline test keeps log(1 + N)_t.
      - [x] **Two bugs in `_R/kraken-summary.R` (found and fixed
        2026-12-18, owner):** viruses are rank `R1` in these PlusPF
        reports, not `D`, so `Viruses` read 0 in every pool of
        `_data/kraken-groups.csv` (now: reads in 35 of 62 pools, most in
        SN-2-13-B, 6,339 of 1 million, a pool that failed QC with 2%
        mapped); and the SILVA group sums counted nested names twice, so
        Entomophthorales (18 pools) and Blastocladiomycota (17) reads in
        `_data/kraken-silva-groups.csv` were doubled (e.g. SN-2-96: 1,368,
        not 2,736). Rerun 2026-12-18; per-million-total rates are now
        filled wherever pool QC exists (`pool-qc-files.tsv`). Genus-level
        tables and the parasite notes above (from genus counts) are
        unaffected.

- [ ] **Starvation / consumer-resource genes near the top
      `logN_larval1` SNPs? (owner, 2026-12-17; open).** The 10 genes
      nearest the top regions (`_data/baypass-env-top-genes.csv`) have no
      starvation, feeding, or metabolic phenotype in FlyBase FB2026_03;
      most are neural or cytoskeletal (Dhc1, kat-60L1, Cyfip, Neto). The
      one lead, kat-60L1's "fat cell" and "abnormal size" records, comes
      from microtubule organization around larval fat-body nuclei
      (Sun et al. 2019, Dev. Cell 49:731; nuclear size and position) and
      the size of the mechanotransduction organelle in sensory cilia
      (Sun et al. 2021, J. Cell Biol. 220:e202004184); PDFs in `_refs/`.
      Neither is about nutrition or starvation. Owner doubts a gene-set
      mean-shift test fits (the signal may be in one or a few genes);
      options for a sparse-signal test under discussion.
      Owner (2026-12-17): consider a gene-set test for neural and/or
      cytoskeletal genes, to see whether the top genes form a pattern.
      The local T. gracilentus GO annotation (eggNOG,
      `~/_data/midgenomes/go-terms/Tgraci_go-terms.tsv`) is too sparse
      for it: 6,414 of 14,548 genes, ~3 terms each, mostly molecular
      function; Dhc1 has none; propagated with GO.db 3.23.1, "nervous
      system development" covers 41 genes. FlyBase GO annotations via
      the one-way best hits (`_data/sexsel-orthologs.csv`) would be
      needed: downloaded 2026-12-17 (owner approved). Design note
      `_R/neurocyto-design.md` (2026-12-17, draft for owner review):
      neural (1,524 genes) and cytoskeletal (796) sets from FlyBase GO,
      RNA splicing (283) as control; prompting regions excluded; shift
      top-1% (sparse) score primary, shift secondary (owner,
      2026-12-17); `logN_larval1` primary, `logN_adult1` for comparison;
      support at p <= 0.025. Not run.
      Owner's question instead (2026-12-17): how likely is the count of
      neural / cytoskeletal genes among the 10 top regions' genes by
      chance? `_R/top10-category-check.R` → `_data/top10-category-check.txt`:
      4 of 10 regions have a neural or cytoskeletal gene (Dhc1, kat-60L1,
      Cyfip, Neto); expected 1.43 for random genes (P = 0.042) but 2.07
      under 2,000 circular permutations, which keep top regions' bias
      toward genes with many SNPs (P = 0.125). Cytoskeletal alone: 3 of
      10, P = 0.031 (permutation); neural alone 3, P = 0.21; control
      (RNA splicing) 0. Optimistic: the categories were named after
      seeing these genes.

- [ ] **Auditory / swarm-detection gene-set test (owner, 2026-12-04: next
      item, not started yet).** Prompted by Dhc1's FlyBase auditory
      phenotypes (Johnston's organ, chordotonal neurons; male midges find
      females in swarms by sound). Exploratory, since the idea came from
      looking at a region gene. Fix the set definition in an addendum to
      `_R/sexsel-design.md` before running; reuse `_R/sexsel-gene-sets.R`
      and `_R/sexsel-geneset-test.R`. Context: the sexual-selection
      gene-set test (results under the fertility-annotation note below).

- [ ] **Covariate timing and environmental covariates in BayPass
      (`_R/env-design.md`; decisions 2026-12-04).** Covariate files, job
      list (`baypass_beta_env_info.txt`, 210 jobs, mp075), and job-script
      changes written and tested locally; all 210 jobs passed
      2026-12-08 and the outputs are on both drives
      (`_bash/RERUN-CHECKLIST.md`, L2). BF-only summaries done
      2026-12-08 (`_data/baypass-env-summary.txt`): the new covariates'
      BF tails are about as large as those of the 2026-11 covariates,
      which are near their POD null at >= 20 dB (e.g. `hm_logN_6` 449
      SNPs vs. 424 expected; at >= 30 dB 67 vs. 39). `logN_adult6`
      repeats `hm_logN_6`'s top regions (r 0.97); temperature, δ13C at
      w = 6, and cohort don't reach high BFs in the 16 beyond-null
      regions. Report page: `_plots/baypass-env-report.html`
      (`_R/baypass-env-report-data.R`). No PODs before the January 2027
      talk.
- [ ] **ABC jobs released 2026-12-08** after the BayPass runs (all
      `abc-sims` holds, including the 72-h holds M1 247 and M3 47).
- [ ] **Later:** run the new covariates for mp050 and mp100 (owner,
      2026-12-04: mp075 only for now); PODs for them if any result is to
      be called beyond the null.

## Other items

Items 1–6 come from the 2026-10-09 code review (three independent reviewers;
key claims checked in `_R/review-checks.R` → `_data/review-checks.txt`).
On hold until the owner says to run them. Listed in dependency order.

## Before rerunning anything on the cluster

- [x] **bbmap 40.02 broke read mapping (`02-bwa`), 2026-10-29.** Its
      BBMerge throws `AssertionError: List size mismatch` in its pair
      reader and either exits 0 having kept ~1-2% of pairs (38 jobs:
      e.g. Blo-19_S7 mapped 2,575 reads from an 8.7-GB tar) or hangs at
      ~0% CPU (24 jobs, ~24 h). Reproduced locally on 100k properly paired
      MyKS-19-B reads with bbmap 40.02 (1,411 pairs out; also with
      `threads=1`); bbmap 39.28 keeps all 100,000 (13.1% merged). The tool
      check missed it because it only checked the exit status. Fixed:
      bbmap pinned back to 39.28 (container v2.4.0, not yet built),
      `02-bwa.sh` fails unless merged + unmerged pairs equal input pairs
      (and limits BBMerge to 6 h), and `_bash/tests/v2-tool-check.sh`
      checks the pair count. To do on the cluster: remove the running
      jobs (`condor_rm 12388386`), rebuild (RERUN-CHECKLIST C4), rerun
      read mapping (G1) for all 62 pools. Done 2026-10-29 (container
      rebuilt, rerun submitted; finished jobs report BBMerge 39.28 and
      every pair kept).

Follow `_bash/RERUN-CHECKLIST.md`.

- [x] **Rebuild the container** (`_bash/_apptainer/_build.sh`) as v2.3.0:
      v2.2.0 (pins updated 2026-10-09) plus medaka model
      `r941_min_sup_g507` and `bin/mito-collapse.sh`; built by the owner
      2026-10-26 (container rebuild, RERUN-CHECKLIST C3). Outputs from the new image will differ
      from existing ones (old pins: `git show ca25cfc:_bash/_apptainer/`).
- [x] Update `_R/baypass-analysis.R` and `baypass-check-candidates.R`
      for the new BayPass output names (missing-data tag) and to compare
      settings (`baypass-check-omegas.R` done 2026-11-05; the other two
      2026-11-06, tested on the one finished run). BLAST and enrichment
      still use the 2025 candidates; which sets go through them is decided
      after the results (owner, 2026-11-06).
- [x] **Re-estimate Ω.** Current Ω came from BayPass 2.31 with
      `-nthreads 8`; BayPass 2.4 fixed a bug in the Ω update "introduced with
      parallelisation in version 2.3x" (CHANGELOG). Effect size unknown, but
      all current candidates rest on this Ω. Rerun `01-baypass-init` with 3.1
      before any new covariate runs. Done 2026-11-05 on 3 thinned
      subsamples per missing-data setting (RERUN-CHECKLIST I2).
- [x] `-nval` set explicitly (`NVAL=5000`) in `01-baypass-init.sh` and
      `03-baypass-beta.sh` (3.1 default is 250). Expect ~25–50 h per job
      (estimate from 2.31 run times; see the scripts); CHTC's default run
      limit is 72 h. Covariate scaling is the
      3.1 default; noted in `03-baypass-beta.sh`. (2026-10-09)
- [x] `samtools mpileup -Q 25` in `03-mpileup.sh`, matching the counts'
      base-quality threshold. (2026-10-09)
- [x] `_R/baypass-utils.R` replaced with the 3.1 `utils/` version (local
      `concatenate_res` edits re-applied; listed in its header). (2026-10-10)
- [x] **SNP set:** `03-combine-syncs` now combines partially masked syncs
      and keeps sites SNAPE calls polymorphic (P ≥ 0.9) in at least one
      pool (option B). Previously a site had to be polymorphic in every
      pool, which excluded sites that drifted to fixation in any pool.
      (2026-10-10)
- [x] Dropped the `03-mpileup` window coverage (overlapping windows
      undercounted; output unused). (2026-10-10)
- [ ] With the new SNP set, `freq` in the SNAPE files is still each pool's
      own minor allele, and some pools are now fixed at a site. Review
      step 1 (one fixed allele per SNP from counts) matters more.

- [x] **Pipeline options from DESTv3** (compared 2026-10-09; all decided):
      - DESTv3's `MaskSYNC_snape_monomorphic_filter.py` reassigns all reads
        to one allele where SNAPE calls a pool confidently monomorphic
        (P ≤ 0.1) or fixed for the alternative (removes error reads). More
        relevant since option B (2026-10-10): BayPass sites can now include
        pools fixed at that site, whose raw counts contain error reads.
        Cost: erases true rare alleles that SNAPE calls monomorphic.
        Decided 2026-10-13: narrow version only (P ≤ 0.1 → all reads to
        the reference; no rewrite for pools fixed for the alternative),
        `--clean-mono` in `combine-syncs.py`, used for count files in
        `04-combine-syncs` (`MAX_PP_MONO=0.1`).
      - [x] Competitive mapping (DESTv3 "hologenome") added 2026-10-10:
        `00-references/02-hologenome` (T. gracilentus + *C. riparius*,
        *C. tentans* 2023, *Smittia aterrima*, *Propsilocerus akamusi*;
        decided 2026-10-12); `02-bwa` maps
        to it and counts reads per species; `03-mpileup` keeps only
        T. gracilentus contigs. Other species could be added (`OTHERS` in
        `00-references/02-hologenome.sh`); copy assemblies to `/staging/l/lnell/other-genomes/`
        first.
        Species chosen from Einarsson et
        al. 2026 (Table 1) and NCBI (queried 2026-10-12): assemblies exist
        for *Chironomus* (incl. chromosome-level *C. tentans*
        GCA_963573255.1, better than the local 2014 scaffolds) and for
        Orthocladiinae (*Smittia aterrima* GCA_033063855.1, present but rare
        at Mývatn; *Propsilocerus akamusi*, local), but none for
        *Cricotopus*, *Micropsectra* (Tanytarsini, the closest relatives of
        T. gracilentus), *Procladius*, *Eukiefferiella*, or *Simulium*.
      - [ ] **Micropsectra (Tanytarsini) contamination** (discussing
        2026-10-12). NCBI (queried 2026-10-12) has no Micropsectra or other
        non-Tanytarsus Tanytarsini genome, transcriptome, raw reads, or
        mitogenome; it has ~4,260 Micropsectra COI records (including
        *M. lindrothi* voucher IS39, KC788724) and Tanytarsini mitogenomes
        (*Tanytarsus formosanus*, *T. verralli*, *Cladotanytarsus
        pseudomancus*). The T. gracilentus assembly does have a mitogenome:
        CONTIG34 (49 kb; gene region twice; COI MZ659759.1 at 99.0%; found
        2026-10-26). CONTIG1 (16 kb) has no match to MZ659759. Decided and implemented 2026-10-12 (not yet run):
        mitochondrial/barcode competitive mapping as a per-pool
        contamination index. `00-references/01-mitogenome` assembles
        the T. gracilentus mitogenome from the nanopore reads of one
        identified male (R9.4.1, Dorado 0.9.6 sup v3.6 since 2026-10-23) with
        Flye + medaka (`r941_min_sup_g507`) + polypolish (pool SN-1-08_S24);
        check `coi-check.tsv` against COI MZ659759/MN679642 before going on.
        `00-references/02-hologenome` adds the mitogenome and COI barcodes
        (`_R/get-mito-refs.R` → `_bash/references/`; selection in
        `_data/coi-barcode-selection.csv`; *Procladius* at genus level since
        *P. islandicus* has no NCBI sequences). Index per pool and taxon:
        `_R/mito-contam.R` (relative, not a DNA fraction).
        - [ ] **`01-mitogenome` fails (first run 2026-10-14); decide how to
          build the reference.** Round-1 Flye assembles nothing at ~2,000x
          coverage (`--genome-size 16k --asm-coverage 150` fixes that).
          Every successful assembly is a 28-32 kb linear contig: ~13.6 kb
          collinear with Tanytarsus gene order plus AT-rich sequence with a
          ~2.8-kb tandem repeat where the control region sits; trimming,
          stricter recruitment, and `--meta` all fail `pick_contig`
          (13-22 kb). Long reads (> 17 kb) mostly match the gene region at
          mitochondrial identity, but 8 of 60 carry a short internal piece
          flanked by > 2 kb of other sequence (NUMT-like). Illumina DNA
          depth (pool MyKS-19-B, 4M pairs): the control-region-side
          sequence is at mitochondrial-level depth (140-2,400x vs 500-800x
          in the gene region; nuclear ~13x). Best supported: a long,
          repeat-rich control region (mitogenome >= ~22 kb); the circle is
          not closed and the repeat array's length is unreliable. The 2019
          NextDenovo genome assembly has a 66.4-kb contig with the gene
          region twice, 44,625 bp apart, separated by ~28.7 kb of control
          region including ~8 copies of a ~2.5-kb unit (copies ~89%
          identical); SMARTdenovo shows ~5 copies on each side of the gene
          region. If right, the mitogenome is ~44.6 kb (unverified).
          Goal (owner, 2026-10-14): a publication-quality mitogenome.
          - [x] Re-basecall all nanopore reads (`_bash/00-basecall/`; set up
            2026-10-14): archive on staging, `00-setup` and `01-split-fast5`
            run, `02-dorado` submitted 2026-10-22, `03-combine` done; local
            copy in `/Volumes/lan_images4/ont/` passed
            `_bash/tests/dorado-sup-check.sh` (2026-10-23: 3,602,836 reads
            at q >= 10, 23.0 Gb, N50 7.5 kb; median predicted q +3.1 over
            Guppy on the same reads). FAST5 archive and chunks deleted
            from staging by the owner after their checks (2026-10-26); the
            raw signal remains on `/Volumes/TanyGen5TB/nanopore/`.
            Then redo the mitochondrial recruitment and assemblies on the sup
            reads (owner chose to wait for them, 2026-10-19), and switch
            `01-mitogenome` to the sup FASTQ and medaka to a sup model
            (container rebuild to bundle it). `04-ont-pi` switched
            2026-10-23 (outputs tagged `_dorado-0.9.6_sup`) and run that day
            (log `_bash/00-references/logs/04-ont-pi/ont-pi.out` on the
            submit server): pi = 0.008894 vs 0.008763 from Guppy reads
            (+1.5%) and the SNAPE prior 0.0088 (+1.1%). Prior set to the
            unrounded sup value, 0.008894453055654915 (owner, 2026-10-28; SNAPE
            not yet rerun), so it matches the log exactly.
            Medaka has no model for `dna_r9.4.1_e8_sup@v3.6`; its
            basecaller table maps `dna_r9.4.1_e8_sup@v3.3` to
            `r941_min_sup_g507` (`medaka/options.py`, checked 2026-10-23).
            Owner to decide: re-basecall with v3.3, use `r941_min_sup_g507`
            on v3.6 reads, or polish with Illumina only. Local mitogenome
            tests rerun on sup reads from 2026-10-23 (Guppy cache kept in
            `_data/mito-flye-cache-guppy/`). Round 1 on sup reads
            (`mito-flye-round1.sh`): 7,221 reads recruited; default Flye
            still assembles nothing; with `--genome-size 16k --asm-coverage
            150`, one 24.2-kb linear contig (555x) that matches Guppy contig
            1,639-25,875 at 99.6% (BLAST), so `pick_contig` still fails.
            The mito checks now locate features by alignment
            (`_bash/tests/mito-features.sh`, 2026-10-23;
            `mito-features-check.sh` reproduces the old Guppy coordinates).
            Medaka model test (`medaka-model-test.sh` →
            `_data/medaka-model-test.txt`, sup round-1 contig vs MyKS-19-B
            Illumina): in the gene region, `r941_min_sup_g507` on the v3.6
            reads fixes all 6 of the draft's indel errors and adds 1;
            `r941_min_hac_g507` ends with 3; SNVs (17, likely
            pool-vs-individual differences) unchanged. Outside the gene
            region both models add the same 3 SNVs (sup one more, alt 0.91)
            where Illumina is not a reliable truth (repeat copies collapsed
            on the 24-kb contig; one site at 4,500x). Owner chose
            `r941_min_sup_g507` on the v3.6 reads (2026-10-23):
            `01-mitogenome` now reads the sup FASTQ and uses it; container
            v2.3.0 bundles it (container rebuild, RERUN-CHECKLIST C3).
            Reassembly on sup reads (`mito-reassemble.sh`, 2026-10-23;
            2019 assemblies now read from `/Volumes/lan_images4/assembly/`):
            61,245 reads recruited. Flye's 26.1-kb contig and Raven's Utg158
            are nuclear (CONTIG12 63.8-89.2 kb at 99.7%, BLAST; not in the
            script output); Raven Utg156 (42.5 kb) has a gene region with
            two gaps and 26 kb of unidentified sequence; SMARTdenovo 53.6 kb
            with the gene region once and 9 unit copies, every boundary
            spanned by 25-140 reads; Illumina unit copies sum 4.2;
            NextDenovo failed at `seed_cns` again. `mito-cr-span.sh`: still
            no read crosses the control region (max 22.2-22.3 kb past
            either end). `mito-long-reads.sh`: same conclusions, identity
            ~0.5 points higher. `mito-depth-by-length.sh`: regions now
            differ (unit from another copy; 1 left, 8 right copies), so
            depths are not comparable with the Guppy run.
            Nuclear-read filter (2026-10-26): of the 61,245 recruited
            reads, ~3,600 align best to nuclear contigs (many small ones,
            CONTIG36-45; 62 long reads to CONTIG12), and among reads
            >= 11 kb, which Filtlong keeps, nuclear outnumber mitochondrial
            (1,050 vs 753). The assembly's own mitogenome is CONTIG34 (gene
            region twice; carries COI MZ659759.1). Added competitive
            mapping (`keep_mito`) to `01-mitogenome` recruitment and to
            `mito-reassemble.sh`. Rerun (2026-10-26): kept 57,864 reads,
            dropped 3,361 (1,117 of the 1,999 reads >= 11 kb); 20 reads with
            no alignment in the competitive mapping are dropped and not
            counted in `keep_mito.txt`. Flye now gives two mitochondrial
            contigs (26.5 and 28.4 kb, full gene region at >= 99.9%, 2-3
            unit copies); Raven gives no contigs; SMARTdenovo 34.2 kb with
            only 7.5 kb of the gene region (97.4%) and 7 unit copies (was
            53.6 kb, full gene region, 9 copies, unfiltered); NextDenovo
            fails at `seed_cns`. Subsample is now 1,966 reads down to 9.0 kb
            (was 1,480 down to 11.3 kb). The filter fixes Flye's nuclear
            contig but no assembly resolves the repeat array; no read spans
            the control region, so assembled lengths reflect each
            assembler's repeat handling.
          - Control-region length from reads (2026-10-26,
            `_bash/tests/mito-copy-number.sh` → `_data/mito-copy-number.txt`):
            no crossing reads give only a lower bound (5%: 18.2 kb; weaker
            than the 22.3-kb single-read extension). Nanopore depth can't
            count copies: along the 2019 NextDenovo contig (gene region +
            full control region), gene-region depth falls from ~22,000x
            (first 10 kb, rRNA side) to ~3,500x (ND2 side), and the control
            region is 208-640x except 8,385x in the 2.1 kb next to the
            gene region's start. The one-unit reference gives < 1 copy
            (0.3-0.7), contradicting reads spanning 7-8 unit boundaries.
            Cause of the uneven depth unknown (length heteroplasmy, partial
            molecules, A+T-rich read breakage, mapping loss).
          - Decided (owner, 2026-10-26): report the mitogenome as the gene
            region plus a control region of > 22 kb whose length can't be
            resolved with these data. `01-mitogenome` changed to match
            (2026-10-26): Flye with `--genome-size 16k --asm-coverage 150`
            in both rounds, the contig carrying COI MZ659759.1 is kept (no
            length rule), and after polishing `mito-collapse.sh`
            (`_bash/bin/`) keeps the gene region, the unique
            control-region sequence on each side, and one repeat unit
            (owner chose to include one unit). On the contigs at hand
            (`_bash/tests/mito-collapse-check.sh`) this gives 22.7-25.9 kb:
            genes 15.9 kb, unique right 3.5 kb (6.3 kb on 2019 SMARTdenovo),
            unit 2.37-2.48 kb, unique left 1.13 kb (0.97 kb, truncated, on
            the reassembled Flye contigs). Not run on the cluster (needs
            container v2.3.0). COI check now requires only MZ659759.1 at
            >= 98% (`REQUIRED_COI`); MN679642.1 (93.9-94.2% on every contig)
            is reported, not required (owner's decision, 2026-10-26). A
            possible reason for the gap (owner): MZ659759.1 is from Finland,
            MN679642.1 from Canada, so the Canadian barcode may come from a
            divergent lineage.
            Cluster run (2026-10-27, `check-step.sh`: PASS, 0.9 h): polished
            contig 27,057 bp; collapsed mitogenome 23,361 bp = genes 15,910
            + unique right 4,004 (runs to the contig's end, flagged
            truncated) + unit 2,320 + unique left 1,127. COI: MZ659759.1
            99.04%, MN679642.1 94.18%. The right piece's last 463 bp were
            the start of a repeat unit (unit 1-455 at 96.6%, BLAST), missed
            because `mito-collapse.sh` dropped unit hits below 30% of the
            best hit's score. Fixed 2026-10-27: hits kept to 1%, and the
            unique pieces end at the start (right) or end (left) of a unit
            copy, so a ~0.7-kb partial copy of the unit's last part ~2.5 kb
            past the gene region stays in the right piece (single-copy).
            On the cluster contig this gives 22,898 bp (unique right 3,541,
            not truncated); other contigs unchanged
            (`mito-collapse-check.sh`). `01-mitogenome` now transfers
            `mito-collapse.sh` from the repo; rerun it. Check rerun with all
            eight contigs (2026-10-27): only the cluster contig changed; the
            2019 SMARTdenovo right piece is still 6,332 bp (no unit copy
            starts between 3.5 and 6.3 kb on that contig; not examined).
            Rerun with the fix (2026-10-27) failed: Flye round 2
            (`--genome-size 16k`) gave 2 contigs, the COI one only 6.7 kb,
            so `mito-collapse.sh` found no gene region. Local test
            (`_bash/tests/mito-round2-check.sh`, 2026-10-28, cached filtered
            mitochondrial reads): `16k` gives the same three fragments
            (3.0-5.8 kb, none with COI) in 3 of 3 runs; `45k` gives one
            40.3-kb contig that collapses to 22,776 bp in 3 of 3 runs.
            Round 2 now uses `45k`; rerun `01-mitogenome`.
            Cluster run with `45k` (2026-10-28, PASS, 1.4 h): round-2 contig
            27,975 bp (not the 40.3 kb of the local test, whose reads came
            from the whole-molecule bait); collapsed 21,959 bp = genes
            15,910 + unique right 2,539 (truncated: the contig ends ~1.0 kb
            short of the 3.5 kb seen on other contigs) + unit 2,383 + unique
            left 1,127. MZ659759.1 99.04%. The ~1-kb gap in the right
            piece is left as is (owner, 2026-10-28): reads from it won't
            map to the mitogenome reference, about 4% of its length.
          - [x] **CONTIG34 in the hologenome.** `02-hologenome` adds the
            whole T. gracilentus assembly as target contigs, including
            CONTIG34 (its mitogenome), so mitochondrial reads would split
            between CONTIG34 and `mt_Tgraci__` (low MAPQ) and CONTIG34
            would stay in `target_contigs.bed` for `03-mpileup`. The
            current time-series data have 10 CONTIG34 sites at median 2,409
            reads vs 76 elsewhere; none are among the 33 candidates
            (`_R/mito-contig-sites.R` → `_data/mito-contig-sites.txt`).
            Decided (owner, 2026-10-28): drop it. `02-hologenome` now drops
            the contigs listed in `mt_contigs.txt` of the `01-mitogenome`
            output (contigs carrying COI MZ659759.1; CONTIG34).
          - [x] **Mitogenomes in the other hologenome assemblies**
            (`_bash/tests/other-mito-check.sh` → `_data/other-mito-check.txt`,
            2026-10-28): *C. tentans* (2023) includes its mitogenome
            (OY754306.1, 16.1 kb, named) and *P. akamusi* has an unnamed
            one (JAFFZY010000103.1, 22.8 kb, A+T 0.79, covers 13.2 kb of
            the T. gracilentus gene region at 75.5%); *C. riparius* and
            *S. aterrima* have none (only ~100-260-bp matches on
            chromosomes). In `02-hologenome` these two are named
            `nt_Ctenta__`/`nt_Pakamu__`, so their mitochondrial reads count
            as nuclear reads of those species. Downstream effect
            (2026-10-28): allele frequencies use only `target_contigs.bed`,
            so extra mitogenomes can only pull other species' reads away
            from T. gracilentus contigs; the pool-selection rule
            (`_R/pool-qc.R`) uses `target_rate`, not `nontarget_rate`; the
            contamination index uses `bc_` vs `mt_Tgraci`. Only
            `nontarget_rate` (reported, not in the rule) mixes in
            mitochondrial reads for *Chironomus* and *Propsilocerus*, and
            `05-kraken` sees none of their mitochondrial reads (mapped, not
            unmapped). Owner to decide before `02-bwa`: relabel them as
            mitochondrial, add mitogenomes for the other two, or leave.
            NCBI has both missing ones (2026-10-28, `_R/get-other-mitogenomes.R`
            → `_bash/references/other-mitogenomes.fasta`,
            `_data/other-mitogenomes.csv`): *C. riparius* OU815687.1
            (15,666 bp; same BioProject, 849090, as the assembly) and
            *S. aterrima* NC_069312.1 (15,747 bp, RefSeq). Owner chose to
            add them and relabel the two in-assembly ones (2026-10-28):
            `02-hologenome` now names all four `mt_<code>__` and its check
            expects an `mt_` group per species. Rerun PASS (2026-10-28):
            17 groups; `nt_Ctenta`/`nt_Pakamu` lost exactly their
            mitogenomes (16,094 and 22,797 bp).
            Staging (2026-10-19): ~350 GB of 1,000 used after the owner
            removed the trimmed FASTQs (archive included); the split adds
            ~340 GB. `01-mitogenome` (polishing pool SN-1-08_S24) and
            `01-variant-calling/02-bwa` read the trimmed reads, so restore
            them (or rerun `01-fastp`) before those steps.
          - Reassembly (`mito-reassemble.sh`, rerun 2026-10-19): Flye
            38.4 kb (gene region partial; 6 repeat copies), Raven 42.8 kb
            (4), SMARTdenovo 52.4 kb (8), 2019 NextDenovo 66.4 kb (8, gene
            region twice 44.6 kb apart); NextDenovo failed at `seed_cns`.
            Every unit boundary is spanned by 19-420 uniquely aligned reads
            in all assemblies (not discriminating). Illumina (all reads)
            total unit copies ~4.6-5.6 in every assembly (NextDenovo's 7.4
            halves gene depth by having the gene region twice; ~4.7
            corrected); likely low, since Illumina under-covers A+T-rich
            sequence. With the > 22.5-kb control-region bound, 4 copies is
            too few; 6-8 copies (mitogenome ~42-45 kb) fit. Revisit with sup
            basecalls.
          - Control-region length (2026-10-14, `mito-cr-span.sh`): of 61,619
            mitochondrial reads, none crosses from the gene region's end to
            its start (wrap detection checked on synthetic reads); reads run
            up to 22.3-22.5 kb past either end without wrapping, so sampled
            molecules have a control region > ~22.5 kb (mitogenome
            >= ~38 kb). Nanopore depth falls with distance from the gene
            region (`mito-depth-by-length.sh`: 83% of gene-region depth in
            the 1.1 kb next to its start, 22% in the 3.6 kb next to its end);
            cause unresolved (repeat MAPQ, length variation among molecules,
            or assembly errors).
          (TanyAdult_S1/TanyJuven_S2 are RNA-seq of Myvatn adults and
          juveniles, so their ~0 depth there says nothing about it.)
          **COI check:** the DNA pool and the adult RNA-seq match MZ659759.1
          (98.6-98.8%) but MN679642.1 only at ~94.5% (4 and 767 reads vs
          2,665 and 220,905), so requiring >= 98% for both barcodes would
          reject a correct assembly. Scripts and outputs:
          `_bash/tests/mito-*.sh` → `_data/mito-*.txt`.
      - [x] Kraken2 diagnostic of unmapped reads (`01-variant-calling/05-kraken`;
        `kraken-env` in container v2.1.0+). Needs a Kraken2 database on
        staging (PlusPF-16 suggested). Reports summarized by
        `_R/kraken-summary.R` (key groups, top genera, plot).
        Cheaper first look: `02-bwa.sh` already saves unmapped reads
        (`*_unmapped_{merged,unmerged}.bam`) and `bamtools stats` output, so
        per-pool mapping rates vs. logN need no remapping. Other chironomid
        assemblies for a combined reference are in
        `~/_data/midgenomes/assemblies/`.

- [x] **npstat speed** (2026-10-13): npstat precomputes tables for every
      coverage up to `-maxcov` at a cost ~ n × maxcov² (binomial terms), and
      `02-npstat` passed `-maxcov 10000` for each of ~45 contigs per pool.
      Now uses each contig's maximum coverage. Output identical, ~90x
      faster on a 200-kb test (`_bash/tests/npstat-maxcov.sh` →
      `_data/npstat-maxcov-check.txt`).
- [ ] **Parasites with Kraken2** (discussing 2026-10-13). Sources:
      `~/Downloads/midgeparasites/` (2015 Mývatn parasite protocols and
      literature, incl. de Souza et al. 2014 review of fungal/oomycete
      parasites of Chironomidae). Prebuilt Kraken2 databases are
      RefSeq-based: they include endosymbiotic bacteria (*Wolbachia*,
      *Spiroplasma*) and many viruses, but none of the chironomid parasite
      genomes, which are GenBank-only (`GCA`): *Entomophthora muscae*,
      *Coelomomyces lativittatus*, *Catenaria anguillulae*, *Lagenidium
      giganteum*, *Romanomermis*/*Mermis* (mermithids). No genomes for
      water mites (Hydrachnidia), *Aphanomycopsis*, *Atkinsiella*,
      *Couchia*, *Crypticola*, *Culicinomyces*, or *Amblyospora*
      (NCBI, queried 2026-10-13). Adults (our pools) can carry
      *Entomophthora*, water-mite larvae, mermithids, vertically
      transmitted microsporidia, endosymbiotic bacteria, and viruses;
      egg and larval parasites are unlikely in adults.
      Decided and implemented 2026-10-13 (not yet run): a SILVA 138.2 SSU
      rRNA Kraken2 database (`00-references/03-silva-db`) run on
      all unmapped reads per pool in `01-variant-calling/05-kraken`, alongside PlusPF-16 on
      1M reads; summarized per parasite group, relative to host
      (Chironomidae) rRNA reads, by `_R/kraken-summary.R`. Check its
      warning about SILVA names that matched nothing. Caveat: parasite DNA
      may come from other specimens in the trap preservative.
      - [x] **Host denominator is empty (first run, 2026-10-30).** No
        unmapped read in any pool is classified as Chironomidae (1,173
        Diptera reads across all 62 pools): host rRNA maps to the
        assembly, so it never reaches the unmapped reads. `per_host_read`
        is NA everywhere. Replaced (owner's choice, 2026-10-30) by both
        reads per million unmapped reads (`per_m_unmapped`) and per million
        total reads (`per_m_total`, NA until `pool-qc-files.tsv` exists).
        Largest signals: fungal rRNA in H-2-10 (149k reads; *Candida*,
        *Trichosporon*), *Monocystis* (gregarine, Apicomplexa) in KS-2-13
        (2.6k), microsporidia in KS-1-13 (4.6k; *Binucleata*, *Senoma*),
        *Entomophthora* in SN-2-96 (1.2k).

- [ ] **Mitochondrial reads counted as T. gracilentus nuclear at
      CONTIG37:2,739,350-2,739,503** (found 2026-10-30;
      `_bash/tests/contig37-spot.sh` → `_data/contig37-spot.txt`). This ~150 bp of
      CONTIG37 matches the mitogenome's control region (99.3% to repeat
      copy at 1,191-1,337 of `Tgraci_mito_contig.fasta`, which
      `mito-collapse.sh` drops; 98.1% to the copy kept at 18,573-18,724 of
      `Tgraci_mitogenome.fasta`, in `unique_right`). Reads from those
      control-region copies map here at MAPQ >= 20, reaching up to 2.2
      million reads deep. Share of each pool's nuclear read bases in
      2,739,300-2,739,700 (from `bam-cov`): SN-1-96 13.5%, SN-2-96 13.0%,
      H-2-06 5.5%, SN-2-98 4.0%, SN-1-13 3.7%, KS-1-15-B 2.6%, SN-2-97
      1.3%, Lei-19 under 0.1%. Effects: inflates `target` in the 02-bwa
      table and `target_rate` in pool QC for high-mitochondrial pools;
      allele frequencies are not affected (mpileup caps depth at 8,000;
      `01-snape` masks sites above each pool's 95th coverage percentile).
      Options: (a) hard-mask the window in `02-hologenome` and rerun
      `02-bwa` onward; (b) exclude the window when counting `target`
      reads (`02-bwa` table, `pool-qc-files.py`); (c) leave and note.
      **Owner chose (b) 2026-10-30; implemented, not yet run:**
      `_bash/references/mito-like-nuclear.bed`; `03-pool-qc` counts each
      pool's reads there and `pool-qc-files.py` subtracts them from
      `target_rate` (new column `mitolike_rate`); `check-step.sh` notes it
      under the 02-bwa table and prints both rates for 03-pool-qc. The
      02-bwa table itself (from the jobs' own counts) is unchanged.

## Review steps

1. [ ] **Rebuild `timeseries-data.csv` from counts** (`tany.genobaypass` +
       `tany.snpdet`) with one fixed allele per SNP and an allele column.
       Currently `freq` is the BayPass reference allele at 17 candidates and
       the alternative at 16. Small; local.
2. [ ] **Explain the shared direction of the candidates.** All 33 have the
       on-average-rarer allele more common at low abundance (random SNPs: 52%).
       Misidentified *Tanytarsus* is ruled out (genitalia-checked males; no
       other *Tanytarsus* in Mývatn). DNA carried over from other trap taxa
       (more likely when T. gracilentus was scarce) is now tested by
       competitive mapping, the mitochondrial contamination index
       (`_R/mito-contam.R`), and Kraken2 (`_R/kraken-summary.R`). Other
       explanations to test:
       - noise in the smallest, lowest-coverage pools (1997a/b, 2013a: 48, 38,
         28 haplotypes) combined with picking the tail of 433k tests;
       - a cryptic lineage or immigrants at low abundance;
       - few-family sampling in low-abundance years.
       Diagnostics vs. logN and pool size: mapping rate, coverage,
       heterozygosity in size-matched subsamples, PCA of pools. ~0.5 day;
       local.
3. [ ] **Leave-out BayPass runs:** without the 1997 pools (candidates' median
       |r| with logN drops 0.58 → 0.27 without them), and with generation
       (a/b) as a second covariate. Cheap; cluster.
4. [ ] **Calibration and chain length, reported as a full grid:**
       - pseudo-observed data (POD) via `simulate.baypass()` (manual §4.1)
         with real Ω, pool sizes, and coverages, to set a null BF threshold;
       - longer chains (`-nval`); single runs currently give 178–235 SNPs
         ≥ 30 dB and 1,304 distinct across 10 runs; 52.96 dB is a PIP = 1
         ceiling at 1,000 samples;
       - covariate scaling (manual §2.3.3 strongly recommends it; current
         2.31 runs used raw logN, mean 8.67, SD 1.59; scaled by default in
         3.1);
       - Ising β = 0 only (decided 2026-11-04: β = 1 dropped; it assumes
         associated SNPs cluster through LD, whose extent here is unknown,
         and neighbours in a thinned subsample are ~270 bp apart; contig
         junctions affect only 43 of ~320k neighbour pairs.
         Was: β = 0 and 1; β = 1 only links SNPs adjacent in the input file;
         ~44 contig junctions);
       - covariates (decided 2026-11-04): primary `hm_logN_6`, the log
         harmonic mean of (N + 1) over the 6 generations before each pool
         (effective size over the recent past; crashes are the main
         question); sensitivity: logN and lag-1 logN. One covariate per
         job (the AUX model with several covariates fits a multiple
         regression). Files: `_R/baypass-covariates.R` →
         `_bash/03-select-time/covariates/`. Drafts and why the others
         weren't used: `_R/crash-covariate-drafts.R` →
         `_data/crash-covariate-drafts.{csv,txt}` (offset c in log(N + c)
         from 0.5 to 100 keeps `hm_logN_6`'s pool ranks; Pearson r with
         c = 1 is >= 0.97).
       Report all settings, not the best one. 1–2 days; cluster.
5. [ ] **Neutral variation through time:** read the `02-npstat` output
       (currently unused in `_R/`); per-pool diversity with pool-size-aware
       estimators; Ne through time from allele-frequency change between
       consecutive pools. Use an unascertained SNP set (the BayPass set drops
       mean frequency outside 0.1–0.9). Independent of 1–4. 3–5 days; local.
       Extended (2026-11-10) to an ABC test of crashes vs. crashes plus
       immigration from an unsampled source: design in `_R/abc-design.md`
       (approved 2026-11-12, before any diversity result was read). Code
       written 2026-11-12 and checked locally (`_bash/tests/abc-*-check.R`);
       see the design note's "Changes after approval" (approved
       2026-11-12). Inputs built 2026-11-12 (`_R/abc-inputs.R` →
       `tany_dir("abc")`, `_data/abc-inputs.txt`; sequencing error 0.00023,
       now used instead of 0.002) and uploaded to `/staging/l/lnell/dna/abc/`.
       Next:
       - container rebuilt as v2.6.0 (`sim-env`; 2026-11-12);
       - pilot (`_bash/04-diversity/README.md`): observed statistics and
         batch 1 of each model; submitted 2026-11-12 (cluster 12454873);
         the 5 simulation jobs went over 12 GB memory and were held
         (2026-11-13); `abc-stats.R` made leaner and requests raised to
         20 GB memory, 12 GB disk; released, all 5 finished (2026-11-16;
         mean 9-34 min per simulation by model). The observed job failed
         (pool names mangled when read; fixed in `964c336`), resubmit it.
         10,000 simulations per model instead of 25,000 (owner,
         2026-11-16; ~17,000 CPU-hours), in batches of 25; then the rest
         (2,180 jobs; commands in `_bash/04-diversity/README.md`);
       - `_R/abc-analysis.R` written 2026-11-16 (`abcrf` 2.0 installed
         locally), tested on stand-in data. Simulations finished
         2026-11-19 (2,186 jobs PASS; 11,000 per model incl. held-out;
         mean 6-17 min per simulation); outputs and observed statistics
         copied to both drives (MD5s match); analysis running;
       - Prior-predictive check failed 2026-11-19 (`_data/abc-results.txt`;
         design note change 12). Diagnosis (`_R/pool-excess.R` →
         `_data/pool-excess.txt`): pairwise divergence between pools is
         almost entirely per-pool (e_j + e_k explains R^2 0.9998; time
         adds ~1.2e-5 per generation, Ne ~ 4e4 if that were drift). Excess
         per pool 0.002-0.094, i.e. ~8-67 effective genomes vs. 28-80
         nominal; highest in SN-1-13, SN-1-07, SN-1-10, SN-2-15. It tracks
         sample year (rho 0.65; later samples worse), lower mapping rate
         (-0.59), fewer SNPs and private SNPs, and lower depth; not trap
         abundance, duplication rate, GC, or pool size. Tests of its cause
         (2026-11-19): not admixture from the owner's named lakes once time
         is controlled (`_R/pool-admixture.R` → `_data/pool-admixture.txt`:
         1 of 102 pool x lake f4 with |z| > 3), and not related
         individuals (`_R/pool-relatedness.R` → `_data/pool-relatedness.txt`:
         deviations in high-excess pools are no more correlated between
         SNPs 10 kb-1 Mb apart than in other pools, R <= 0.044). It behaves
         like extra sampling noise at each site, independent beyond
         ~1 kb, as from few template DNA molecules per site. Model
         revised with a per-pool template-sampling step (design change 13,
         2026-11-19; local check `_data/abc-tmpl-check.txt`); first run's
         simulations moved to `tany_dir("abc", "archive-v1")` and
         `/staging/l/lnell/dna/abc/archive-v1/`; pilot (batches 1-4 per
         model, cluster 12602514) submitted 2026-11-19; passed
         2026-11-20 (`_data/abc-pilot-check.txt`).
       - Main run done 2026-11-23 (2,200 batches of 25;
         copied to LAN_4TB_SSD, MD5s match; `_data/abc-results.txt`):
         all 235 observed statistics inside M2, M3, and M5's ranges;
         immigration (M2+M3+M5) chosen with posterior 1 (out-of-bag prior
         error 0.263), so "supported" by the design's rule, in all three
         sensitivity runs too (0.97 with temporal/F_ST statistics only).
         Crash-driven vs. constant size not resolved (M2 0.24, M3 0.35,
         M5 0.28; five-model prior error 0.65); scale and floor posteriors
         nearly as wide as their priors; m identifiable by the rule but
         barely (90% width 4.2 vs. prior 4.7). The support comes from 30
         statistics M1 and M4 can't reach: rare-allele share (16 of 17
         pools, above) and π / θ_W − 1 (14 of 17, below), i.e. an excess of
         rare alleles in every pool (`_R/abc-misfit.R` →
         `_data/abc-misfit.txt`); no F_ST or temporal F statistic is outside
         them. A pre-1977 expansion would also give that, and M1/M4 hold
         size constant before 1977; the design's `older` sensitivity
         variant (item 5) tests it. Owner chose to run it first, alone
         (2026-11-23): 10,000 per model, no held-out sets
         (`abc_info.txt` = `abc_info_older.txt`; main list kept as
         `abc_info_main.txt`); local check `_bash/tests/abc-older-check.R`
         → `_data/abc-older-check.txt` (an expansion 1e5 generations
         before 1977 gives π / θ_W − 1 = −0.23 and rare share 0.29, vs.
         0.05 and 0.14 without it). Submitted 2026-11-23 (cluster
         12655753). `older` runs 3-8x slower per batch than `main`
         (median 28 h for M1, single simulations up to 36.6 h); 10 M1
         batches were held at the 72-h limit (2026-11-30) and are rerun as
         one-simulation jobs with the same seeds (`abc_split` in
         `_R/make-job-lists.R`, `_bash/04-diversity/abc-combine-split.sh`).
         All 400 M5 batches (slowest model in `main`) were removed before
         starting and resubmitted as 5 parts of 5 simulations each (owner,
         2026-11-30). Parts submitted 2026-11-30 (cluster 12726829: 250 M1
         + 2,000 M5 jobs); when they pass `check-step.sh`, run
         `abc-combine-split.sh`. Round 3 (2026-12-02): 4 more batches held
         at 72 h (M1 366, M2 375, M3 53 and 216), rerun as 100
         one-simulation jobs; round 4: M3 357 (25 jobs); round 5
         (2026-12-03): M4 22, 40, 42, 90, 199, 260, 271 (175 jobs); round 6: M4 147
         (25 jobs) (cluster 12745595). 2026-12-04: all idle `abc-sims`
         jobs held (owner: BayPass covariate runs first; release with
         `condor_release -constraint 'JobBatchName == "abc-sims" &&
         (HoldReasonCode == 1 || HoldReasonCode == 15 || HoldReasonCode ==
         21)'`; 15 = submitted on hold, 21 = held at 72 h: M1 247 and M3
         47 on 2026-12-07, run with the old code, so nothing saved). Round 7: M2 12, M4 20, 281, 395 held at 72 h, removed,
         and resubmitted on hold as 100 one-simulation jobs (cluster
         12755963). Since 2026-12-04, simulations
         are saved to staging as they finish and restarted jobs resume
         (owner chose this over splitting all idle M5 parts;
         `_bash/04-diversity/README.md`), so held jobs can be released
         instead of split. First releases under it (2026-12-10): older
         M4 200 (12655753.1399, 15 of 25 simulations saved) and older M5
         51s4 (12726829.503, 4 of 5 saved), both held at 72 h, resuming
         from `sims/partial/`; if M4 200 hits 72 h again, release it
         again rather than split it. Finished 2026-12-15: all 4,248 jobs
         OK; `abc-combine-split.sh` joined the last 427 split batches
         (2,000 of 2,000 outputs); copied to LAN_4TB_SSD `abc/sims/`
         (sizes match). `_R/abc-analysis.R` failed on its first variant
         (columns of variant tables weren't renamed; fixed 2026-12-15) and
         was rerun: main results unchanged; **`older`: immigration
         P = 0.872, not supported by the 0.9 rule** (M1 0.06, M2 0.24,
         M3 0.24, M4 0.08, M5 0.23; two-group out-of-bag error 0.36 vs.
         0.26 in `main`). So allowing a pre-1977 size change removes the
         design's support for immigration. Owner, 2026-12-16:
         immigration withdrawn, ABC out of the January 2027 talk, only
         low-cost checks (outside checks and power check: first item
         under "Next").
       - on hold (2026-12-16; not low-cost, and the simulations' error
         model would need per-site error rates first,
         `_data/abc-error-cluster-check.txt`):
         - posterior-predictive simulations from `_data/abc-ppc-params.csv`
           need a job mode that reads a parameter file (`abc-sim.py --fix`
           per simulation; not written yet);
         - sensitivity variants `power`, `widen`, and `mu` (not in the job
           list).
6. [ ] **Drift vs. selection:** test whether candidate frequency changes
       exceed what genome-wide Ne implies. After 2–4.

## Other analysis items

- [x] **Bayes factor cutoff for candidates.** `baypass-analysis.R` used
      median BF ≥ 30 dB over 10 runs, taken from Gautier et al. 2018 (a
      convention, "decisive" on Jeffreys' scale), not calibrated to these
      data. Related: review step 4 (POD-based null threshold via
      `simulate.baypass()` with real Ω, pool sizes, and coverages); the
      2025 single runs gave 178-235 SNPs ≥ 30 dB but only 33 by the median;
      the ceiling is now 59.96 dB (5,000 samples; was 52.96), and the
      2026 timing run had 28 SNPs at it. Decide the cutoff (or the
      calibration that sets it) before reading the 2026 candidate results,
      so the choice can't follow them (2026-11-06).
      - POD calibration written 2026-11-07 (RERUN-CHECKLIST I5):
        `_R/baypass-pod-inputs.R` → `04-baypass-pod` →
        `_R/baypass-pod-threshold.R` (null quantiles of single-run and
        median-of-10 BF; expected false positives per cutoff for each
        setting's SNP count). π is resampled from the real core-model
        estimates rather than drawn from the fitted Beta, to keep the real
        frequency spectrum (checked in `_data/baypass-pod-inputs.txt`).
      - Open: the rule that turns this into a cutoff, to be fixed before
        `compare_real <- TRUE` (estimated FDR with real counts). Options:
        expected false positives ≤ a set number (POD only), or estimated
        FDR ≤ a set level, or keep 30 dB and report its expected false
        positives. BayPass manual v3.1 (§5.2-5.3): 20 dB is "decisive"
        on Jeffreys' rule; PODs "can be used to compute empirical
        p-values and to derive q-values ... to control for multiple
        testing" (Storey and Tibshirani 2003). Decided 2026-11-07
        (owner): estimated FDR via Storey's q-values from POD empirical
        p-values, reporting both q ≤ 0.05 and q ≤ 0.10; no pooling of
        the covariates' PODs; 400,000 POD SNPs per setting. Resolution
        limit: the smallest empirical p is 1 / 400,001 ~ 2.5e-6, so among
        ~1 million tests q ~ 0.05 needs ~50 real SNPs at least that extreme
        (q ~ 0.10: ~25; fewer for mp100, and somewhat fewer when Storey's
        estimated null proportion is below 1).
      - Sensitivity (owner, 2026-11-07): generalized Pareto fit to each
        POD tail (`_R/baypass-pod-threshold.R` step 4) for p below
        1 / 400,001, reported next to the empirical q-values, not used for
        candidates. Criteria for whether the fit works are fixed in the
        script (shape estimates agree across 3 thresholds; predicted POD
        exceedances match observed). If it doesn't work, run a second
        400,000-SNP POD per setting. Known weakness: a fitted shape < 0
        gives the tail an end point, and real BFs beyond it get p = 0
        (counted in the output).
      - Then: switch the candidate rule in `_R/baypass-analysis.R` (now
        median ≥ 30 dB) to the q-values from `_R/baypass-pod-threshold.R`
        (`_data/baypass-qvalues.rds`).
      - Limits: PODs follow the BayPass model, so the null has no LD
        between SNPs and none of the depth-related structure in the real
        SNPs (`_R/baypass-omega-differences.R`); SNAPE ascertainment isn't
        mimicked.
      - Done 2026-11-19 (details in `_bash/RERUN-CHECKLIST.md` I5,
        items 4-8): the POD null was checked (Ω re-estimate,
        `_data/baypass-pod-diagnose.txt`, `_data/baypass-pod-correct.txt`;
        dispersion, `_data/baypass-pod-xtx.txt`; real vs. POD P(δ),
        `_data/baypass-pdelta-check.txt`). Statistic: median BF with ties
        at the ceiling broken by median |M_Beta| / SD_Beta (owner,
        2026-11-19; same power as BF in `_data/baypass-pod-spike.txt`).
        GPD dropped (fails from the ceiling pile-up); real SNPs at least
        as extreme as every POD SNP are flagged `beyond_null`. Reading:
        `_R/baypass-read-bf.R` → `_data/baypass-bf.rds`; q-values: step 5
        of `_R/baypass-pod-threshold.R` → `_data/baypass-qvalues.rds`.
        Result: no candidates at q ≤ 0.10 in any setting x covariate
        (Storey π0 = 1 in all; smallest q 0.17-0.98). SNPs beyond the null:
        0-15 per set; the strongest is a 9-SNP cluster on CONTIG18
        (373,124-373,206) for `hm_logN_6` in mp050 and mp075, at the BF
        ceiling in all 10 runs (q 0.21-0.24)
        (`_data/baypass-check-candidates.txt`).
      - Sensitivity added after these results (owner, 2026-11-19): GPD
        tail fit to the POD null of median z (no ceiling), same criteria
        as the BF fit (`_R/baypass-pod-gpd-z.R` →
        `_data/baypass-pod-gpd-z.txt`). The fit works in 4 of 9 pairs
        (`logN_lag1` in all settings, `logN` in mp100); it fails for all
        `hm_logN_6` and for `logN` in mp050 and mp075, mostly by
        predicting more null SNPs at the extreme than observed. Where it
        works, the fitted null tail is heavy (shape 0.30-0.42), so the
        strongest real SNPs get p 3.5e-6 to 1.4e-5, not below the
        empirical floor; no SNP reaches q <= 0.10 (smallest q 0.62-0.95).
      - 17-pool rerun (without SN-1-95; 2026-11-30): the P(δ) check
        failed in 5 of 9 pairs, so the POD null is shifted up by Δ =
        10 log10[odds(real P(δ)) / odds(POD P(δ))] (owner; up to 0.39 dB;
        `_R/baypass-pdelta-tolerance.R`). Result: no candidates at
        q ≤ 0.10 with Δ or 2Δ (smallest q 0.110); without the shift, 20
        and 22 hm_logN_6 SNPs in mp050 and mp075, driven mostly by a lower
        π0 estimate. CONTIG18 cluster again beyond the null
        (`_bash/RERUN-CHECKLIST.md` K5, `_data/baypass-check-candidates.txt`).
      - Exploratory screen of all 26 regions (16 after the depth filter of
        2026-12-01, below) beyond the null in mp050 or
        mp075 (owner, 2026-11-30; chosen after the results, so not
        evidence of association; `_R/beyond-null-regions.R` →
        `_data/beyond-null-regions.{txt,csv}`,
        `_plots/beyond-null-regions.pdf`). 9 regions have median relative
        depth 0.18-0.29, below all but 0.4% of mp050 SNPs, and most of
        them lack reads in 5-8 pools; 8 regions have none of the six
        artifact flags (CONTIG27:48,700-48,702, CONTIG39:3,623,088,
        CONTIG39:4,267,464, CONTIG40:2,486,651, CONTIG43:150,268-150,273,
        CONTIG43:5,286,358, CONTIG43:7,456,086-7,456,091,
        CONTIG44:6,124,708). Beyond the null in mp100 too: CONTIG27,
        CONTIG39:3,621,820-3,621,976, CONTIG39:4,267,464.
        Genome-wide follow-up (`_R/baypass-depth-check.R` →
        `_data/baypass-depth-check.txt`): the real top 0.1% by BF has 2-6x
        the POD's share of low-depth SNPs (median relative depth < 0.67:
        10-16% vs. 5-7%; all SNPs 5% in both), so the POD null is too
        light for low-depth SNPs.
        Tried and removed: a depth-stratified null (2026-11-30, commit
        `2420dad`), comparing each real SNP only with POD SNPs in the same
        bin of median relative depth (8 bins at POD quantiles 1, 5, 25,
        50, 75, 95, 99%). No SNP reached q ≤ 0.10 (smallest q 0.418);
        within bins, real SNPs had up to 4.75x the expected share of
        p ≤ 0.001 below relative depth 0.40 and 0.3-0.6x above 1.24.
        Removed by the owner (2026-12-01): the end bins hold ~4,000 POD
        SNPs, so low-depth SNPs could never get strong evidence, and a
        depth filter does the same with less complexity. Stratification also
        couldn't fix the mismatches, which were within depth bins.
        Depth filter (owner, 2026-12-01; step 5 of
        `_R/baypass-pod-threshold.R`, depths from `_R/baypass-snp-depth.R`):
        SNPs with median relative depth < 0.5 dropped from the real data and
        the POD alike (1.8% in mp050, 1.6% mp075, 0.5% mp100, same shares in
        the POD); Δ shift kept; no cutoff sensitivity (owner). Result: no
        SNP at q ≤ 0.10 in any pair (smallest q 0.115, mp075 hm_logN_6;
        without the shift, 21 hm_logN_6 SNPs in mp075 at q ≤ 0.10, smallest
        q 0.097). Diagnostic (not part of the rule): observed / expected
        share of p ≤ 0.001 still falls steadily with depth, 1.1-3.1x at
        0.5-0.67, 1.2-1.5x at 0.67-0.9, 0.9-1.1x at 0.9-1.1, 0.3-0.9x above
        1.3, so the filter removes the worst SNPs but not the trend. The
        region screen now has 16 regions: the 10 with median relative depth
        < 0.5 (the 9 very-low-depth ones and CONTIG38:4,281,206) drop out;
        the 8 unflagged regions remain.
        Depth trend (`_R/baypass-depth-overdispersion.R` →
        `_data/baypass-depth-overdispersion.txt`, 2026-12-01): real / POD
        XtX rises as depth falls (99th percentile 1.11-1.14 below relative
        depth 0.5, 0.93-0.95 above 1.3; overall ~1.00 in all settings), and
        the same for between-pool frequency variance in mp100 (1.11 to
        0.92). Real high-depth SNPs vary less than the model, which extra
        read noise can't explain; fits the depth-dependent Ω (item on Ω and
        depth below): one Ω for all SNPs is too narrow at low depth and too
        wide at high depth. Not addressed in the null.
        Raw-read and context checks of the 8 unflagged regions (owner,
        2026-12-01; `_R/regions-raw-reads.R` → `_data/regions-raw-reads.txt`,
        `_R/regions-context.R` → `_data/regions-context.txt`,
        `_data/regions-go.csv`): reads anchored on unique 20-mers either
        side, counted without mapping in all 35 pools. Four are simple
        SNPs (≤ 3% of anchored reads with an indel): raw frequencies agree
        with mapped (r 0.82-0.94) and keep the association, a little weaker
        (CONTIG39:3,623,088 logN_lag1 raw r 0.71-0.77 vs. mapped 0.89;
        CONTIG39:4,267,464 logN -0.78 vs. -0.82, in a dynein heavy chain
        CDS, Dhc1 ortholog; CONTIG40:2,486,651 hm_logN_6 0.54-0.82 vs.
        0.87, anchors disagree; CONTIG43:150,268-150,273 0.69-0.72 vs.
        0.76, 5 kb from a trehalose transporter, pippin). The other four
        tag an indel haplotype, as at CONTIG18: 24-58% of anchored reads
        carry an indel vs. the assembly and reads without one nearly all
        carry the same allele (79-100% by anchor), so the indel share is
        roughly the haplotype's frequency; it
        tracks the mapped frequency (|r| 0.60-0.89) and the covariate more
        weakly than mapping (|r| 0.32-0.71 vs. 0.61-0.77) (CONTIG27:48,700,
        intron of a thioredoxin-interacting-protein gene;
        CONTIG43:5,286,358, intron of mRpL46; CONTIG43:7,456,086, 323 bp
        from an unannotated gene; CONTIG44:6,124,708, 229 bp from a fatty
        acid synthase, FASN3). No region has a paralog in the assembly
        (BLAST of both haplotypes); all are polymorphic in the 2019
        spatial pools. GO terms per gene are listed, not tested (8 genes).
        Open: whether any of this goes further.
        Median BF (dB; * = beyond the null) of the region SNPs in their
        covariate, mp050 / mp075 / mp100 (`_data/baypass-qvalues.rds`;
        ceiling 59.96): CONTIG27:48,700 hm_logN_6 60.0* / 60.0* / 60.0*;
        CONTIG39:3,623,088 logN_lag1 47.3* / 58.5* / -;
        CONTIG39:4,267,464 (Dhc1) logN 60.0* / 60.0* / 60.0* (no evidence
        with the other two covariates, p 0.2-0.4); CONTIG40:2,486,651
        hm_logN_6 48.3 / 42.9* / -; CONTIG43:150,268 41.4 at most outside
        mp075 (43.5*); CONTIG43:5,286,358 (mRpL46) 52.2* / 53.9* / 47.0;
        CONTIG43:7,456,086 48.2 / 45.4* / 50.4; CONTIG44:6,124,708 (FASN3)
        58.5* / 46.2* / 46.3. Where "beyond the null" falls differs by run
        (smallest BF beyond / largest not beyond: mp050 hm_logN_6 52.2 /
        48.3, mp075 hm_logN_6 42.6 / 40.3; logN at the ceiling in mp050 and
        mp075, ties broken by z).
        **Fertility annotations (owner's observation, 2026-12-03; not
        tested).** 4 of the 6 genes with a fly match (Dhc1, mRpL46, FASN3,
        CG1105) relate to fertility in FlyBase: Dhc1 and FASN3 directly;
        mRpL46 and CG1105 through trichogen cells, with expression changed
        by exposure to rival males in *D. melanogaster* (RNA 23:1048,
        https://rnajournal.cshlp.org/content/23/7/1048). Owner's idea:
        mating (possibly sperm) competition may be fiercer in high-abundance
        years; scarce mates in low-abundance years seem less likely to
        matter. Problems with reading it as evidence:
        (a) The evidence per gene is weak where it matters. Only Dhc1 is
        clean (simple coding SNP, raw r -0.78/-0.79 vs. mapped -0.82, 77%
        identity), and it's from the logN sensitivity analysis. mRpL46 is
        mixed (one anchor agrees, r 0.77; on the other the SNP looks fixed
        and an indel carries the signal; 48% identity). FASN3's SNP isn't
        in raw reads (alt share 0); it tags an indel whose share
        correlates -0.49 with hm_logN_6 vs. -0.75 mapped, and flies have
        three FASN paralogs. CG1105 doesn't reproduce in raw reads (r -0.11
        vs. 0.76 mapped) and its match is poor (25% identity, e 1e-18, an
        arrestin-like family with many paralogs).
        (b) Whether trapped males had mated is unknown (owner,
        2026-12-03), but genotypes are fixed at conception, so mating
        competition in generation t can't change frequencies in the males
        trapped in t (unless the chance of being trapped depends on mating
        behaviour; emergence traps catch males on emergence, so assumed
        small). It acts through which parents reproduce, and for a
        locus not on a sex chromosome the shift appears equally in sons and
        daughters. Sampling only males doesn't make the design more
        sensitive to it (exception: loci linked to sex determination, not
        known for *Tanytarsus*). A covariate of earlier generations
        (`hm_logN_6`, t−6 to t−1; `logN_lag1`) is consistent with selection
        through parents; `logN` (generation t) isn't, so Dhc1, whose
        evidence is only with `logN`, doesn't count as a case (owner,
        2026-12-03).
        (c) No base rate: a large share of fly genes are expressed in
        testis, have a male-sterile phenotype, or respond in some
        social or mating experiment; 4 of 6 isn't enrichment, and 6 genes
        give no power to test it.
        (d) Direction isn't settled in theory: density can raise mate
        competition or make mates scarce (Kokko and Rankin 2006, Phil.
        Trans. R. Soc. B 361:319-334, "Lonely hearts or sex in the city?";
        not in Zotero). In swarm-mating insects the operational sex ratio
        and swarm structure may matter more than census density.
        - [x] **Gene-set test (owner chose the density-dependent version,
          2026-12-03; design approved 2026-12-04, `_R/sexsel-design.md`).**
          Sets from phenotypes and screens, not GO (owner): male and female
          fertility from FlyBase FB2026_03 allele phenotypes; genes changed
          in the same direction in both replicates after rival exposure
          (Mohorianu et al. 2017, RNA 23:1048, Tables S3A–B; owner's copy
          in `~/_data/flybase/`); bristle-shaft genes from the notum RNAi
          screen of Mummery-Widmer et al. 2009 (Nature 458:987, Suppl.
          Table 2; its `Homozygous` "steril" column is the insertion line's
          fertility, not a knockdown phenotype). One-way best BLASTP hits
          to *D. melanogaster* (owner, 2026-12-04). Circular-permutation
          test of mean −log10(`p_emp`) per gene ± 2 kb; `hm_logN_6`
          primary, `logN` negative control.
          - Orthologs (`_R/sexsel-orthologs.R` → `_data/sexsel-orthologs.{csv,txt}`):
            10,779 of 14,548 genes have a best hit (7,387 reciprocal).
          - Sets and base rate (`_R/sexsel-gene-sets.R` →
            `_data/sexsel-gene-sets.{csv,txt}`): male fertility 565 genes
            (5.2% of genes with a hit), female fertility 1,000 (9.3%),
            rival 334 (3.1%), bristle 651 (8.0% of screened). Of the 6
            region genes, none is in the male set; FASN3 is in the female
            and rival sets; CG1105 and mRpL46 are in the bristle set; Dhc1's
            FlyBase phenotypes are auditory and neurophysiological.
            mRpL46's rival link is from Ellis and Carney 2011 (Mohorianu et
            al. Table S8B), not Mohorianu et al.'s own DE.
          - Result (`_R/sexsel-geneset-test.R` →
            `_data/sexsel-geneset-test.{csv,txt}`, 2026-12-04; medians over
            3 subsamples, mp050 / mp075 / mp100): support rule not met.
            Male fertility with `hm_logN_6`: enrichment 1.026 / 1.026 /
            1.038, p 0.051 / 0.052 / 0.030 (1 of 3 settings ≤ 0.05; 2 of 3
            with the 8 regions' genes removed, p 0.048 / 0.048 / 0.030).
            Not with `logN_lag1` (p 0.42–0.59) or `logN` (0.59–0.81).
            Male − female difference > 0 but p 0.24–0.31: the female set is
            also enriched (`hm_logN_6` 1.013–1.026, p 0.04–0.14; `logN`
            p 0.03–0.05, the negative control). Rival and bristle sets: no
            enrichment (p ≥ 0.11). Same with `p_emp_x2`, `p_emp_none`; the
            max-gene-score version is weaker. Checks: random background sets
            give calibrated p (3% ≤ 0.05; KS p 0.75); replacing 1% of
            set-window SNP statistics with top-1% draws gives enrichment
            1.07, always detected, so the observed 1.03 would be a small
            effect. Read: at most a weak, borderline signal for fertility
            genes in general, not specific to males or to rival response,
            and `hm_logN_6` is partly confounded with past δ13C (below).
          - [x] Confound check (`_R/sexsel-covariates.R` →
            `_data/sexsel-covariates.txt`, 2026-12-03): over the 17 pools,
            `hm_logN_6` vs. mean δ13C anomaly over t−6 to t−1 r = −0.50
            (Spearman −0.50, p 0.04; 27 of 102 generation values missing,
            SN-1-07's mean from 1 of 6), vs. water-temperature anomaly
            −0.29; `logN_lag1` −0.41 (δ13C, n 14), −0.20 (temperature);
            `logN` −0.65 (δ13C, n 16), −0.44 (temperature). Past abundance
            and past food (δ13C) are partly confounded, so an association
            of a set with `hm_logN_6` can't be credited to density alone;
            temperature is less of a concern.
          - [ ] Auditory / swarm-detection gene-set test: see **Next** at
            the top of this file.
          - [ ] Direct test, needs fieldwork: males in copula vs. unmated
            males from the same swarms across densities (wing length;
            pool-seq of both groups).
      - [ ] **Larger POD (potential next step; owner, 2026-12-03: not
        now).** The POD's resolution, not just the evidence, limits the
        q-values. Empirical p can't go below 1 / (n_pod + 1) = 2.5e-6, and
        with π0 = 1 the smallest q is about m / (n_pod × k) (m real SNPs,
        k real SNPs at the floor). E.g. Dhc1 (logN, mp050): beyond the null
        in all 3 settings, yet q = 1,001,912 × 2.5e-6 / 4 = 0.64, since ~2.5
        null SNPs would reach the floor by chance and 4 did. Cost, from the
        `04-baypass-pod` logs: each job (400,000 SNPs, one covariate run,
        8 cores) took ~36 h wall and ~270 core-hours (1.2 GB memory, 4 GB
        disk). An extra 400,000-SNP batch for all settings and covariates
        is 3 × 3 × 10 = 90 jobs, ~24,000 core-hours (core-model runs not
        needed; new inputs from `_R/baypass-pod-inputs.R` with new seeds;
        Ω is fixed, so batches pool). Options: 2 extra batches (180 jobs,
        ~49,000 core-hours; n_pod 1.2M ≥ m, so the null resolves 1/m;
        smallest q for k = 4 ~0.21); 6 (540 jobs, ~146,000 core-hours;
        ~0.09 for k = 4); 24 (2,160 jobs; q 0.10 for k = 1). Best case
        only: SNPs at today's floor may not stay there. Δ must be
        recomputed over the pooled POD. Larger jobs save no core-hours
        (BayPass time ~linear in SNPs), and ~750,000-SNP jobs would run
        near the 72 h limit. If run, for every setting and covariate, with
        the target fixed beforehand.
        **Reporting rule until then (owner, 2026-12-03):** state BFs
        (median, dB) and whether a SNP is beyond the null, not q-values.
      - Structural variants associated with covariates: not tested yet.
        Options noted 2026-11-30: read depth in windows per pool (copy
        number) vs. covariates; split-read / discordant-pair calls (BAMs
        on staging, `dna/bwa/`, 309 GB; most reads merged by BBMerge, so
        split reads more than discordant pairs); and SV alleles found in
        the long-read (nanopore) individual, counted in each pool (the 2019
        flye/NECAT/NextDenovo/SMARTdenovo assemblies are built from that
        same individual's nanopore reads (owner, 2026-12-01), so they add
        no other individuals).
        Split-read / discordant-pair calls (option 3): design draft
        `_R/sv-design.md` (2026-12-18; remap without `-M`, merging, or
        MAPQ filter, then Delly); not started, owner undecided.
        Option 1, copy number from read depth (owner, 2026-12-01;
        `_R/cnv-depth-screen.R` → `_data/cnv-depth-screen.{txt,csv}`): 1-kb
        windows, depth normalized per pool and GC-corrected, Pearson r with
        each covariate across the 17 SN pools, as Fisher z. Null: Efron's
        empirical null (owner, 2026-12-02; `locfdr`, maximum likelihood)
        fitted to the bulk of windows. Earlier rules, replaced: a
        rank-based genome null (p uniform by construction), then 200
        permutations of the covariate, which didn't absorb a genome-wide
        depth shift with logN (median r 0.13; 57,836 windows at q ≤ 0.10).
        Result: hm_logN_6 none at q ≤ 0.10 (fitted null SD 1.29); logN none
        (null mean 0.30, SD 1.62; locfdr warns the middle of the z
        histogram isn't normal, so its null is shaky); logN_lag1 one region,
        CONTIG32:1,001,000-1,003,000 (2 windows, q 0.079, near
        CONTIG32-_anno1.g460).
        CONTIG32 check (`_R/cnv-contig32.R` → `_data/cnv-contig32.txt`,
        2026-12-02): no sign of a discrete copy-number variant. Depth in
        100-bp bins has no step or zero-depth stretch (breakpoints); the
        correlation with logN_lag1 is spread over the whole 35 kb examined
        (median r 0.25 in the flanks, 0.58 in the region), not confined to
        it. Region / flank depth 0.99-1.22 in SN pools (r 0.69 with
        logN_lag1) and 1.04-1.28 in the 2019 lakes, so the region reads a
        little deep everywhere. Single copy in the assembly (BLAST), no
        long A/T runs, one short GA-rich repeat; 126 bp of it conserved in
        Chironomus. Nearest gene g460 (broad-complex core protein; ends
        6.7 kb away). Reads as a local, gradual depth pattern tied to
        pool-level effects more than a polymorphic deletion or duplication;
        a duplication at ~20% can't be ruled out from depth alone.
        Option 2, indels (`_R/indel-design.md`; owner's decisions
        2026-12-02: freebayes pooled-continuous, homopolymer indels reported
        separately, Ω fixed from SNPs, spatial pools called too). Container
        v2.7.0 built; `01-variant-calling/06-bam-index` done (35 jobs);
        `02-allele-freqs/05-freebayes` (77 chunks; duplicates removed per
        chunk slice, so no second set of BAMs: staging had ~150 GB free,
        owner 2026-12-02): test chunk CONTIG45_002 finished 2026-12-03
        (cluster 12738424): 19.1 h, peak memory 2.7 GB, disk 9.0 GB;
        duplicates removed 16-37% per pool slice; output copied to
        `tany_dir("freebayes")` (MD5 matches). Review
        (`_R/freebayes-test-chunk.R` → `_data/freebayes-test-chunk.txt`):
        43,616 indel records at 38,611 positions; 837 records duplicate
        another (pos, ref, alt) after splitting complex alleles (the
        combine step must sum their alternate counts per pool); 4.5% in
        soft-masked repeats; 8.0% at homopolymer runs >= 8 bp. With the
        design's allele (>= 2 SN pools with >= 2 reads), MAF >= 0.05, and
        repeat filters: 6,942 (3.5 per kb), 5,713 non-homopolymer (78% of
        them 1-5 bp, 109 > 20 bp), median SN frequency 0.17. Scaled to the
        92 Mb in the 77 chunks: ~320,000 indels (~260,000 non-homopolymer),
        about as many as one SNP subsample, so BayPass and POD costs are
        about those of the SNP runs. Sample names in the VCF carry the
        barcode (`SN-1-02_S55_CTGTACCAAC`). Owner, 2026-12-04: other 76
        chunks submitted at 6 GB memory (cluster 12750509; list
        `logs/05-freebayes/regions_rest.txt` on the submit server, all
        chunks but CONTIG45_002); indels analysed as one set, not thinned
        into subsamples. 2026-12-04: CONTIG37_002 held at 6 GB memory
        after 5.8 h (other finished chunks peaked at ~1.5 GB); memory
        raised to 16 GB with `condor_qedit` and released. CONTIG39_003
        failed (exit 8): freebayes exited 0, but `bcftools norm` found a
        record at CONTIG39:4114804 with 8 columns instead of 35 (no
        FORMAT or sample columns) and stopped; raw.vcf was in job scratch
        and is gone. Cause unknown (the job also disconnected and
        reconnected once). Owner (2026-12-04): `05-freebayes.sh` now logs
        records with the wrong number of fields and, if `bcftools` fails,
        keeps raw.vcf and norm.err in `/staging/l/lnell/dna/freebayes/failed/`
        (local check `_bash/tests/freebayes-norm-fail-test.sh`, PASS);
        CONTIG39_003 resubmitted with it (first logs kept as
        `logs/05-freebayes/CONTIG39_003.*.fail1`); the rerun passed
        2026-12-05 (15.3 h; 0 records with the wrong number of fields;
        31,116 indel records), so the first failure was probably a
        one-off write problem. ap2001's schedd was down 2026-12-06 to
        12-07 after an unannounced restart; CONTIG37_002 (16 GB) restarted
        from scratch 2026-12-07 and passed 2026-12-08 (15.6 h in its last
        run; peak 11.9 GB; 0 records with the wrong number of fields;
        41,136 indel records). `check-step.sh` 2026-12-08: 76 of 77
        chunks pass (1,943,323 indel records). CONTIG38_003 had also
        failed, on 2026-12-04 with the old script (exit 8; `bcftools
        norm`: "Extreme FORMAT/AO value encountered and set to missing"
        at CONTIG38:4124215, then 1 of 35 sample columns), so no raw.vcf
        was kept. Since the identical CONTIG39_003 rerun passed, both
        failures look non-deterministic. CONTIG38_003 resubmitted with the
        current script 2026-12-08 at priority 10 (cluster 12783492; first
        logs kept as `CONTIG38_003.*.fail1`; a duplicate submission,
        12783493, was removed before it started, and its submit and abort
        events share the log). The 76 finished chunks (152 VCF and index
        files, 1.3 GB) copied to LAN_4TB_SSD `tany_time/freebayes/`
        2026-12-08 (MD5s match staging) and synced to lan_images4 (MD5s
        match). CONTIG38_003 rerun passed 2026-12-09 (0 records with the
        wrong number of fields; 39,609 indel records), so both earlier
        failures look non-deterministic; copied to both drives (MD5s
        match). `check-step.sh`: 77 of 77 PASS, 1,982,932 indel records.
        Combine step done 2026-12-10 (`_data/indel-combine.txt`): SNP
        coverage ceilings from `02-allele-freqs/06-snp-maxcov`
        (`_data/indel-snp-maxcov.txt`; 567 of 748 pool x contig ceilings
        equal the mask's percentile rule, 95% within 1.2%); 173,464
        non-homopolymer and 36,385 homopolymer indels at mp075. 16% of
        records carry a spanning-deletion allele (`ALT = X,*`), which the
        test-chunk review parsed as missing, so its projection undercounted.
        BayPass on both sets (Ω fixed from SNP mp075 subsample 1;
        `logN_adult1`, `logN_larval1`, `wtemp_1`, `d13C_1`, `cohort`; 10
        runs: 100 jobs) submitted 2026-12-10 as cluster 12814503 (first
        submission failed on macOS `._` files; `_bash/RERUN-CHECKLIST.md`,
        M2; the fix was confirmed when the first resubmitted job passed
        every step on 2026-12-10; all 20 `d13C_1` jobs used 16 pools,
        the rest 17, per the BayPass logs, checked 2026-12-16). 2026-12-11 (`check-step.sh`): 86 OK, 2
        running, 12 non-homopolymer jobs failed only at the move to
        staging ("Disk quota exceeded", file quota): cohort run4, run9;
        d13C_1 run8; logN run10; logN_lag1 run4, run8, run9; wtemp_1
        run3, run5-8. Resubmitted 2026-12-11 (owner) as cluster
        12821528, same seeds, from
        `logs/03-baypass-beta-indel/resubmit-2026-12-11.{sub,txt}` on the
        submit server; the failed jobs' logs moved to
        `logs/03-baypass-beta-indel/quota-failed-2026-12-11/` so
        `check-step.sh` reads the new ones. The 86 outputs copied to LAN_4TB_SSD `baypass-beta/`
        (2026-12-11; sizes match staging, all tars readable) and
        synced to lan_images4. All 100 jobs passed `check-step.sh`
        2026-12-13; the last 14 outputs copied to LAN_4TB_SSD the same
        day (all 100 sizes match staging; lan_images4 at the next sync).
        BF summaries done 2026-12-16 (`_R/baypass-indel-bf.R` →
        `_data/baypass-indel-summary.txt`): median BFs only, no null.
        Indel P(δ) is below the SNPs' for the same covariate (e.g.
        larval1, nonhp 0.0034 vs. SNP mp075 0.0059), and the share of
        indels >= 20 dB is about half the SNPs' (0.01-0.03% vs.
        0.02-0.06%); not interpretable without indel PODs. 3 nonhp
        indels sit at the BF ceiling in all 10 runs: CONTIG20:300597
        (larval1), CONTIG44:8694982 (larval1 and cohort; relative depth
        0.53), and CONTIG45:3164363 (d13C_1), inside the SNP
        beyond-null region CONTIG45:3164341-3164371.
        Genes at the top regions: `_data/baypass-indel-top-genes.csv`
        (`_R/baypass-env-top-genes.R` with the indel regions).
        Raw-read check done 2026-12-16 (owner: top regions of every set
        and covariate plus the ceiling indels; `_R/indel-raw-reads.R` →
        `_data/indel-raw-reads.txt`, `-summary.csv`; 94 indels, 171 of
        176 anchors with >= 10 pools of >= 10 reads; 3 indels with no
        unique anchor). Reference bias is small for these indels: median
        raw - mapped frequency 0.01-0.02 for 1-5 bp, 0.06 for 6-20 bp;
        median raw-mapped r 0.84-0.89. Associations weaken in raw reads
        (median |r| with the covariate 0.54 raw vs. 0.71-0.73 mapped;
        same sign 94-96%), partly expected from picking the top BFs.
        Ceiling indels: CONTIG44:8694982 holds up (raw r 0.85-0.93 with
        mapped; cohort 0.62-0.82 raw vs. 0.75) but is a multi-allelic AT
        repeat with a divergent haplotype (62-70% of reads "other");
        CONTIG20:300597 fails (no read carries the reference allele;
        the mapped frequency is an artifact); CONTIG45:3164363 can't be
        checked (in a ~180-bp tandem repeat, as is the SNP region
        CONTIG45:3164341-3164371 beyond the null). Report page:
        `_plots/baypass-indel-report.html` (`_R/baypass-indel-report-data.R`;
        private claude.ai artifact "BayPass indel scan", 2026-12-16).
        Indel PODs (M3): not before the January 2027 talk (owner,
        2026-12-16), as for the SNP covariates of 2026-12.
      - [ ] **Container name back to `tany_time.sif`** after the `older` ABC
        jobs (and their split parts) finish and are joined: v2.7.0 is built as
        `tany_time_v2.7.0.sif` so queued ABC jobs keep v2.6.0 (owner,
        2026-12-02). Then `mv` it over `tany_time.sif` on staging, and set
        `OUT_SIF` in `_bash/_apptainer/_build.sh` and `container_image` in
        `06-bam-index.sub` and `05-freebayes.sub` back.
      - **Closed 2026-11-21 (owner): CONTIG18 recorded as an exploratory
        finding, no further work.** Summary: a single old allele (B),
        ~15% divergent from the assembly over ~80 bp of AT runs in the
        last intron of g4149 (LRR protein), 36-118 bp before exon 7; at
        intermediate frequency in every pool (SN and 18 lakes of 2019) and
        carried by the nanopore individual; read mapping undercounts it
        and inflated its BayPass evidence ~13x (raw-read association with
        hm_logN_6 weaker but present, r 0.67); diversity around it only
        modestly and unevenly raised. Consistent with balancing selection
        but not evidence of it; also a case of mapping distorting allele
        frequencies at an indel-rich site. Details below.
      - Exploratory look at the CONTIG18 locus, below threshold and chosen
        after the results (owner, 2026-11-19; `_R/contig18-locus.R` →
        `_data/contig18-locus.txt`, `_plots/contig18-locus.pdf`): the 9
        SNPs are one haplotype (frequencies correlate at median 0.985),
        inside an LRR-protein transcript (g4149) in a cluster of LRR,
        Toll, and serine-protease (persephone) genes. Its frequency rises
        with hm_logN_6 (r 0.79; 0.75-0.83 leaving out any pool; 0.80
        before and 0.67 after 2003), but read depth there falls as it
        rises (r -0.75), so reads carrying it likely map poorly and its
        frequency is underestimated. Masked in SN-1-07 and SN-1-95, so
        absent from mp100. Raw reads (2026-11-19): no other copy of the
        haplotype in any assembly (`_data/contig18-haplotype.txt`); reads
        anchored just right of the locus (`_R/contig18-flank.R` →
        `_data/contig18-flank.txt`) show B differs from the assembly by
        small indels and substitutions in ~40 bp of AT runs (the 9 "SNPs"
        are how mapping represents it), and B's raw read frequency is
        0.62-1.00 in pools where mapping gives 0.55-0.74 and 0.24-0.40
        where mapping gives 0.04-0.06 (9-57 reads per pool). The
        difference between pools is real but mapping exaggerates it.
        All 17 pools (`_R/contig18-raw-assoc.R` →
        `_data/contig18-raw-assoc.txt`): raw B frequency is above the
        mapped one in every pool; across 16 pools vs. hm_logN_6, r 0.67
        raw vs. 0.78 mapped, slope 0.055 vs. 0.067. BayPass standard
        covariate model (Ω fixed, 3 seeds): importance-sampling BF 9.1 dB
        raw, 9.6 dB raw frequencies at mapped depths, 20.5 dB mapped;
        effect 0.024-0.025 vs. 0.027. Mapping inflated the evidence by
        ~11 dB (~13x in BF) and the effect by ~10-15%; the association
        itself remains (99% of background SNPs are below 1.9 dB).
        What it is (`_R/contig18-indel.R` → `_data/contig18-indel.txt`):
        in the last intron (405 bp, between exons 6 and 7 of 7) of g4149
        (LRR protein; toll-like receptor 13 / chondroadherin hits),
        36-118 bp before exon 7, no annotated repeat, 95% AT. From 276 B reads, B is a divergent haplotype:
        85% identical to A over 125 bp (15 substitutions, ~5 bp of
        insertions; 130 bp in B), possibly extending beyond the reads'
        reach. Too divergent for a recent neutral variant at this
        population's diversity (~0.9%); could be a fast-mutating AT-rich
        stretch, long-term balancing selection, or introgression; not
        distinguishable here. The nanopore individual carries A and B
        (heterozygous at the locus's SNPs with the B alleles;
        `_R/contig18-ont.R` → `_data/contig18-ont.txt`): its
        heterozygous-call density is 157 per kb in the locus span vs.
        14 per kb in exons 6 and 7, 19 in the rest of the intron, and 7.2
        genome-wide. The extreme divergence is local (~80 bp) within a
        gene region about twice as variable as the genome. B in the 18
        spatial pools of 2019 (`_R/contig18-flank.R space` →
        `_data/contig18-flank-space.txt`): present in every one, at raw
        read frequency 0.30-0.76 (most 0.40-0.62), in Mývatn and in
        distant lakes alike (e.g., Tjörnin 0.76, Pernuvatn 0.70); B reads
        are within a median 1 edit of the same B sequence everywhere, so B
        is one allele, not repeated new mutations. Fits an old,
        widespread polymorphism at intermediate frequency. Diversity
        around it (`_R/contig18-diversity.R` →
        `_data/contig18-diversity.txt`, 17 SN pools, npstat 10-kb
        windows): the locus window's π is at the 81st percentile and
        Tajima's D at the 66th (median 0.70 vs. 0.55 genome-wide);
        neighbours range widely (5th-86th). No clear balancing-selection
        signature at this scale (10-kb windows dilute an ~80-bp signal,
        and mapping undercounts B). Same in the 18 spatial pools of 2019
        (npstat copied 2026-11-20): π at the 79th percentile, D at the
        61st.
        Fine scale (`_R/contig18-finescale.R` →
        `_data/contig18-finescale.txt`, `_plots/contig18-finescale.pdf`;
        1-kb windows, CONTIG18:323-423 kb; spatial pools' SNAPE archives
        copied to LAN_4TB_SSD 2026-11-21, MD5s match): the locus window
        ranks 9th of 95 for θ_π in both SN and spatial pools; θ_π rises
        toward it over ~3 kb on the left, is below the median for 1-3 kb
        on the right, and peaks again 4 kb away (377 kb, 2nd and 4th of
        95, highest Tajima-like ratio). Higher windows lie 17-45 kb away.
        Same pattern in both pool sets; weak, asymmetric, not a clear
        balancing-selection signature.
- [x] **Install `seqinr` (CRAN) and `clusterProfiler` (Bioconductor) for
      R 4.6.** Installed 2026-11-07 (seqinr 4.2.44, clusterProfiler
      4.20.3, org.Dm.eg.db 3.22.0; `enrichplot` needed a second pass
      because `GO.db` installed after it). The BLAST and enrichment
      sections now run on the 2025 candidates, but don't reproduce the
      2025 comments: 17 UniProt hits pass the filter (comment: 8) and 2 GO
      biological-process terms (comment: 35). Not yet explained; possibly
      a changed `Tgraci-funct-Dmel.csv` or annotation updates.

- [ ] **Ω depends on the SNPs' read depth** (`_R/baypass-omega-differences.R`,
      2026-11-05). mp050 and mp100 Ωs differ because SNPs with missing pools
      differ in divergence structure, not because of missing data itself;
      part of that is depth: in complete SNPs too, pairwise divergence is
      ~20% lower at sites with depth > 1.2x the pool median and ~26% higher
      below 0.8x. High-depth sites may be duplicated regions collapsed in
      the assembly (max-depth mask is each pool's 95th percentile).
      Reweighting mp100 SNPs to the depth distribution of mp050 SNPs makes
      their divergence match mp050's (D 0.030 → 0.010, subsample noise
      0.008-0.010), so depth composition accounts for the mp050 vs. mp100
      difference. Open: whether depth changes candidates; the three
      missing-data settings serve as the sensitivity check (a stricter
      depth filter was declined by the owner, 2026-11-05).

- [x] **Time-series pools from site SN only** (owner, 2026-11-10;
      carried over from the 2025 `sample-qc.R` filter, now decided). The
      14 other Mývatn time-series pools (9 KS, 5 H; 1977–2015) are left
      out of BayPass because:
      - the covariate is the SN trap count (`tany-abundances.csv`), and no
        data show KS or H abundance tracking SN;
      - site is tied to year (H only 2005–2011, KS the only pre-1992
        pool), so site differences could line up with abundance, and Ω
        can't separate the two;
      - at most 5 have median coverage ≥ 30 (2025 mapping,
        `_data/bed-summs.rds`): H-1-11 167, H-1-06 103, KS-2-09-B 77,
        KS-1-77 55, KS-1-11 45; the rest 0–17.
      Only KS-1-13 is from the same generation as an SN pool that passed
      QC (SN-1-13, same day; KS-1-13 median coverage 12). Using KS and H
      pools outside BayPass (e.g., frequencies at candidate SNPs around
      the 2005 and 2011 crashes) stays open.

- [ ] **Trajectory model of covariate-driven selection (Stan)**
      (owner's idea, 2026-12-11; `_R/timeseries-design.md`, owner's
      answers folded in). Logit frequency follows the cumulative sum of
      the covariate (constant s), with a per-SNP trend term, Ne tracking
      trap abundance (constant Ne as sensitivity;
      `_data/ne-model-check.txt`), and per-pool excess noise. Container
      v2.8.0 built 2026-12-11 (build job 12819880 exit 0, including the
      `stan-env` test model). Decided 2026-12-11 (design section 7):
      stage 2 Bayesian, no BayPass Ω, two-step mixture on s (`ashr`),
      stage 1 fits a_k and b_k, simulations with the 22 pools only (40
      settings), null and depth choices, stage-1 SNPs >= 10 kb apart,
      5 replicates, and mixed datasets (π0 = 1 and 0.99, s from the
      grid, fitted on ~9,000 and scored on a larger set); all in
      section 7. Design settled 2026-12-11.
      Code started 2026-12-13 (owner): `_bash/bin/tsim-functions.R`
      (forward simulator with binomial drift, pool and read sampling;
      Stan data), `_bash/bin/tsim-stage{1,2}.stan` (non-centered: the
      first stage-2 version, with CmdStan's default inits on (-2, 2),
      left some chains stuck, R-hat 1.54), pool list
      `_bash/samples/trajectory-pools.txt` (21 pools).
      Prior predictive check (`_R/timeseries-prior-check.R` →
      `_data/timeseries-prior-check.txt`): with b_sd 0.026 (owner,
      2026-12-13), 2.3% / 1.9% of pool frequencies below 0.01 / above
      0.99, median change over the series 0.35.
      Local pilots (`_bash/tests/tsim-recovery-test.R`, drift B at 1x):
      `_data/tsim-recovery-test.txt` (current code; 100 stage-1 SNPs,
      100 per s in stage 2; rerun with the final code 2026-12-13):
      stage 1 no divergences, max R-hat 1.012; stage 2 no divergences,
      max R-hat 1.02, bias 0.0003 / 0.0001 at s = 0 / 0.02, z SD 1.00
      at s = 0, 90% coverage 0.88 / 0.87, 1.0 s per fit (4 chains in
      series), so ~1.2 million fits ~ 340 CPU-h. `_data/tsim-recovery-test-k1000.txt` (1,000
      stage-1 SNPs; its stage 2 used the old parameterization and
      b_sd 0.05, ignore those rows): stage 1 13.6 min (4 parallel
      chains), e_j in the 90% interval for 20 of 21 pools, but the drift
      parameter c is barely identified (log-scale posterior SD 2.0 vs.
      prior 3.0; median 1/6 of the truth with the prior centered on
      it). Drift prior centered on the real-data estimates (owner,
      2026-12-13; design section 7).
      Non-SN e_j (owner, 2026-12-13: pairwise-divergence fit;
      `_R/timeseries-pool-excess.R` → `_data/timeseries-pool-excess.txt`):
      KS-1-77 0.130, KS-1-11 0.0108, H-1-06 0.0081, H-1-11 0.0019; the
      same fit's SN values match `_data/pool-excess.txt` (Spearman
      0.98, median ratio 1.02); drift fitted as 0 with the 21 pools.
      Inputs (`_R/timeseries-sim-inputs.R` → `tany_dir("tsim",
      "tsim-inputs.tar.gz")`, `_data/timeseries-sim-inputs.txt`; MD5
      edffa47c...). Cluster step `_bash/05-trajectory/` (48 stage-1 jobs,
      280 stage-2 jobs, 1,168,000 per-SNP fits; `../bin/tsim-job.R`),
      job lists from `_R/make-job-lists.R`, `check-step.sh` cases; both
      job scripts run locally at small scale (`TSIM_SCALE`). Stage 1 also
      non-centered with inits on (-0.5, 0.5): default inits started the
      drift parameter near 1 (vs. ~1e-4). Committed and pushed
      2026-12-13; inputs uploaded to `/staging/l/lnell/dna/tsim/` (MD5
      matches); one stage-1 test job (B,B,1,1,1) submitted as cluster
      12836661 from `logs/01-stage1/test-2026-12-13.{sub,txt}`; `ashr`
      2.2.63 installed locally. Test job passed 2026-12-13: Stan compiled
      in the container; 5.4 h on 4 cores, 3.2 GB memory, 5 GB disk; 0
      divergences, max R-hat 1.02; e_j in the 90% interval for 17 of 21
      pools (median estimate / truth 1.04); drift c estimated at 3.9e-6
      (90% interval 1.6e-7 to 3.1e-5) vs. true 1.22e-4, i.e. 30x low
      with the prior centered on the truth. Not a simulator error: the
      simulated drift covariance matches the model's
      (`_bash/tests/tsim-drift-check.R` → `_data/tsim-drift-check.txt`,
      ratio 0.99-1.01). Drift adds ~1e-4 of variance against e_j of
      0.002-0.13, so stage 1 can't place it; the study measures whether
      that matters for false positives. Output copied to
      `tany_dir("tsim", "stage1")`. Stage 1 in all: 48 jobs x ~5.5 h x
      4 cores ~ 1,050 CPU-h; stage 2 ~ 350 CPU-h. All 48 stage-1 jobs
      submitted 2026-12-14 as cluster 12840458 (owner). Summary script
      `_R/timeseries-sim-summary.R` written and run on small local
      stand-in outputs (`TSIM_DIR`; all sections run). Stage 1 finished
      2026-12-15: all 48 OK (5.0-10.0 h; R-hat <= 1.023 everywhere; 8
      fits with 1-3 divergences of 2,000 transitions, flagged by
      `check-step.sh`). Stage 2 submitted 2026-12-15 as cluster
      12850208 (280 jobs). Stage-1 outputs copied to
      `tany_dir("tsim", "stage1")` 2026-12-15. Stage-1 summary
      (`_data/timeseries-sim-summary.txt`, section 1; the script now runs
      on stage 1 alone): e_j recovered (median estimate / truth
      0.98-1.04) but 90% coverage only 0.71-0.86; the drift parameter is
      estimated at 2-5% of its prior center in every combination,
      whatever the truth (1x or 10x, A or B), and the truth is outside
      the 90% interval in all 24 correct-model fits. Likely reason: each
      SNP's free intercept and trend absorb most of a random walk's
      covariance, leaving little for theta; to be discussed with the
      owner. Stage 2 finished: all 280 jobs pass `check-step.sh`
      (2026-12-16; 2.5-6.5 h; 1,168,000 fits, none with R-hat > 1.05
      or divergences); copied to `tany_dir("tsim", "stage2")` (MD5s
      match). Summary (`_data/timeseries-sim-summary.txt`, `.csv`):
      false-positive rate at s = 0 is 0.0102-0.0119 at alpha 0.01 and
      0.0008-0.0016 at 0.001 under the wrong drift model, about the same
      as under the right one (0.0109-0.0120, 0.0010-0.0014); the 95%
      intervals exclude nominal in most settings (worst: true B, fitted
      A, 10x, 0.0016 at 0.001). Between replicates (each its own stage
      1) 0.0096-0.0134 at 0.01. Power is low: at alpha 0.01, 0.32-0.40
      for s = 0.02 and <= 0.09 for s <= 0.01 (0.13-0.16 and <= 0.024
      at 0.001). 90% coverage of s 0.83-0.90. Mixture: with 200 true
      non-null of 20,000 (pi0 0.99), no SNP at lfdr <= 0.05; with
      pi0 = 1, pi0 estimated 0.91-0.99 and lfdr in (0.5, 0.8] where all
      SNPs are null; null z SD 1.12-1.19 for minor-allele frequency
      <= 0.1 vs. one calibration factor of 1.03-1.05. Design section 5
      doesn't quantify "near nominal": the owner decides whether this
      passes. Frequency-bin check (owner, 2026-12-16;
      `_R/timeseries-sim-freqbin.R` → `_data/timeseries-sim-freqbin.txt`):
      with the current cutoffs the excess depends on frequency (pooled
      false-positive rate at 0.01: 0.025 for minor-allele frequency
      <= 0.1, 0.015 for 0.1-0.2, 0.011 for 0.2-0.3, 0.0085 for 0.3-0.5),
      but cutoffs per bin don't remove it overall (0.0107-0.0130 at
      0.01, 0.0008-0.0020 at 0.001), because within every bin z at
      s = 0 is more spread out than in the fitted-model null (SD by
      0.01-0.08 more, the gap larger at 10x drift). So the null made
      from the stage-1 estimates is too narrow, probably from the
      underestimated drift and e_j (coverage 0.71-0.86); untested.
      Number of pools with data isn't a driver. Bin cutoffs change power
      little (s = 0.02: 0.376 vs. 0.364 at 0.01).
      Mixture check (owner, 2026-12-16; `_R/timeseries-sim-ashr-check.R`
      → `_data/timeseries-sim-ashr-check.txt`; replicate 1, diagnostic):
      with the SDs of s scaled by the true s = 0 SD of z (not available
      on real data) in place of the null's, pi0 is estimated 0.986-1.000
      when it is 1 (null's SD: 0.910-0.988; unscaled: 0.64-0.81), so the
      mixture's bias comes from the null's width. But with 1% of SNPs
      selected (s spread over +/-0.0025-0.02), pi0 is then estimated
      0.996-1.000 and no SNP reaches lfdr <= 0.2: the mixture can't see
      that signal even when calibrated. Fixing the null would make it
      unbiased, not informative; that needs more power (more pools).
      - [ ] **Abundance from SN and KS combined** (owner, 2026-12-13, as
        in Einarsson et al. 2026; `_data/Einarsson_Myvatn_midge_time_series.xlsx`,
        Tagr, dataset 1977; HA (our H) not used, it misses years). The
        paper (Methods, p. 7) standardizes each trap's log counts by
        their mean and averages them; the file's `count.weighted` is
        0.195 KS + 0.805 SN on the count scale (weights proportional to
        1 / each trap's mean). Open before rebuilding the simulation
        inputs: the file is annual, the model per generation; and its SN
        counts differ from `_data/tany-abundances.csv` in 1997-2015.
        Affects C_g, Ne under drift model B, and the simulation inputs.
        **Reopened (owner, 2026-12-16):** per-generation counts per trap
        arrived from a collaborator (`_data/tany-abundances-bysite.csv`,
        better curated; its SN counts replace `tany-abundances.csv`'s).
        Owner's choice: SN + KS summed per generation, log(1 + N), not
        Einarsson's index (ln(count + c), c the smallest non-zero count,
        divided by the trap mean, traps averaged). `_R/abundance-snks.R`
        → `_data/tany-abundances-snks.csv`, `_data/abundance-snks-check.txt`:
        KS is a median 73% of the sum; at the 17 pools the new series
        correlates 0.94 (larval) and 0.93 (adult) with the SN-only one
        in use (Spearman 0.87, 0.94) and 0.99-1.00 with Einarsson's
        index. Crashes look shallower: 2004 a/b had 0-1 at SN but 49-56
        at KS; 2011 b-2012 a had 0 at KS. Cheap checks first (owner,
        2026-12-16): `ABUND=snks Rscript _R/ne-model-check.R` →
        `_data/ne-model-check-snks.txt`: B (Ne ∝ N + 1) fits worse than
        with SN alone (AIC 2.3 above the best vs. 0.3; A 1.8), the best
        B now has m = 100, and with both terms A no longer goes to 0;
        c rises from 1.22e-4 to 1.71e-3 (Ne at the smallest count, 2011
        b, ~2,000; at the median 4.7e6). Still weak evidence either
        way (excess-only model 4.6 AIC above the best). Plot:
        `ABUND=snks Rscript _R/plot-pool-abundance.R` →
        `_plots/pool-abundance-snks.pdf`. **Decided (owner, 2026-12-16):**
        rerun BayPass with SN + KS abundance on 21 pools (17 SN + H-1-11,
        H-1-06, KS-1-77, KS-1-11), the two single-generation abundance
        covariates only (larval t; adult t - 1, without KS-1-77), SNPs
        first, indels after all SNP runs; the January 2027 talk reports
        the 21-pool results (owner, 2026-12-30), not the SN-only ones. Prepared 2026-12-16 (tag
        `mp075n21`; `_bash/RERUN-CHECKLIST.md`, section N): 21-pool mode
        of `04-combine-syncs`, pool set `time21` in `00-baypass-inputs`
        (pool-name parsing for any site, tested locally on toy counts),
        job lists, covariate files (`_R/baypass-covariates-n21.R`). SNP
        runs (`_bash/RERUN-CHECKLIST.md`, section N): N1-N5 passed (Ω
        2026-12-19, FMD 0.26-0.29; 60 beta jobs 2026-12-22, outputs on
        LAN_4TB_SSD); N6 done 2026-12-22 (`_R/baypass-n21-summary.R` →
        `_data/baypass-n21-summary.txt`; median BFs only, no POD). The
        Dhc1 SNP stays at the ceiling with larval abundance (median
        59.96, 6 of 10 runs at it; 10 of 10 with 17 pools) and the
        CONTIG39:~3.62 Mb region stays top with adult abundance (58.45).
        Otherwise the tail reshuffles: per-SNP BF with 21 vs. 17 pools,
        same timing, Spearman 0.39 (larval) and 0.49 (adult); 167 and
        270 of the top 1,000 shared. Four added pools changing the tail
        this much fits most of it being noise. Indels (N7-N9) done
        2026-12-29 (`_R/baypass-n21-indel-summary.R` →
        `_data/baypass-n21-indel-summary.txt`; no null): of 179,187
        non-homopolymer indels, 71 (larval) and 33 (adult) have median BF
        >= 20 dB (17 pools: 50 of 173,464 and 17); for indels in both
        sets, Spearman 0.36-0.45 with the 17-pool BFs, 212-409 of the
        top 1,000 shared. Top larval indel CONTIG20:300,597 (ceiling in
        both) failed the 2026-12-16 raw-read check; the other top
        indels: item 1b. In the CONTIG39
        ~3.62 Mb haplotype, a 13-bp insertion (3,622,018; 24.6 dB, rank
        11; but see the raw-read check, item 1b: the insertion itself
        is common) and a 2-bp deletion (3,621,967; 23.3 dB, rank 17) are near
        the top for adult abundance and mark the edges of the diverged
        stretch found from read ends; the 6-bp insertion (3,623,023) is
        at 11.9 dB (rank 205). Other users of
        `tany-abundances.csv` not switched. Users of
        `tany-abundances.csv`: `baypass-covariates.R` (all BayPass
        covariate runs, SNPs and indels), `ne-model-check.R`,
        `timeseries-sim-inputs.R` and `_bash/bin/tsim-functions.R`,
        `abc-inputs.R`, `plot-pool-abundance.R`, `make-time-series-*.R`,
        `sexsel-covariates.R`, and older checks.

- [ ] **New archive samples, 2015–2026, and panmixia across Mývatn**
      (owner, 2026-12-10: considering extracting and Pool-seq sequencing
      archived trap samples from 2015–2026, with SN and other sites,
      especially H and KS, from the same generation). After meeting
      collaborators (2026-12-11): the series can be extended through
      2026, with samples for some but not all generations.
      `tany-from-archive.csv` ends in 2015. Counts from other sites:
      `_data/Einarsson_Myvatn_midge_time_series.xlsx` (untracked; see
      `CLAUDE.md`), on hold until site H is matched to their HA or HE.
      - Existing non-SN pools that would likely pass pool QC, predicted
        from coverage alone (every SN pool with median coverage >= 36
        passed, every one <= 24 failed; QC not run on them): H-1-11,
        H-1-06, KS-2-09-B, KS-1-77, KS-1-11. Borderline: H-2-06 (72%
        mitochondrial reads), KS-1-13, KS-1-15-B. The other six have
        coverage <= 3.
      - [ ] **QC of the 5 non-SN pools** (owner, 2026-12-11: those five
        only; private SNPs counted per pool among the 30 SN candidates
        plus that pool; the rule refitted to all 35 pools decides the 5
        new pools only, and SN pools keep their current decisions: owner,
        2026-12-11, after the simulation below; the refit's SN decisions
        are reported as `include_refit`, not used). SNAPE
        already ran on all non-SN pools (2026-10-31, on staging; only
        H-1-11 and KS-1-11 copied locally; copying the other three: later,
        owner). Written 2026-12-11: `03-pool-qc.sh extra` mode,
        `03-pool-qc-extra.sub`, `check-step.sh` case,
        `samples/time-pools-extra.txt`, `_R/pool-qc-extra.R`; local tests
        pass (`_data/pool-qc-extra-mode-test.txt`,
        `_data/pool-qc-extra-test.txt`). In the R test, giving the five
        pools exact copies of five SN pools' metrics made the refit drop
        3 SN pools (SN-1-13, SN-2-00, SN-2-97): adding pools can move the
        robust fit, so the refit may change the SN list. Simulated
        (`_R/pool-qc-add-sim.R` → `_data/pool-qc-add-sim.txt`, 2026-12-11;
        5 added pools drawn from the passing SN pools' mean and
        covariance, 20 replicates): the SN list changed in 5 of 20
        replicates (0-3 pools, always drops of SN-2-00, SN-1-13, or
        SN-2-97, never additions); with SD x 2, 1 of 20; the threshold
        fell from 1.69 to 1.28-1.46 (calibrated for more pools). Rule for
        the non-SN pools chosen from this before the real job (above).
        Ran 2026-12-11 as cluster 12824002 (4.5 h; `check-step.sh`
        PASS). Result 2026-12-12 (`_data/pool-qc-extra.txt`,
        `_data/pool-qc-extra.csv`, `_plots/pool-qc-time-extra.pdf`; run
        on the staging tars, MD5s checked, in a scratch copy because no
        drive was connected; scripts identical to the repo's): all 5
        pass (score / threshold 0.24-0.80; threshold 1.36, 1 robust PC),
        and the refit's SN decisions equal the current list. KS-2-09-B
        is the closest (0.80) and stands out on metrics: GC 0.399 (passing
        SN pools 0.264-0.326) and any-genome mapping rate 0.66 (not a rule
        metric; SN 0.893-0.993), so a third of its reads match no
        reference; check its Kraken report. Private SNPs: H-1-11 656,000
        (above the SN range, 135,000-441,000; it has the highest depth),
        KS-2-09-B 79,000 and KS-1-77 99,000 (below). `pool-qc-extra.tar`
        and the 3 missing SNAPE archives (H-1-06, KS-2-09-B, KS-1-77;
        MD5s match staging) copied to LAN_4TB_SSD 2026-12-12; lan_images4
        at the next sync.
        Contamination and pool-size checks (`_R/nonsn-pool-checks.R` →
        `_data/nonsn-pool-checks.txt`, 2026-12-12; 132,150 SNPs with depth
        >= 10 in all 22 pools, first 15 million positions):
        - KS-2-09-B: 18% of all reads bacterial (15% Bradyrhizobium, a
          common reagent contaminant; next highest pool 2.3%), and its
          allele frequencies are far from every SN pool: sampling-
          corrected divergence (Delta) from the SN pools 0.44 (median;
          SN pools 0.012-0.094), mixture-fit excess 0.43 (SN max 0.088),
          35% of SNPs > 0.25 from the SN mean (SN max 13%). Genome-wide,
          not from a subset of SNPs, and not explained by pool size (as
          400 haplotypes, Delta 0.45). Passed the QC rule, whose metrics
          don't measure this. **Excluded from all analyses (owner,
          2026-12-12).**
        - KS-1-77 (1977): Delta 0.14, mixture excess 0.13, above every
          SN pool in use (worst, SN-1-13 with 14 males: 0.094, 0.088);
          13.6% of SNPs > 0.25 from the SN mean (SN-1-13 13%). Noisy
          but no sign of another pool's DNA (largest mixture weight
          0.16, SN-1-08; SN-1-95 had 0.33).
        - H-1-11, H-1-06, KS-1-11: within the SN range on all checks.
        - Other trap taxa (mitochondrial index): none above the SN
          maximum by much (KS-2-09-B Matrof 9.9e-4 vs. 2.6e-4; H-1-06
          Eminor 3.2e-5 vs. 1.3e-5; both tiny).
        - Pool size: no pool's Delta is unusually low, so no sign of
          more haplotypes than recorded.
        Implication for the trajectory simulation (design section 7,
        item 7): non-SN e_j are drawn from the 17 SN values, but
        KS-1-77's would be larger (resolved 2026-12-13, below).
        - KS-1-77's noise vs. DNA degradation (owner's question,
          2026-12-12; `_R/nonsn-degradation-check.R` →
          `_data/nonsn-degradation-check.txt`): it has the fewest short
          fragments of all 22 pools (1.5% of sampled pairs with inserts
          < 150 bp; SN pools 2.0-11.9%), and among the SN pools
          divergence doesn't rise with the share of short fragments
          (Spearman rho -0.37, p 0.15). So not short fragments, though
          size selection in library prep may hide degradation.
          Within-pool spectrum (`_R/pool-spectrum-check.R` →
          `_data/pool-spectrum-check.txt`; depth 30-60, share of sites
          with 3-4 of 3 to 0.3 d second-allele reads): KS-1-77 0.284, the
          lowest of all pools (SN 0.287-0.382; simulated 10 haplotypes
          0.262, 20-80 0.345-0.356), so it lacks rare variants: a few
          individuals' DNA dominating, not read errors (which add rare
          variants; KS-2-09-B 0.597). Among the SN pools the share falls
          as divergence rises (Spearman rho -0.55, p 0.024) and doesn't
          track recorded pool size (rho 0.23), so the noisy SN pools
          (SN-1-07, SN-1-13, SN-1-10) show the same pattern. Cause of the
          uneven contributions (e.g., uneven degradation) not
          identifiable from these data. **KS-1-77 kept, with its own
          e_j; the simulation uses estimated e_j for the non-SN pools
          (owner, 2026-12-13; design section 7).**
      - [ ] **Divergence check in the pool-QC rule** (owner, 2026-12-12):
        the five QC metrics passed KS-2-09-B, so future pools (e.g., the
        2016-2026 archive samples) also get a check of divergence from
        the pools in use (Delta and mixture excess, as in
        `_R/nonsn-pool-checks.R`). Rule (cutoff) to be set before seeing
        the new pools' values.
      - Pairwise F_ST between sites in the same generation
        (`_R/myvatn-site-fst.R` → `_data/myvatn-site-fst.txt`; minor-allele
        frequency >= 0.05): MySN-19 vs. MyBR-19 0.0006; MySN-19 vs. other
        lakes 0.0009 (Sva) to 0.0031 (Vik); H-1-11 vs. KS-1-11 0.0066,
        within the range of SN generation 1 vs. 2 of the same year
        (0.0044–0.040), which can't be one generation of drift in a
        population this large, so it measures archived-pool noise.
      - MyKS-19-B's F_ST with MySN-19 and MyBR-19 is −0.030 as 7 males
        (14 haplotypes), matching a simulated 80-haplotype pool given to
        the estimator as 14; as 40 males it is 0.0004–0.0006. The pool
        behaves as if it holds many more than 7 males.
        `_R/myks-19-b-check.R` → `_data/myks-19-b-check.txt`
        (2026-12-11): its within-pool spectrum at depth 110-150 matches
        the 80-haplotype pools (share of sites with 3-5 minor reads 0.392
        vs. 0.399-0.408 for MySN-19 and MyBR-19; Tjörnin, 20 haplotypes,
        0.208; simulated 14, 0.038). Not contamination by one other
        sequenced pool (mixture weights spread, largest 0.10 on MyBR-19;
        SN-1-95 had 0.33 on SN-2-07); as 80 haplotypes its fit and its
        divergence from every pool match MySN-19's and MyBR-19's. So: a
        Mývatn pool of many males, not 7. Cause unknown: the records say
        only the 7-male re-extraction was sequenced ("last only"), but it
        sits in the same plate well (E11) as the failed 40-male MyKS-19
        extraction (5.5 ng). Yield per male (217 ng) is at the high end
        of the 2019 pools (33-221). Open: ask the owner; if confirmed,
        its pool size (7 males in `full-sample-info.csv`) is wrong for
        SNAPE, npstat, and anything that uses it.

- [ ] **Pool inclusion** (decided 2026-10-10: QC-metric protocol instead of a
      median-coverage cutoff; implemented, not yet run).
      - Metrics: missing-data rate after masking, private SNPs, duplication
        rate, GC content, mapping rate (not pN/pS: annotation too poor).
        Computed by `_bash/02-allele-freqs/03-pool-qc`; rule applied in
        `_R/pool-qc.R` before any allele-frequency results exist.
      - Rule: outlier in a robust PCA of the metrics (decided 2026-10-10).
        Implemented as ROBPCA (`rrcov::PcaHubert`; `rrcov` 1.7.7 installed
        2026-10-10) with the outlier-score threshold calibrated by
        parametric bootstrap for a 2.5% per-pool false-positive rate.
        Uncalibrated versions, including ROBPCA's own cutoffs, excluded
        2.6–7 clean pools per set in simulations (`_R/pool-qc-rule-sim.R`
        → `_data/pool-qc-rule-sim*.csv`). The mapping-rate metric is
        `target_rate` (reads assigned to T. gracilentus under competitive
        mapping). Calibrated rule in simulation (200 reps;
        `_data/pool-qc-rule-sim-calibrated.csv`): false-positive rate 2.4%
        per pool; gross outliers (6 SD on 2 metrics) caught 94% (18 pools)
        and 99% (30 pools); a moderate outlier (4 SD on 1 metric) caught
        30% and 61%.
      - [x] **First run failed on the time set (2026-11-02).** It kept
        27 of 30 time pools, including SN-2-09 and SN-2-13-B (every site
        masked). Cause (`_R/pool-qc-diagnose.R` →
        `_data/pool-qc-diagnose.txt`): 13 of 30 time pools (43%) are > 5
        robust SDs out on `prop_missing`, more than the ~25% outliers
        ROBPCA's default `alpha = 0.75` tolerates, so its single PC was
        the degradation axis. Revised (owner, 2026-11-02): exclude time
        pools with `prop_missing` > 0.5 first, then ROBPCA with
        `alpha = 0.5`, recalibrated. Spatial pools get no QC (processed
        right after collection, not stored with other species), so all
        18 are included, Tjornin too (it was a weak outlier). Result
        (`_data/pool-qc-run.txt`): 17 time pools, the same 17 as the
        2025 coverage-30 set; 9 excluded by the limit, 4 by the PCA
        (SN-1-01, SN-1-95, SN-2-96, SN-2-98). The 17 are the same with
        limits of 2 x median (0.35) or median + 0.25 (0.42), and with
        `alpha = 0.75` after the limit (`_data/pool-qc-sensitivity.csv`).
        SN-1-95 (24% masked vs. ~17% typical; other metrics unremarkable)
        scores 10 x the threshold because `prop_missing` varies so little
        among good pools that a 7-point difference is many robust SDs.
        Simulation of the calibrated rule (`_R/pool-qc-rule-sim-alpha.R`
        → `_data/pool-qc-rule-sim-alpha.csv`; 200 reps): false-positive
        rate per pool 3.2% (n = 21) and 2.4% (n = 30) at `alpha = 0.5`,
        vs. 2.2% and 2.9% at 0.75. With 30% of pools as gross outliers,
        `alpha = 0.5` catches 62% (n = 21) and 82% (n = 30) of them, 0.75
        only 13% and 3%. The cost is power against a single moderate
        outlier (4 SD on 1 metric): 18% vs. 39% at n = 21.
      - [ ] Later: analyses of the spatial pools with and without Tjornin
        (owner, 2026-11-02; time series first). `04-combine-syncs` makes
        `time`, `space`, and `all` sets; a set without Tjornin needs its
        own combine (sites polymorphic only in Tjornin would otherwise
        stay), e.g., extra `space` and `all` sets in the same script.
      - [x] **SN-1-95** (decided 2026-11-02: included by the owner's
        override, `OVERRIDE_INCLUDE` in `_R/pool-qc.R`; the rule's
        17-pool list, `include_rule`, is reported as a sensitivity
        analysis). The rule excluded it only for
        `prop_missing` (0.237 vs. 0.163-0.175 in the other kept pools;
        its other metrics are within the kept pools' range). Making
        the PCA leave missing data to the 0.5 limit (drop `prop_missing`
        from the PCA) would also bring back SN-1-01 (49% masked), SN-2-96,
        and SN-2-98 (47% and 34% masked, 9% and 20% of reads on
        T. gracilentus, duplication 0.77 and 0.70): 21 pools
        (`_data/pool-qc-sensitivity.csv`).
      - [ ] Sensitivity analyses to run later on the time series: the
        rule's 17 pools (without SN-1-95; same as the coverage-30 set).
      - Report the 2025 set (median coverage ≥ 30; `*-pools-cov30.txt`)
        as a sensitivity analysis.
      - Missing data per pool allowed in BayPass (masked pools → 0 counts;
        `00-baypass-inputs.sh`); `MIN_PROP_POOLS` = minimum proportion of
        pools with data at a SNP. Literature search (2026-10-13): no standard
        value for pooled/population-level data; practice ranges from no
        missing data (e.g., Machado et al. 2021 required polymorphism in
        every population) to call-rate thresholds like ≥ 90% per
        population (kelp temporal study) and 0.6–0.8 in individual-level
        RAD/GEA work. Ahrens et al. (F-word paper) found GEA results are
        sensitive to small changes in missing-data filters; stricter
        filters cut power. Missingness here tracks coverage, so it isn't
        random with respect to abundance. Decided 2026-10-13: grid of 0.5,
        0.75, 1.0 (tags `mp050`, `mp075`, `mp100`), all reported, 0.75 main;
        implemented in `_bash/03-select-time/` (since 2026-11-04 on 3
        thinned subsamples per setting, each with its own Ω: 9 Ω jobs,
        270 covariate jobs: β = 0, 3 covariates; a full-set Ω run took
        ~71 h for `mp050`).
      - Background (`_R/coverage-cutoff-check.R` → `_data/coverage-cutoff-check.csv`):
        5 pools failed outright (median 0–4), including 1988a (N = 76),
        2009b, and 2013b; 1982a, 1988a, 1991b, and 2013b have GC 46–63%
        vs. 32.5% for the assembly. 8 pools have median 6–24, including
        1998b (N = 450). Conventions: DEST 1.0 (Kapun et al. 2021) kept
        pools down to 10x and excluded > 7% missing data; DEST 2.0 (Nunez et
        al. 2025) used a PCA of QC metrics; Schlötterer et al. 2014
        recommend ≥ 50x for SNP-level tests as a design target.
- [ ] GO enrichment uses the default universe (all annotated *D.
      melanogaster* proteins) with 8 input genes; unusable until the
      universe is genes near tested SNPs with a Dmel ortholog. Count linked
      candidates as one locus first (CONTIG43 308275/308276 are 4 bp apart;
      CONTIG23 36355/36363 ~1 kb).
- [ ] No upper-coverage SNP filter (paralogs/collapsed repeats can cause
      frequency swings); `popsync2pooldata` uses default coverage settings.
- [ ] Check `n_eff` formula in `make-time-series-data.R` against Feder et al.
      2012 (one reviewer questioned the denominator).
- [ ] Time-series analysis for balancing selection — after 1–6.
      Design note (owner, 2026-12-17; draft for review):
      `_R/balsel-design.md`: are the top `logN_larval1` SNPs (1,000 by
      median BF) in regions of higher θ_π (1-kb windows centred on each
      SNP, ± 500 bp, owner, 2026-12-17; from SNAPE counts, 2019 spatial
      pools primary) than SNPs matched on frequency, depth, and missing
      data? Bergland et al. 2014 as the model; one primary test at
      p <= 0.05; Tajima-type ratio and npstat 10-kb windows secondary.
      Approved and run 2026-12-17 (spatial pools primary, owner):
      `_R/balsel-diversity.R` (θ in 1-kb windows around 1,019,795 SNPs,
      35 pools; checked against an independent calculation at 8 CONTIG18
      SNPs) → `_data/balsel-diversity.txt`; `_R/balsel-test.R` →
      `_data/balsel-test.{txt,csv}`. **Not supported.** Primary (727
      lead SNPs): θ_π 0.00694 vs. 0.00726 in matched controls, p = 0.93
      one-sided; the leads' windows are *less* diverse in every
      analysis (SN pools, top 5,000, artifact exclusion, logN_adult1,
      cohort, mp050, mp100; θ_π 4-9% lower, p 0.93-1.00), and the
      secondary statistics agree. By the design this is reported as the
      opposite pattern, not support. Two readings it can't separate:
      recent sweeps or other linked selection lowering diversity, or a
      BayPass artifact: one genome-wide Ω understates drift where local
      Ne is low (low diversity), so such regions reach high BFs more
      often. Spatial and SN pools' window θ_π correlate 0.984, so the
      two pool sets aren't independent in practice.
      Follow-up (owner, 2026-12-17; descriptive): `_R/balsel-bf-gradient.R`
      → `_data/balsel-bf-gradient.txt`, all 943,757 SNPs, 5
      single-generation covariates. No graded relationship: the share
      of SNPs >= 20 dB is flat across θ_π deciles (except the most
      diverse decile for logN_larval1, 0.031% vs. ~0.06%); within
      frequency x depth strata, Spearman ρ(θ_π, BF) is -0.005 to -0.008
      for every covariate, negative in 60-71% of strata. So a very weak
      negative association, the same for temperature, δ13C, and cohort
      as for abundance: general (linked selection or the single-Ω
      artifact), not specific to abundance, and too weak to drive the
      high-BF tail.

## Housekeeping

- [ ] **Staging file quota (10,000 files; hit 2026-12-11).** The ABC
      `main`/`holdout` outputs are bundled into
      `dna/abc/sims/abc-main-holdout.tar` (7,897 files after). When the
      `older` run finishes and `abc-combine-split.sh` has joined its parts
      (moved to `sims/parts/`, ~2,470 files), bundle `parts/` the same way
      (tar on the transfer node's `/tmp`, check member MD5s, then delete).
      Next largest: `dna/baypass/beta/` (563 job archives).
- [ ] **Rebuild container v2.8.0** (stan-env) now that staging has file
      headroom (the 2026-12-11 attempt hit the file quota).

- [ ] **Organize the Box background folder**
      (`~/Library/CloudStorage/Box-Box/tany_time/`; owner, 2026-12-11:
      later). Sampling of mixed-species samples, T. gracilentus
      separation, DNA extraction yields, library manifest, and other
      records.

Done 2026-10-13: `sample-qc.R` report path; `make-time-series-plot.R` saves
to `_plots/`; BLAST files moved to `~/_data/_tany-time/blast/`;
`baypass-check-omegas.R` range comment (0.27–3.78); derived datasets
written unconditionally; repo `README.md` written.

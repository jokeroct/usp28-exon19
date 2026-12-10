# Analysis plan (draft, to be frozen before the main analysis runs)

Status: FROZEN, 10 Dec 2026 (git tag `plan-frozen`).
Any change after the freeze is listed at the end with its date and reason.

## What was already seen before this plan
- An earlier exploratory plot of exon 19 PSI from the Kaessmann app (Dec 2026),
  which suggested low inclusion in early fetal brain and high inclusion in adult brain
  and in heart at all ages.
- Read depth per organ and the sample list (step 2). No trends were computed for this plan.
- Median PSI per organ, pooled over all ages, for exon 19 and exon 19a (step 3 check):
  brain 0.43, cerebellum 0.55, heart 0.86, other organs 0.02-0.03.

## Question
How does inclusion of USP28 exon 19 (96 bp, 32 aa; hg38 chr11:113,806,489-113,806,584)
change across human organ development, and does brain change differently from other organs?

## Exon 19a (checked in step 3)
Valero et al. 2001 describe a neighbouring 62-aa exon "19a" (Ensembl, hg38
chr11:113,807,951-113,808,136). Our exon is Valero's "19b" [Likely]. 19a does not change
how our PSI is counted: every junction that skips our exon is counted as exclusion,
whichever exon it starts from. Our PSI means "19b-containing transcripts / all", with or
without 19a. 19a PSI (segment s16) is reported descriptively only.

## Novelty claim
Exon 19 PSI values for these samples already sit inside the Mazin et al. 2021 genome-wide
dataset (and VastDB). The claim is a first focused analysis of this exon across
development, not first data.

## Data
Mazin et al., Nat Genet 2021 (Kaessmann lab), human bulk RNA-seq: 297 samples, 7 organs
(brain, cerebellum, heart, kidney, liver, ovary, testis), 4 weeks post-conception to senior.
Per sample: inclusion and exclusion read counts for segment hum.12181.s13 (step 2).

## Measure
- Per-sample PSI = I / (I + 1.95 E), with I = inclusion reads and E = exclusion reads.
  This reproduces the app's PSI (step 2).
- 95% interval per sample: Jeffreys interval for the binomial proportion I/(I+E),
  mapped to the PSI scale with the same 1.95 correction.
- Samples with I + E < 10 are excluded from the main analysis (the app's own cut-off
  appears to be similar; checked in step 3 and reported).

## Developmental time
- Prenatal: weeks post-conception, as labelled (4-20 wpc).
- Postnatal stage labels (newborn ... senior) are converted to ages only if the original
  sample metadata (Cardoso-Moreira et al., Nature 2019, supplementary table) gives them.
  Otherwise stages are used in their order only.
- "Senior" and "senior" are treated as the same stage.

## Primary analyses (fixed now)
1. **Brain trajectory.** In brain, is PSI higher after birth than before birth?
   Beta-binomial regression of I out of (I + E) on prenatal/postnatal, with sample as the unit.
   Report the difference in PSI with a 95% CI and the p-value.
2. **Brain versus other organs.** Is the prenatal-to-postnatal change in brain larger than in
   the other organs? Same model with an organ x period interaction, brain as reference.
   Report each organ's interaction term.
3. **Prenatal level.** Is exon 19 PSI in prenatal brain lower than in prenatal heart?
   Same model, prenatal samples only.

Multiple testing: Holm correction across the tests in 2 (one per organ).
Significance level 0.05, but effect sizes with CIs are the main result.

## Secondary and descriptive analyses
- Trajectory plot: PSI (with 95% intervals) against developmental time for every organ.
- Within prenatal brain: Spearman correlation of PSI with weeks post-conception.
- Cerebellum shown separately from the rest of brain.

## Sensitivity checks
- Read cut-off of 20 instead of 10.
- The app's PSI instead of our recomputed PSI.
- Ordinary binomial GLM instead of beta-binomial.
- Excluding single samples with very high influence (Cook's distance > 4/n).

## What this study cannot show (stated in the paper)
- mRNA isoform levels, not protein levels or USP28 function.
- Bulk tissue: cannot separate dividing progenitors from neurons. Whether the switch
  follows cell-cycle exit or neuronal identity stays open.
- Association with age, not causation.
- One dataset; no independent replication in this study.
- Short reads cannot link 19a and 19b in the same molecule, so full-length isoforms
  (e.g. NM_020886.4 versus Ensembl USP28-217) are not resolved.

## Tools
Python 3.13: pandas, numpy, scipy, statsmodels (beta-binomial via a custom likelihood if
statsmodels lacks it), matplotlib. Versions recorded in `requirements.txt`.

## Changes after freeze
Clarifications made while coding and running step 4 (10 Dec 2026). They fill gaps the
plan left open; none changes which tests are run, the model, or the cut-offs:
- Test 2 needs prenatal and postnatal samples in an organ. Ovary has no postnatal samples
  in this dataset, so it is left out of test 2 (shown in the figure only). At the 20-read
  cut-off, liver also drops out.
- Test 3 uses all prenatal samples with organ as the only term; the reported contrast is
  heart versus brain.
- Jeffreys intervals use the usual edge rule: lower bound 0 when I = 0, upper bound 1 when
  I = I + E.
- The x-axis of the trajectory figure is stage order, not time to scale (postnatal ages
  were not taken from the 2019 metadata).
- Cook's distance comes from the binomial GLM, which ignores overdispersion, so it flags
  many samples (62 of 235). The rule was applied as written.

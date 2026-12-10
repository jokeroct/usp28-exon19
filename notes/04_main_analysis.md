# Step 4: the planned tests

**What it does.** Runs the frozen plan on the exon 19 counts from step 2. All numbers below
are in `results/04_tests.txt`; the figure is `figures/fig1_trajectories.png`.

**Key ideas to be able to explain**
- **PSI** (percent spliced in): the share of USP28 mRNAs that contain exon 19. Here it is
  I / (I + 1.95 E), the same formula as the Kaessmann app (our values match the app's to
  within 0.0001).
- **Why beta-binomial, not a t-test on PSI.** A sample with 12 reads tells us much less
  than one with 300. A binomial model weighs samples by their reads. Real samples vary
  more than a binomial expects (biology, not only counting noise), so the beta-binomial
  adds one "overdispersion" parameter. Without it, p-values come out far too small; the
  binomial GLM sensitivity check shows exactly that.
- **Logit coefficient** is on the log-odds scale. We convert it to a PSI difference with a
  95% CI (by drawing the fitted parameters many times) because PSI is easier to read.
- **Interaction (test 2)** asks whether an organ's before-to-after-birth change differs from
  brain's. A negative value means a smaller rise than brain.
- **Holm correction** adjusts the five test 2 p-values for multiple testing.
- **Jeffreys interval**: a standard 95% interval for a proportion that behaves well with few
  reads. The error bars in the figure.

**Code checks.** `scripts/bbreg.py` fits the beta-binomial; running it alone simulates data
with known values and checks that the fit recovers them.

**Results (235 of 297 samples have at least 10 reads)**
1. Brain: PSI rises from prenatal to postnatal by 0.42 (95% CI 0.27 to 0.54), p = 9e-8.
   Medians 0.22 before birth, 0.72 after.
2. The rise is smaller than brain's in heart (Holm p = 0.008) and kidney (Holm p = 0.02).
   Cerebellum rises like brain (interaction about 0). Liver and testis: no clear
   difference (Holm p 0.33 and 0.15; few postnatal samples). Ovary: no postnatal samples.
3. Before birth, heart PSI is 0.55 higher than brain (95% CI 0.47 to 0.61).
- Secondary: within fetal brain, PSI rises with age (Spearman rho 0.80, p = 1e-7, 30 samples).
  The figure shows a gradual rise from about 0.03 at 4 wpc through the fetal period, not a
  jump at birth.

**Sensitivity checks**
- 20-read cut-off: test 1 holds (0.29, CI 0.08 to 0.49) and test 3 holds. Test 2 loses
  significance after correction (heart Holm p = 0.23, kidney 0.24): with fewer samples the
  organ comparison is underpowered.
- App PSI: brain difference 0.44 (bootstrap CI 0.32 to 0.55). Same as test 1.
- Binomial GLM: same directions, much smaller p-values (expected; it ignores overdispersion).
- Dropping high-influence samples: same conclusions.

**What could go wrong / what not to claim**
- Prenatal vs postnatal is a crude split; the brain rise starts long before birth.
- Small groups: liver 3 and testis 6 postnatal samples.
- mRNA, not protein; bulk tissue, not cell types; association with age, not cause.

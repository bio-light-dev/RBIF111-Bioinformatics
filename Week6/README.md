# RBIF-111 Week 6 Homework

**Author:** Coddie Curry  
**Repository:** [github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week6](https://github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week6)  
**Files:** `HW6-Week-6.Rmd` (source), `HW6-Week-6.html` (knitted report), `GSE11882_Q7_ArrayData.rds` (cached result of the GEO download for Question 7; rebuilt automatically if missing)

Week 6 covers resampling methods and multiple-testing correction: permutation tests for significance, bootstrap confidence intervals (normal-approximation and percentile, stratified and non-stratified), and Bonferroni and Benjamini-Hochberg (FDR) correction when thousands of genes are tested at once. Questions 1–6 use the Bioconductor **ALL** dataset (128 acute lymphoblastic leukemia patients, 12,625 probes on the hgu95av2 array). Question 7 applies the same methods to **GSE11882** (173 human brain samples, GPL570 arrays, donor age as the continuous variable), the dataset used in Weeks 3 and 4.

## What was completed

| Question | Task | Key result |
| --- | --- | --- |
| 1 | BT collapsed to two levels (95 B, 33 T); one-way ANOVA of every gene on B/T subtype; p-value histogram; boxplot of the top gene | **4,387 of 12,625 probes (35%) have p < 0.05**, about 7× the 631 expected by chance; **3,014 at BH FDR < 0.05, 836 after Bonferroni**. Top gene **CD3D (38319_at), p = 1.03 × 10⁻⁶⁶**: about 30-fold higher in T-ALL (median log2 ≈ 9.6 vs 4.7), with no overlap between groups. ANOVA and the equal-variance t-test give identical p-values |
| 2 | B/T subtype vs sex, 2 × 2 contingency table (125 patients; 3 with missing sex excluded) | Female: 34/93 B-ALL (37%) vs 8/32 T-ALL (25%). All expected counts ≥ 5 (smallest 10.75). **Fisher's exact test p = 0.282**, OR = 1.72 (0.66–4.94); Yates chi-square χ² = 0.955, p = 0.329. No significant association |
| 3 | Mean age, B vs T (123 patients; 5 with missing age excluded): Welch t-test, permutation test (10,000 shuffles), stratified and non-stratified bootstrap CIs (10,000 resamples) | Mean age 33.25 (B) vs 29.88 (T), **difference 3.38 years**. Welch **p = 0.173**, CI [−1.51, 8.27]; **permutation p = 0.240**; bootstrap CIs [−1.43, 8.11] (non-stratified) and [−1.32, 8.14] (stratified). All include 0: no significant difference. The permutation p-value is higher because label shuffling assumes equal variances (like a pooled t-test), and the larger B group is also the more variable one |
| 4 | Genome-wide tests for sex (Welch t), B/T (Welch t) and age (linear model, ANOVA p); BH vs Bonferroni | **Sex:** 384 raw (fewer than the 631 expected by chance), **12 FDR, 11 Bonferroni**; top five all Y-linked (KDM5D, DDX3Y, RPS4Y1, UTY, USP9Y). **B/T:** 4,462 raw, **3,099 FDR, 814 Bonferroni**, many strong effects, where FDR keeps ~4× more genes. **Age:** 999 raw, **0 after either correction**; best gene STOM (40419_at, p = 4.2 × 10⁻⁶) just misses (BH = Bonferroni = 0.054) |
| 5 | Permutation test (1,000 shuffles of expression) for 40419_at (STOM), 445_at (NKX3-1) and 33925_at (NRGN), for the age slope and the explained sum of squares | Permutation p = **0.000999** (the minimum possible, 1/1001), **0.002** and **0.409**, vs ANOVA p = 4.2 × 10⁻⁶, 1.6 × 10⁻³ and 0.422 (R² = 0.161, 0.080, 0.005): strong, moderate and no association. Slope and Sum Sq give **identical** p-values, because Sum Sq = slope² × Σ(age − mean age)² and the ages never change under permutation |
| 6 | Bootstrap (1,000 resamples, `boot()`) CIs for the same three genes: normal-approximation vs percentile, and `confint()` for the slope | **Slope:** all three methods agree for every gene (symmetric bootstrap distributions). **Sum Sq:** agreement worsens as the association weakens. STOM: normal [2.72, 25.56] vs percentile [5.07, 28.75]. The normal interval goes below 0 (impossible) for NKX3-1 [−0.121, 0.765] and NRGN [−1.133, 0.991], while percentile intervals stay ≥ 0 ([0.050, 0.913] and [0.001, 1.958]). Percentile intervals are the right choice for a bounded, skewed statistic |
| 7a | GSE11882: normalization check, quantile normalization, `lm(age ~ expression)` per probe; raw, Bonferroni and FDR p-values added as columns; ranked −log10(p) plots | Top gene again **CX3CL1 (823_at), p ≈ 1.4 × 10⁻²⁰** (≈ 10⁻¹⁵ after Bonferroni); more than 2,000 probes survive Bonferroni. **Raw p < 0.05: 17,604; FDR: 13,962; Bonferroni: 2,147** of 44,134 probes. Corrections never change the order of genes, only shift −log10(p) down (by log10(44,134) ≈ 4.6 for Bonferroni; by log10(44,134 / rank) for BH) and create ties: 40,043 probes have Bonferroni p = 1, and FDR has 31,912 distinct values instead of 44,134 |
| 7b | Older (age ≥ median) vs younger donors: Mann-Whitney U per probe, ad-hoc fold change (treatment mean ÷ control mean), FDR and Bonferroni; compared with the `GEODataDownload()` limma results | 88 older vs 85 younger samples. Ad-hoc log2 fold change vs limma logFC: **r = 0.925**, same direction for 95.9% of genes. p-values: Spearman **0.920**, **83 of the top 100** shared, same FDR call for 85% of probes. limma: 27,861 raw / 25,718 FDR / 3,286 Bonferroni; Mann-Whitney: 26,129 / 22,322 / **3,828**. limma has more power for moderate effects; the rank test keeps more genes at the strictest threshold because outliers cannot inflate its variance |

## Data and setup notes

- **ALL data:** `library(ALL); data(ALL)`. The ALL and hgu95av2.db packages are installed once in the Console with `BiocManager::install(c("ALL", "hgu95av2.db"))`, not inside the Rmd.
- **Two-level subtype:** `substring(as.character(ALL$BT), 1, 1)` turns B, B1–B4 into "B" and T, T1–T4 into "T". The `bt` factor from Question 1 is reused in Questions 2–4.
- **Missing values:** each question drops only the patients missing the variable it uses: sex (3 patients) in Questions 2 and 4a, age (5 patients) in Questions 3–6.
- **One- vs two-sided resampling p-values:** the mean difference and slope use two-sided p-values (absolute values); Sum Sq uses one-sided, since it is never negative. All permutation p-values add 1 to the numerator and denominator.
- **Question 7 data:** reuses the Week 4 download (`../Week4/GEOcache`: `GSE11882_series_matrix.txt.gz` and `GPL570.soft.gz`). The setup chunk runs `GEODataDownload()` once and saves `GSE11882_Q7_ArrayData.rds`, so later knits skip the download. The Week 4 `.rds` could not be reused because it kept only the ID and SYMBOL columns, and Question 7b needs the function's `logFC`, `P.Value` and `adj.P.Val`.
- **Question 7 grouping:** `GEODataDownload()` needs a two-group string, so samples are coded 1 (age ≥ median, "treatment") and 0 (younger, "control"); its `logFC` therefore means older minus younger. Part 7a uses quantile-normalized data; part 7b uses the values as downloaded, matching what the download function analysed.
- **Chunk dependencies:** Question 1 creates `ex` and `bt`, used by Questions 2–4; Question 4 loads `hgu95av2.db`, used for gene symbols in Question 5; Questions 5 and 6 share `three.genes`. The Q7 setup chunk must run before Q7a and Q7b. Chunks must run in order.
- **Packages:** `ALL`, `hgu95av2.db`, `boot`, `GEOquery`, `limma`, `DESeq2`, `data.table`, `org.Hs.eg.db`, `curl`, `knitr`.
- **Run time:** each genome-wide loop over 12,625 ALL probes takes about 5 seconds; the GSE11882 loops over 44,134 probes take a few minutes.

## AI reflection

I used Claude to help write and debug the R code and to draft the interpretations. I ran every chunk myself, pasted the output and plots back, and checked the write-ups against my actual results.

**What I verified or corrected**

- **Missing package.** Question 1 first failed with "there is no package called 'ALL'", because the install line was commented out. I installed ALL and hgu95av2.db from the Console and confirmed the data loaded (12,625 × 128).
- **Plot errors.** The Question 1 boxplot + `stripchart(add = TRUE)` failed with "plot.new has not been called yet" when run line by line. Wrapping each multi-step plot in `{ }` fixed it, as in Week 4. I also fixed a legend overlapping a title (Q2), cut-off axis labels (Q3), and replaced a separate legend-only page with a legend strip under the Q6 histogram grid.
- **A draft claim that didn't hold.** The first Q3 write-up said the t-test and permutation p-values were "very close". My actual results were 0.173 vs 0.240, so the interpretation was rewritten to explain the difference: the permutation test assumes the groups are exchangeable, which behaves like a pooled-variance t-test.
- **Reading values off plots.** For Questions 2 and 4–7 I first sent only plots, so the drafts had approximate or blank values. I pulled the exact numbers from the knitted report and replaced them. Two drafted claims changed: the top sex genes are all Y-linked (no XIST), and Mann-Whitney keeps more genes than limma after Bonferroni, not fewer.
- **Reusing earlier work.** Question 7 points at the GSE11882 files already downloaded in Week 4 instead of downloading 127 MB again.

**What I understand differently now**

- A one-way ANOVA with two groups is the same test as an equal-variance t-test (F = t²).
- A p-value histogram shows whether a genome-wide test has real signal: a spike near 0 above a flat floor, versus a flat histogram.
- Permutation tests are not assumption-free: shuffling labels assumes the groups are exchangeable under H₀, including equal variances.
- Stratified bootstrap keeps the group sizes fixed, matching the study design; non-stratified bootstrap lets them vary and adds a little extra variability.
- With a fixed predictor, the slope and the explained sum of squares rank permuted datasets identically, so they give the same permutation p-value.
- Normal-approximation bootstrap intervals fail for bounded, skewed statistics like a sum of squares close to 0; percentile intervals follow the real distribution.
- Bonferroni controls the chance of any false positive; FDR controls the proportion of false positives among the hits. They agree when there are a few very strong effects (sex) and diverge when there are many real effects (B/T).
- Corrections shift p-values but never change the order of genes, so the ranking of a gene list is the same with or without correction.
- 1,000 permutations cannot show a p-value below about 0.001, so for very strong effects the parametric p-value is more informative.
- A gene that is clearly significant on its own (STOM, p = 4.2 × 10⁻⁶) can still fail genome-wide correction, so whether a gene was chosen in advance or found by searching all genes matters.

# RBIF-111 Week 7 Homework

**Author:** Coddie Curry  
**Repository:** [github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week7](https://github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week7)  
**Files:** `HW7-Week-7.Rmd` (source), `HW7-Week-7.html` (knitted report). Question 4 reads `../Week6/GSE11882_Q7_ArrayData.rds`, the GEO download cached in Week 6.

Week 7 covers predictive accuracy: cross-validation and the bootstrap for estimating prediction error, multiple linear regression, penalized regression (Ridge, Lasso, elastic net), partial correlation, and penalized logistic regression for classification. Questions 1–3 use the Bioconductor **ALL** dataset (days to remission for 96 patients with a known remission date, 12,625 probes on the hgu95av2 array). Question 4 applies the same methods to **GSE11882** (173 human brain samples from 57 donors, GPL570 arrays, donor age as the continuous variable), the dataset used in Weeks 3, 4 and 6.

## What was completed

| Question | Task | Key result |
| --- | --- | --- |
| 1a | `lm(D2R ~ 34852_g_at)`; Sum Sq and Mean Sq calculated by hand with `mean()` and `predict()` and checked against `anova()` | Manual values match `anova()` exactly: **model SS 5,996.9, residual SS 18,488.9, residual MS 196.7**, F = 30.49, p = 2.97 × 10⁻⁷. R² = 0.245; a typical prediction is off by about 14 days. Builds `d2r.34852` (96 patients) for parts b and c |
| 1b | 100 reruns each of 5-fold CV and bootstrap with 10, 100 and 1,000 resamples (template loop with `n.sim` and the `mse.boot` list) | Mean MSE about **205–208** for every method, above the in-sample 196.7. Run-to-run SD: **CV 5.4**; bootstrap **12.9 → 4.5 → 1.3** for 10 → 100 → 1,000 resamples (about 3-fold smaller per 10-fold more resamples) |
| 1c | 5-fold CV (100 reruns) with and without the patient with the lowest D2R (4 days) | CV MSE **205.0 → 184.7** (about 10% lower), Wilcoxon p < 2.2 × 10⁻¹⁶. The point has high leverage (4.5× average) and Cook's distance 0.44; removing it flattens the slope (−21.9 → −18.3). Most of the drop is the point's own error (about 43 days off); it changes the other patients' error by only about 2 |
| 2a | Best gene reselected with limma (`lmFit`/`eBayes`/`topTable`) in every CV fold and in every bootstrap sample (n = 100), 100 reruns each (assignment template) | Honest MSE rises from 205 to **264.6 (CV)** and from 207 to **297.7 (bootstrap)**, both worse than predicting the mean D2R (**257.7**): selection bias. CV picked 34 different genes and the bootstrap 700; the full-data winner 34852_g_at (AURKA) was picked in only 30% of CV folds |
| 2b | Same loops with the top two genes, `lm(D2R ~ G1 + G2)` | Two genes beat one (**CV 256.1 vs 264.6**, bootstrap 292.8 vs 297.7; Wilcoxon p = 0.004 and 0.0002) but only match predicting the mean. On the full data the second gene helps (F = 12.2, p = 0.0007). 103 different pairs in CV, 3,917 in the bootstrap |
| 3a | Top 30 genes ranked by limma on the training set only; Ridge, elastic net and Lasso with `cv.glmnet()`; compared with two-gene OLS; 50 random 80/20 splits | Single split (seed 42): test r = **0.03 (Ridge), 0.10 (EN), 0.10 (Lasso), −0.08 (OLS)**, with **30, 12, 11 and 2** nonzero genes. Over 50 splits the mean test r is 0.26–0.30 for all four, with heavy overlap, so no penalty clearly beats two-gene OLS |
| 3b | 34852_g_at and 35296_at with a simulated age confounder; raw vs partial correlation (residual method, checked against the age-adjusted regression) | Raw r = **0.973** (p = 1.5 × 10⁻⁶¹); partial r controlling for age = **0.452** (p = 4.3 × 10⁻⁶), almost exactly the original genes' r = 0.445. Age explains most, but not all, of the apparent association |
| 4a | Written discussion of cross-validation, with a diagram of a 5-fold partition | How to partition (shuffle, k folds, each tested once, repeat) and the main pitfalls: information leakage, run-to-run variability, small or unbalanced folds, smaller training sets, outliers, and related samples |
| 4b | GSE11882: log2 + quantile normalization; best gene for age reselected with limma in 5-fold CV and bootstrap, n = 50, folds and resamples grouped by donor | Top 5 (CV): **RHOQ 30.0%, MS4A6A 16.4%, FKBP5 14.8%, ITGB4 (two probes) 9.2% and 8.4%**; the bootstrap agrees on the top three. CV MSE **543.9** vs 635.6 for predicting the mean age (about 14% lower; typical error about 23 years) |
| 4c | Same with 250 simulations; effect of the least typical array (GSM300287) and of skipping normalization | 250 vs 50: same top 5 genes, same CV MSE (**544.2 vs 543.9**). Removing the outlier array: 542.6 (little effect). **Without normalization:** MSE 550.9 ± 52.4 and different genes win (FKBP5, C4A; RHOQ falls from about 30% to 9%) |
| 4d | Sex (82 female, 91 male) as the binary variable; elastic-net logistic regression with `cv.glmnet(family = "binomial", type.measure = "auc")`, donor-grouped folds; ROC from out-of-fold predictions; Youden threshold | **CV AUC = 0.977**; Youden threshold P(male) > 0.88 (sensitivity 0.956, specificity 0.963); 94 genes kept, led by Y-linked genes and XIST/TSIX. 7 of 8 misclassified samples have sex-gene expression that contradicts their recorded sex (likely GEO labeling errors). None of the 4b age genes were selected (RHOQ ranks 31,283th for sex) |

## Data and setup notes

- **ALL data:** `library(ALL); data(ALL)`. ALL and hgu95av2.db are installed once in the Console with `BiocManager::install(c("ALL", "hgu95av2.db"))`, not inside the Rmd.
- **Days to remission:** `date.cr` minus `diagnosis` from `pData(ALL)`. The 32 patients without a remission date are dropped once in Question 1a, so `d2r.34852` and every later part use the same 96 patients in the same order (checked with `stopifnot()` in Question 2a).
- **Gene selection:** Questions 2a, 2b, 3a and 4b–c rank genes with limma (`lmFit()` with a design matrix of an intercept plus the outcome, then `topTable(eBayes(...))`), always on the training samples only, so test samples never help choose the genes.
- **Question 4 data:** reuses `../Week6/GSE11882_Q7_ArrayData.rds` from Week 6 instead of downloading again. The stored values are on the raw scale, so they are log2-transformed and quantile-normalized (`normalizeBetweenArrays()`) before use.
- **Donor grouping (Question 4):** most donors gave 4 samples (one per brain region), so CV folds and bootstrap resamples are made from whole donors. Otherwise the model would be tested on another region of a donor it was trained on.
- **`run.q4()`:** the Question 4b loops are wrapped in a function that takes the expression matrix, outcome and donor IDs as arguments, so Question 4c can rerun them with 250 simulations, without the outlier array, or without normalization.
- **Packages not installed:** the Notes use `ppcor` (partial correlation) and `pROC` (ROC curves). Question 3b calculates the partial correlation with residuals and runs `pcor.test()` only if `ppcor` is installed; Question 4d computes the ROC curve and Youden index directly.
- **Random seeds:** every resampling chunk sets its own seed, so a full knit reproduces the numbers in the write-ups. Running chunks one at a time in RStudio can give slightly different numbers, so the knitted report is the reference.
- **Chunk dependencies:** Question 1a creates `days2remiss` and `d2r.34852`; Question 1b creates `n.sim`, `n.xval`, `mse.xval` and `mse.boot`, used in 1c and 2a; Question 2a creates `exprs.tmp`, `d2r.tmp` and `design.matrix`, used in 2b; Question 4b creates `exprNorm`, `run.q4()` and `top5()`, used in 4c and 4d. Chunks must run in order.
- **Packages:** `ALL`, `hgu95av2.db`, `limma`, `glmnet`, `Biobase`, `knitr`, `rmarkdown` (optional: `ppcor`).
- **Run time:** a full knit takes about 17 minutes. Most of it is Questions 2a and 2b (about 10,500 limma fits each, about 10 minutes together) and Question 4c (about 4 minutes).

## AI reflection

I used Claude to help write and debug the R code and to draft the interpretations. I ran the chunks myself, sent the plots back, and checked the write-ups against my results.

**What I verified or corrected**

- **Following the assignment templates.** The first versions of Questions 1b and 2a gave correct results but did not follow the code structure in the instructions: 1b used helper functions with `replicate()`, and 2a picked genes with a correlation shortcut instead of limma. I asked for both to be rewritten to the templates (`n.sim` loop with the `mse.boot` list; `lmFit`/`eBayes`/`topTable` with `design.matrix`), and the write-ups were updated to the new numbers.
- **Plot errors.** The Question 1a figure failed with "plot.new has not been called yet" when run line by line in RStudio. Wrapping the whole figure in `{ }` fixed it, as in earlier weeks. I also fixed legends covering data points (Q2a, Q3a, Q4a) and box labels that R dropped because they overlapped (Q1c, Q4c).
- **A stale function in my session.** Question 4c failed with "unused arguments" because my R session still held the old version of `run.q4()` from before it was changed to accept new inputs. Rerunning the Question 4b chunk fixed it. A full knit doesn't have this problem.
- **Numbers that didn't match.** Some plots I produced by running chunks by hand differed slightly from the knitted results. The write-ups use the full-knit output.
- **An unexpected result worth checking.** The sex classifier in Question 4d had an AUC of 0.977 instead of about 1. Checking XIST and RPS4Y1 showed that 7 of the 8 misclassified samples have sex-gene expression that contradicts their recorded sex, so the problem is probably in the GEO labels, not the model.
- **Write-up style.** I asked for shorter, simpler interpretations, and for equations to be described in words (with the code variable that computes them) instead of written as formulas I hadn't derived.

**What I understand differently now**

- An error measured on the data used to fit a model is always too optimistic. Cross-validation and the bootstrap estimate error on unseen samples.
- One cross-validation run is itself random. Repeating it shows how much the estimate moves, and the bootstrap gets more stable as resamples are added.
- Any step that learns from the data, including choosing genes and normalizing, has to happen inside the training folds. Choosing the "best" gene on all patients made the error look like 205 when the honest estimate was about 265, worse than predicting the mean.
- With thousands of genes and few samples, the most significant gene changes from one subsample to the next, so a single "top gene" is not a stable result.
- Removing an outlier can lower the error mainly because that one hard-to-predict point is no longer scored, which is not the same as the model getting better.
- Ridge shrinks every coefficient but keeps them all; Lasso sets weak ones to exactly zero; elastic net does both and keeps correlated genes together.
- A raw correlation can be inflated by a shared confounder. A partial correlation removes the confounder's effect and shows what is left.
- Related samples, such as several brain regions from the same donor, must stay in the same fold, or the model is tested on near-copies of its training data.
- Normalization can change which genes look important, not just how well the model predicts.
- Genes that predict one outcome (age) can be useless for another (sex), so features have to be chosen separately for each question.

# RBIF-111 Week 8 Homework

**Author:** Coddie Curry  
**Repository:** [github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week8](https://github.com/bio-light-dev/RBIF111-Bioinformatics/tree/main/Week8)  
**Files:** `HW8-Week-8.Rmd` (source), `HW8-Week-8.html` (knitted report). Questions 1 and 2 read the course DuckDB/Parquet repository in `~/repoquet_quick_example`. Questions 3 and 4 download GEO series into `GEOcache/` (git-ignored; downloaded again automatically if missing).

Week 8 covers advanced statistical modeling: linear mixed-effects models and GEE for repeated measures, GAM covariate adjustment, causal inference for observational data (propensity-score matching and inverse probability weighting), multiple imputation, ROC analysis and optimal thresholds, random-effects meta-analysis, and nonlinear mixed-effects models. Every question uses real data. Question 1 uses **MIMIC-III demo** ICU creatinine. Question 2 uses the **UCI Diabetes 130-US Hospitals** table. Question 3 uses three independent **lung adenocarcinoma GEO series** (GSE19804, GSE31210, GSE19188; GPL570). Question 4 uses **GSE23515**, an ex vivo radiation dose-titration of blood from 24 donors.

## What was completed

| Question | Task | Key result |
| --- | --- | --- |
| 1a | Daily serum creatinine (log2) over ICU days 0–9 for the first ICU stay; `lmer()` with a random intercept vs a random intercept + slope per patient; day × in-hospital death | 62 patients, 288 patient-days. The random slope is needed (**LRT χ²(2) = 18.0, p = 0.0001**; AIC 363.2 vs 377.2). Survivors' creatinine falls **about 4% per day**; non-survivors' stays flat (+0.8%/day; day × died = 0.069, CI 0.010–0.129). ICC = **0.90**: most of the variation is between patients |
| 1b | Same question with `gee()`: exchangeable vs AR(1) working correlation, robust SEs; compared with the mixed model | Exchangeable GEE agrees with the mixed model (day −0.071, day × died 0.065; working correlation 0.79). AR(1) gives a smaller interaction (0.052, p = 0.12). The mixed model gives patient-specific effects, GEE gives population-average effects |
| 1c | `gam()` with random intercept and slope (`bs = "re"`), comparing no age adjustment, linear age and a smooth `s(age)` | The age smooth is essentially a straight line (edf 2.77, p = 0.26 with REML; edf 1.00 with ML) and AIC does not favor it (140.6 / 140.9 / 141.4). The day × died effect barely moves (**0.068 in all three**), so age does not confound the main result |
| 2a | Effect of HbA1c testing on 30-day readmission (first encounter per patient, 69,970 patients); naive regression vs propensity-score matching (`MatchIt`, 1:1 nearest, caliper 0.1) vs IPW (`WeightIt`, ATE); balance checked with `cobalt` | Naive **−0.71 percentage points** (p = 0.009); matching −0.65 (p = 0.065, 25,550 matched); IPW −0.49 (p = 0.12). Tested patients were younger with fewer prior admissions, so adjusting shrinks the apparent benefit toward zero |
| 2b | Medical specialty (48% missing) and race (2.7% missing) added as confounders; complete-case analysis vs multiple imputation (`mice`, polyreg, m = 5) pooled with Rubin's rules | Complete-case −0.72 pp (n = 35,393, p = 0.07); **MI −0.54 pp (p = 0.06)**. Missing specialty is not random (more ER admissions, slightly higher readmission), so MI keeps all patients and is the more trustworthy estimate |
| 3a | Three GEO datasets via `GEODataDownload()`; LASSO logistic classifier (`glmnet`) on the 2,000 most variable genes, 5-fold CV with folds grouped by patient; ROC with `pROC`; Youden threshold | Cross-validated **AUC 0.978 (Taiwan), 0.992 (Japan), 0.942 (Netherlands)**, with 8, 7 and 19 genes. CIs overlap. GSE31210 optimal threshold **0.81**: sensitivity 97.8%, specificity 100% (20/20 normals, 221/226 tumours) |
| 3b | AGER (alveolar type I marker, chosen in advance): Hedges' g per dataset (`escalc`), random-effects meta-analysis (`rma`, REML), forest plot; link to the part a classifiers | Pooled **g = −2.73 (CI −3.30 to −2.15), p < 0.0001**; I² = 73% (Q p = 0.025), but the prediction interval (−3.75 to −1.70) stays far below zero. AGER alone has AUC 0.95–0.97. LASSO skipped it only because it is highly correlated (r = 0.87–0.92) with genes it did pick |
| 4a | FDXR expression vs radiation dose (0, 0.1, 0.5, 2 Gy; 24 donors); Emax nonlinear mixed-effects model (`nlme`) with random Emax and ED50; population and BLUP estimates | Population **ED50 = 1.24 Gy** (1.06–1.46), Emax 47.9, baseline 1.16; FDXR rises about 26-fold by 2 Gy. Random ED50 supported (χ²(1) = 14.6, p = 0.0001). Donor Emax ranges from 23 to 89 |
| 4b | Same model with additive vs proportional (`varPower(fixed = 1)`) residual error, compared with AIC | **Proportional wins (AIC 328.9 vs 368.1, ΔAIC = 39).** Noise is about 17–21% of the signal at every dose, while the SD grows 25-fold. With proportional error, Emax = 41.6 and ED50 = 1.02 Gy, the donor SD of Emax halves (12.8 → 7.0), and donor variation in ED50 shrinks to about 0 |

## Data and setup notes

- **Course repository (Questions 1–2):** built with `repoquet` (`brendangongol/repoquet` on GitHub) using the "quick" profile in `~/repoquet_quick_example`. During the build, the UCI_HEALTH AGE schema compatibility decision was set to "Ignore" so the build could finish.
- **MIMIC-III demo tables (Question 1):** the quick profile lacks `LABEVENTS`, so Question 1a downloads any missing demo tables from PhysioNet (open-access demo, v1.4), checks their MD5 checksums, and registers them as DuckDB views named `MIMICIII_DEMO_<TABLE>`. One impossible creatinine value (138 mg/dL) is removed with a `<= 20` filter. That filter changes the result: with it, the random slope becomes clearly supported.
- **UCI diabetes table (Question 2):** column names are uppercase (lowercased in R), and missing values are stored as the text "NaN" or "?", converted to `NA` with `to.na()`. Discharges to hospice or death are excluded, because those patients cannot be readmitted.
- **DuckDB lock:** only one R session can open `Repository.duckdb` at a time. Question 2 reconnects only if `con` is missing or closed, and the end of Question 2b closes the connection (`DBI::dbDisconnect(con, shutdown = TRUE)`), so running the chunks in the console releases the lock before a Knit. If a run stopped partway, run that line in the Console (or restart R) before knitting.
- **GEO downloads (Questions 3–4):** series matrices are cached in `GEOcache/` and read locally. Newer GEOquery versions return a `SummarizedExperiment` by default, so a small `read_series()` helper requests an `ExpressionSet`. A temporary `getGEO()` wrapper (as in Week 3) adds the probe IDs that local files lack, and is removed after use.
- **Dataset scales (Question 3):** GSE31210 is on the MAS5 linear scale and is log2-transformed. GSE19188 is centred on each gene's median, and its squamous and large-cell tumours are left out. Because the scales differ, the meta-analysis uses the standardized mean difference.
- **Patient grouping (Question 3):** GSE19804 has paired tumour/normal samples from the same patients, so CV folds are built from patients, not samples. Otherwise the classifier would be tested on the partner of a sample it was trained on.
- **Question 4 data source:** MIMIC-III was checked first, but the demo has too few repeated drug levels per patient (6 admissions with ≥ 3 vancomycin levels), and doses are adjusted to the response. Expression is modeled on the linear scale (log2 values converted back, in thousands), so additive vs proportional error is a meaningful comparison.
- **Multi-command plots:** several base-R plots (`forest()` + `text()` + `title()`, or `par(mfrow = ...)` + several plots) are marked `# >>> RUN TOGETHER`. Highlight all the marked lines, or run the whole chunk with Cmd+Shift+Enter, when running by hand.
- **Chunk dependencies:** Question 1a creates `con` and `cr`, used in 1b and 1c. Question 2a creates `dm` and the propensity models, used in 2b. Question 3a creates `geo`, `clf`, `auc.tab` and `geo.sets`, used in 3b. Question 4a creates `rad`, `rad.g`, `emax.fn` and `nlme.fit`, used in 4b. Chunks must run in order.
- **Random seeds:** matching, imputation and cross-validation set their own seeds (2026), so a full knit reproduces the numbers in the write-ups.
- **Packages:** `repoquet`, `DBI`, `duckdb`, `lme4`, `gee`, `mgcv`, `ggplot2`, `MatchIt`, `WeightIt`, `cobalt`, `sandwich`, `lmtest`, `mice`, `GEOquery`, `Biobase`, `limma`, `org.Hs.eg.db`, `AnnotationDbi`, `data.table`, `glmnet`, `pROC`, `metafor`, `nlme`, `knitr`, `rmarkdown`.
- **Run time:** most of a full knit is the multiple imputation in Question 2b (about 3 minutes). The first knit also downloads about 240 MB of GEO files; later knits read them from `GEOcache/`.

## AI reflection

I used Claude to help write and debug the R code and to draft the interpretations. I ran the chunks myself in RStudio, sent the plots back, and checked the write-ups against my results.

**What I verified or corrected**

- **Setting up the environment.** The code first failed because `repoquet` and `lme4` were not installed, and then with "Configuration file not found" because the course repository had never been built on this computer. I had the packages installed and the repository built. Later, `limma` turned out to be missing too, which only showed up when Question 3 ran.
- **Running code by hand.** My console seemed to hang at a `+` prompt because I had run only the first line of a multi-line SQL string. I also got "object 'pred.grid' not found" because I had skipped the lines that create it. Running whole chunks fixed both. Because several plots need multiple lines run together, I asked for `RUN TOGETHER` notes in the code and a note at the top of the document.
- **A database lock.** DuckDB allows only one connection at a time, so my open RStudio session blocked other connections. I now disconnect before knitting.
- **Bad data changed a result.** One creatinine value of 138 mg/dL (physically impossible) was in the data. Removing it changed the mixed-model conclusion, so the filter is now part of the query.
- **Choosing data that fits the question.** For Question 4, the MIMIC drug data looked like the obvious choice, but checking showed too few repeated levels per patient. The GEO dose-titration series gave a much cleaner curve.
- **An error model that changed the story.** Under additive error, donors seemed to differ in ED50. With the better-fitting proportional error, that difference disappeared, so it came from the wrong noise model, not from biology.
- **Write-up style.** I asked for shorter, simpler explanations for every question, organized as data choice, what the code does, how it works, results and interpretation.

**What I understand differently now**

- Repeated measurements on the same patient are correlated. Mixed models handle this with patient-specific random effects, and GEE with a working correlation plus robust SEs. They answer slightly different questions: what happens within a patient vs on average across the population.
- A random slope lets each patient have their own trajectory. Ignoring it can make a group difference look more certain than it is.
- A GAM smooth checks whether a covariate needs a curve. If the edf is about 1, a straight line is enough.
- In observational data, the people who get a test differ from those who don't. Propensity-score matching and weighting compare similar patients, and here they shrank an apparently significant benefit toward zero.
- Dropping patients with missing data is only safe if the missingness is random. Multiple imputation keeps everyone and carries the uncertainty about the missing values into the final estimate.
- A cross-validated AUC must use folds grouped by patient when samples are paired. The 0.5 cut-off is not always best: with unbalanced groups, the Youden threshold can be quite different.
- A random-effects meta-analysis separates the average effect from real between-study differences (I²). High heterogeneity can be about how large an effect is, not whether it exists.
- LASSO choosing one gene over another does not mean the skipped gene is unimportant; it may just be correlated with a gene that was chosen.
- Nonlinear mixed models describe a curve, such as Emax, for every subject at once. BLUPs pull each subject's estimate toward the population, which helps when a subject has few points.
- Whether noise is constant (additive) or a fixed percentage of the signal (proportional) changes both the fit and the conclusions. Microarray noise is proportional, which is why expression data are usually log-transformed.

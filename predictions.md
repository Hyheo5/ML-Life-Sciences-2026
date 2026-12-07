# Prediction Log

This file records pre-experiment predictions and their reasoning **before** running each experiment or inspecting the corresponding data, followed by post-run comparisons explaining where and why expectations held or failed.

---

## P0 — Initial Predictions Before Opening Metadata

### P0.1 — Project A (`GSE149440`): Samples per woman and gestational age distribution across groups
- **Prediction (written before opening `projectA_train_metadata.csv`):**
  1. Across the 367 training samples from 78 pregnant women (`README.md`), the average contribution is $367 / 78 \approx 4.71$ blood draws per woman. I expect a tight unimodal distribution centered at **4 to 6 samples per woman** (scheduled longitudinal antenatal visits), with very few women having only 1–2 visits (dropouts or very early deliveries) or $>6$ visits.
  2. Normal (`Control`) pregnancies should span roughly **10 to 40 weeks** of gestational age (first-trimester booking visit through term). By contrast, complicated pregnancies—spontaneous preterm delivery (`sPTD`), preterm prelabour rupture of membranes (`PPROM`), and `Early_Preeclampsia`—deliver before 37 weeks (and early preeclampsia typically before 34 weeks), so their sample distributions will be **right-truncated** (missing late third-trimester visits $>34\text{--}37$ weeks) and have slightly fewer visits per woman on average.
- **Why:** Longitudinal pregnancy cohorts follow fixed clinical visit windows across trimesters, but once delivery occurs (spontaneously or via indicated preterm delivery in severe preeclampsia), antenatal maternal blood sampling stops. Consequently, gestational age and clinical group will not be independent in the training data: very high GA values ($>37$ weeks) can almost exclusively come from `Control` pregnancies.
- **Outcome (`A1.1–A1.2`, `Fig A1.1` & `Fig A1.2`):**
  - **Confirmed (GA right-truncation):** `Control` spans $9.4\text{--}40.3$ weeks (median $29.1$, with $24.1\%$ of samples $\ge 37.0$ weeks), whereas `Early_Preeclampsia` stops at $33.4$ weeks ($0\%$ $>34$ weeks), `sPTD` stops at $36.7$ weeks, and `PPROM` stops at $36.9$ weeks ($0\%$ of any complicated pregnancy reaches $\ge 37.0$ weeks).
  - **Refuted & Explained (Visits per woman):** While the overall median is $5.0$ (mean $4.71$, mode $6$), `Control` actually has the **fewest** visits per woman on average ($4.15$) compared with `Early_Preeclampsia` ($5.67$), `PPROM` ($5.41$), and `sPTD` ($4.94$), alongside an unexpected secondary cluster of $10$ women with only $1\text{--}2$ visits (`Fig A1.1a`). Cross-tabulating against `batch` explains why: **`batch=32`** is a 16-woman `Control`-only sub-cohort sampled at only $1\text{--}3$ late visits (mean $2.0$ visits/woman, mean GA $32.25$ weeks), whereas longitudinal batches `1–10` sampled women $5\text{--}6$ times and monitored complicated pregnancies slightly more densely before preterm delivery.

### P0.2 — Project B (`GSE37250`): Cohort balance across `disease_state × hiv_status × country`
- **Prediction (written before opening `projectB_train_metadata.csv`):**
  1. Overall HIV status in the 429 training samples (~80% of 537 adults, where 274/537 = 51.0% are HIV-positive overall) will be nearly **50/50 balanced** between HIV-positive and HIV-negative patients, and active TB will represent roughly **30%–40%** of samples (one of three clinical groups alongside latent TB infection and other symptomatic diseases).
  2. However, the 12-cell cross-tabulation (`3 disease states × 2 HIV statuses × 2 countries`) will **not** be equally populated: recruitment between South Africa and Malawi likely differs in either HIV co-infection rates or control composition (latent TB vs. other diseases), leaving the smallest cells with roughly **15–25 patients** in training.
  3. Because of unequal cell proportions, a metadata-only classifier using only `hiv_status` and `country` (`B1.2`) will slightly beat random guessing ($\text{ROC AUC} \approx 0.53\text{--}0.60$), setting a non-trivial confounding floor above $0.50$.
- **Why:** Multi-site clinical case-control studies match major margins roughly by design, but hospital recruitment of "other diseases mimicking TB" vs. community/clinic recruitment of asymptomatic latent TB rarely balances identically across two countries with different background HIV epidemiology.
- **Outcome (`B1.1–B1.2`, `Fig B1.1`):**
  - **Confirmed:** Training margins are $51.0\%$ HIV-positive ($219/429$) and $36.6\%$ active TB ($157/429$, vs. $133$ LTBI and $139$ other diseases). Across the 12 cells, all four non-TB control subgroups in Malawi are the smallest—`other disease × HIV+ × Malawi` ($n=24$), `other disease × HIV− × Malawi` ($n=27$), and `LTBI × HIV− × Malawi` ($n=28$)—compared with up to $n=49$ in `other disease × HIV+ × South Africa`.
  - Because Malawi consequently has higher active TB prevalence ($43.2\%$) than South Africa ($31.4\%$), metadata-only logistic regression on `HIV * Country` reaches **$\text{ROC AUC} = 0.564 \pm 0.010$** ($0.560 \pm 0.008$ additive), right inside the predicted $0.53\text{--}0.60$ window, though with $0\%$ specificity when forced to $\ge 90\%$ sensitivity.

---

## P1 — Project B Phase 1.3 Prediction (Before PCA)

### P1.1 — Project B (`B1.3`): Dominant PCA variation and HIV-separating genes
- **Prediction (written before running PCA on Project B expression):**
  1. On compressed and standardized probe intensities, **PC1** ($\approx 10\text{--}20\%$ PVE) will capture broad **myeloid / inflammatory blood activation**—separating `active tuberculosis` (and acutely ill `other disease` patients) from asymptomatic `latent TB infection`, rather than isolating active TB cleanly from `other disease`.
  2. **`hiv_status`** will separate clearly along one of the top principal components (**PC2 or PC3**), whereas **`country`** (South Africa vs. Malawi) will show weaker separation on the leading PCs because quantile normalisation aligns global array distributions across sites (aside from secondary case-mix differences).
  3. The probes with the largest loadings on the PC separating `hiv_status` will share a **Type I interferon-stimulated gene (ISG) antiviral response** (e.g., *IFI44L, IFI27, ISG15, OAS1–3, MX1, IFIT, RSAD2*) and/or **CD4+/CD8+ T-cell lymphocyte transcripts**, reflecting chronic HIV viraemia and CD4 depletion—which directly overlaps with interferon-driven TB signatures.
- **Why:** Whole-blood transcriptomes are first dominated by neutrophil-to-lymphocyte ratio shifts during active systemic infection (`active TB` and `other disease` vs. healthy `LTBI`), while untreated HIV infection constitutively activates Type I interferon pathways and alters T-cell abundance across hundreds of co-regulated transcripts, forming a high-variance latent factor in PCA.
- **Outcome (`B1.3`, `pc_audit_df`, `fig_B1_3a_intensity_and_scree.png` & `fig_B1_3b_pca_scatter_and_hiv_genes.png`):**
  - **Partially refuted on PC ordering (and why):**
    1. **PC1 ($9.8\%$ PVE)** did *not* reflect clinical disease ($\text{AUC} \le 0.61$ for all metadata variables); its top loadings were unannotated low-intensity probes reflecting technical background hybridization across thousands of unexpressed probes once scaled to unit variance. **Acute clinical illness** appeared cleanly on **PC2 ($6.2\%$ PVE, `LTBI` vs. sick $\text{AUC} = 0.879$)**—and just as predicted, separated asymptomatic `LTBI` from *both* `active tuberculosis` and symptomatic `other disease` ($\text{TB vs. rest AUC} = 0.654$).
    2. **Country separated earlier than predicted (`PC3` $4.5\%$, $\text{AUC}=0.734$; `PC5` $2.6\%$, $\text{AUC}=0.837$), ahead of HIV (`PC7` $1.5\%$, $\text{AUC}=0.798$):** Quantile normalisation equalizes each *patient's* marginal probe histogram, **not** individual probe means across sites, leaving site/collection differences between South Africa and Malawi intact on `PC3`/`PC5`.
  - **Strongly confirmed on HIV biology (`PC7`):** Almost every top annotated gene elevated on the HIV-separating axis (`IFI35`, `LY6E`, `ISG15`, `IFI6`, `OASL`, `UBE2L6`, `SERPING1`, `RTP4`, `SPATS2L`, `OTOF`, plus T-cell activation marker `CD38`; and `IFI27`, `IFI44L`, `RSAD2`, `IFIT1/3`, `OAS3` in unstandardized $\log_2$ PCA) is a **Type I Interferon-Stimulated Gene (ISG)**, confirming chronic HIV interferon activation that overlaps host TB signatures.

---

## P2 — Project B Phase 2 Predictions (Before Running B2.1–B2.3)

### P2.1 — Project B (`B2.1`): Sweeney 3-gene score overall vs. HIV-positive and HIV-negative patients
- **Prediction (written before computing the Sweeney score):**
  1. The training-free 3-gene contrast $\text{score} = (\text{GBP5} + \text{DUSP3})/2 - \text{KLF2}$ will substantially beat the $0.564$ metadata floor, achieving overall **$\text{ROC AUC} \approx 0.85\text{--}0.92$**.
  2. Performance will be **noticeably weaker in HIV-positive than in HIV-negative patients** ($\Delta\text{AUC} \approx 0.03\text{--}0.08$ lower, and lower specificity at $90\%$ sensitivity in HIV+).
- **Why:** `GBP5` is an interferon-inducible GTPase. In `B1.3` (`PC7`), we saw that HIV-positive patients exhibit constitutive Type I interferon activation even without active TB, which should elevate baseline `GBP5` in HIV+ controls (`LTBI` and `other disease`) and compress separation from active TB.
- **Outcome (`B2.1`, `table_b2_1`, `fig_B2_1_sweeney_baseline.png`):**
  - **Confirmed:** Without any training, the Sweeney 3-gene score achieves **$\text{ROC AUC} = 0.912$** ($0.913 \pm 0.024$ across 5 folds; leak-free $\text{Sensitivity} = 89.8\%$, $\text{Specificity} = 77.9\%$), right near the top of our predicted $0.85\text{--}0.92$ range.
  - **Confirmed on HIV gap:** Discrimination drops by **$\Delta\text{AUC} = -0.050$** from HIV-negative ($\text{AUC} = 0.935$, $\text{Spec} = 85.6\%$) to HIV-positive ($\text{AUC} = 0.885$, $\text{Spec} = 70.7\%$, $-14.9$ percentage points lower specificity), because HIV+ non-TB controls (`LTBI` and `other disease`) have elevated baseline interferon-driven `GBP5` scores (`Fig B2.1b`).

### P2.2 — Project B (`B2.2`): Train in one country, test in the other (`LogisticRegression`)
- **Prediction (written before training baseline `LogisticRegression`):**
  1. Standardized $L_2$-penalized `LogisticRegression` across all $47{,}323$ probes will achieve high pooled 5-fold stratified CV discrimination ($\text{ROC AUC} \approx 0.90\text{--}0.95$), **outperforming both cross-country transfers** (`South Africa -> Malawi` and `Malawi -> South Africa`).
  2. I expect a **moderate drop in ranking ($\Delta\text{AUC} \approx 0.03\text{--}0.08$)**—slightly worse when training on Malawi ($n=190$, with only $51$ `other disease` controls) and testing on South Africa ($n=239$, with $88$ `other disease` controls)—accompanied by a **much sharper shift in fixed-threshold Sensitivity/Specificity**.
- **Why:** Two distinct mechanisms seen in Phase 1 should hurt cross-country generalization: (i) **clinical case-mix / base-rate shift** (`B1.1`: Malawi is $43.2\%$ active TB with fewer `other disease` mimics, whereas South Africa is $31.4\%$ active TB with a larger `other disease` share), shifting intercept calibration $w_0$, and (ii) **site-specific probe shifts** (`B1.3`: `country` strongly drives `PC3` at $\text{AUC}=0.734$ and `PC5` at $\text{AUC}=0.837$), projecting onto dense high-dimensional weights $\boldsymbol{w}$ and shifting decision logits $w_0 + \boldsymbol{w}^T\boldsymbol{x}$.
- **Outcome (`B2.2`, `table_b2_2`, `fig_B2_2_cross_country.png`):**
  - **Direction confirmed, magnitude even larger than predicted:** Pooled 5-fold CV hits **$\text{ROC AUC} = 0.941 \pm 0.011$**, whereas cross-country transfer drops by **$-0.130$** (`SA -> Malawi`: **$0.811$**) and **$-0.114$** (`Malawi -> SA`: **$0.827$**) — more than double our predicted $0.03\text{--}0.08$ loss, falling *below* the 3-gene Sweeney baseline ($0.921$ in SA, $0.896$ in Malawi)!
  - **Why the drop was so steep (and why `SA -> Malawi` actually lost slightly more overall AUC than `Malawi -> SA`):** On $p = 47{,}323 \gg n$, unscreened $L_2$ logistic regression spreads non-zero weights across tens of thousands of probes, heavily absorbing the `PC3`/`PC5` country-batch axis (`+5.28` logit jump in matched `LTBI, HIV−` controls from SA to Malawi, crashing Malawi specificity to $46.3\%$), while `Malawi -> SA` retains `TB vs. LTBI` ($\text{AUC} = 0.942$) but collapses on `TB vs. Other Disease` ($\text{AUC} = 0.728$) due to Malawi's small $n=51$ `other disease` control pool.

### P2.3 — Project B (`B2.3`): Choosing the decision threshold on evaluation vs. training folds
- **Prediction (written before comparing threshold rules):**
  1. Selecting the probability/score threshold $\hat{c}$ on the evaluation samples to maximize specificity at $\text{Sensitivity} \ge 0.90$ will **optimistically inflate specificity by $\approx 3\text{--}8$ percentage points** (and guarantee $\ge 90\%$ apparent sensitivity in every fold) compared with selecting $\hat{c}_k$ strictly inside each training fold.
  2. Under leak-free training-fold selection, outer validation sensitivity will fluctuate around $0.90$ across folds (dipping below $0.90$ in roughly half the folds because each validation fold contains only $\approx 31$ active TB cases, where $1$ patient changes sensitivity by $\approx 3.2\%$). Moreover, for $p \gg n$ `LogisticRegression`, threshold calibration must use **inner out-of-fold** training probabilities rather than raw training resubstitution probabilities, because resubstitution probabilities overfit toward $0$ and $1$.
- **Why:** Picking $\hat{c} = \max\{c : \widehat{\text{TPR}}_{\text{val}}(c) \ge 0.90\}$ exploits the exact empirical step locations of the ~31 validation positives on the ROC staircase (order-statistic optimism, Lecture 5 & Lab 4 Task 3b), turning evaluation labels into a 1-parameter fit.
- **Outcome (`B2.3`, `table_b2_3`, `fig_B2_3_threshold_leakage.png`):**
  - **Confirmed across all predictions:** Post-hoc evaluation-fold thresholding inflates specificity at $\ge 90\%$ sensitivity by **$+3.0$ percentage points** on `LogisticRegression` ($81.7\% \to 78.7\%$) and **$+1.4$ points** on Sweeney ($79.4\% \to 78.0\%$), and inflates unconstrained max-Youden's $J$ by **$+7.0$ points** on `LogisticRegression` ($0.758 \to 0.688$) and **$+3.3$ points** on Sweeney ($0.716 \to 0.682$). Under leak-free training-fold selection, validation sensitivity dips below $0.90$ in $2/5$ folds for Sweeney ($0.898 \pm 0.027$) and $1/5$ folds for `LogisticRegression` ($0.929 \pm 0.043$). Finally, naive training *resubstitution* probabilities on `LogisticRegression` ($p \gg n$) overfit to $\approx 1.00$ and collapse validation sensitivity to **$37.0\% \pm 13.3\%$**, proving inner-OOF threshold calibration is indispensable.

---

## P3 — Project A Phase 1.3 Prediction (Before Running Woman vs. Week Variance Share)

### P3.1 — Project A (`A1.3`): Share of gene variance explained by woman vs. gestational age
- **Prediction (written before computing per-gene variance shares across the 32,830 genes):**
  1. Across nearly all $32{,}830$ genes ($>95\%$), the raw fraction of variance explained by `woman_id` ($R^2_{\text{woman}}$) will substantially exceed the fraction explained by `gestational_age` ($R^2_{\text{GA}}$). Specifically, I expect median $R^2_{\text{woman}} \approx 0.35\text{--}0.55$, whereas median $R^2_{\text{GA}}$ will sit below $0.02$.
  2. Only a small tail of pregnancy- and immune-regulated transcripts ($<1\text{--}2\%$ of genes) will achieve substantial gestational-age variance ($R^2_{\text{GA}} > 0.20$).
- **Why:** Two mechanisms compound here:
  1. *Biological:* Whole-blood gene expression has strong stable person-specific baselines driven by host genetics (eQTLs) and baseline leukocyte subset proportions, whereas pregnancy remodels a focused subset of innate immune, neutrophil, erythroid, and placental cell-free RNA transcripts across weeks.
  2. *Statistical degrees of freedom (Lecture 3):* Grouping $n=367$ samples into $G=78$ women uses $G - 1 = 77$ degrees of freedom, so even pure white noise has expected $\mathbb{E}[R^2_{\text{woman}}] = \frac{77}{366} = 0.210$, whereas linear regression on GA uses $1$ degree of freedom ($\mathbb{E}[R^2_{\text{GA}}] = \frac{1}{366} = 0.0027$). Checking adjusted $R^2$ alongside raw $R^2$ will verify genuine biological donor repeatability well above the $0.210$ null baseline.
- **Outcome (`A1.3`, `var_df_a`, `fig_A1_3_woman_vs_week.png`):**
  - **Strongly confirmed on woman dominance:** Raw $R^2_{\text{woman}} > R^2_{\text{GA}}$ held for **$100.00\%$ ($32{,}830 / 32{,}830$) of all genes** (median $R^2_{\text{woman}} = 0.308$, mean $0.340$, reaching $0.945$ on `HLA-DRB5` and $0.942$ on `FCGR3B`, with $3{,}720$ genes $>0.50$). Even after adjusting for $77$ vs. $1$ degrees of freedom, adjusted $R^2_{\text{woman, adj}}$ (median $0.123$, mean $0.164$) exceeded $R^2_{\text{GA, adj}}$ on **$93.62\%$** of genes.
  - **Refuted & explained on single-gene GA ceiling:** Median $R^2_{\text{GA}}$ was $0.0021$ as predicted ($<0.02$), **but zero genes exceeded $R^2_{\text{GA}} > 0.20$**—the strongest GA gene in maternal blood was `MCEMP1` ($R^2_{\text{GA}} = 0.165$, $r = +0.406$), followed by `ABCG1` ($0.145$) and `SKIL` ($0.141$). Inspecting the joint model `woman + GA` explains why: even `MCEMP1` and `ABCG1` carry $54.9\%$ and $56.3\%$ between-woman baseline variance ($R^2_{\text{joint}} = 0.701$ and $0.732$), placing a hard ceiling on how much marginal variance GA alone can explain in any single unpersonalized transcript across different women.

---

## P4 — Project A Phase 2 Predictions (Before Running A2.1–A2.3)

### P4.1 — Project A (`A2.1`): Split by sample vs. split by woman across baseline models
- **Prediction (written before running baseline models under sample vs. woman splits):**
  1. Splitting by woman (the only deployment-faithful split, since all 71 test women are unseen) will yield higher RMSE than random sample-level `KFold(5)` across every expression baseline, while `DummyRegressor` (mean) will show $\Delta\text{RMSE} \approx 0.0$ weeks ($\text{RMSE} \approx 8.1\text{--}8.3$ weeks).
  2. The sample-split optimism gap ($\Delta\text{RMSE} = \text{RMSE}_{\text{woman}} - \text{RMSE}_{\text{sample}}$) will be **largest for distance-based `KNeighborsRegressor`** ($\approx 1.0\text{--}2.5$ weeks, performing near the mean baseline under woman split) and **dense `Ridge`** ($\approx 0.4\text{--}1.5$ weeks), and **smallest for sparse `Lasso`** ($\approx 0.1\text{--}0.5$ weeks, which should also give the lowest woman-split RMSE among simple baselines).
- **Why:** In `A1.3`, $100\%$ of genes had $R^2_{\text{woman}} > R^2_{\text{GA}}$ ($3{,}720$ genes with $R^2_{\text{woman}} > 0.50$). Under a random sample split, $\approx 4$ of a woman's $5$ visits stay in the training fold: `k-NN` matches a test visit to the same woman's adjacent training visits, and dense `Ridge` ($p=32{,}830 \gg n$) can exploit donor-fingerprint genes to memorize each woman's average GA, whereas `Lasso` soft-thresholds pure donor-fingerprint genes (`HLA-DRB5`, $R^2_{\text{GA}} \approx 0$) toward zero.
- **Outcome:** *(Pending `A2.1` evaluation.)*

### P4.2 — Project A (`A2.2`): Nearest-neighbour same-woman rate in expression space
- **Prediction (written before computing pairwise expression distances):**
  - Under sample-level 5-fold CV, although random chance of picking another visit from the same woman is only **$\approx 1.2\%$** ($\approx 3.8 / 294$), I expect **$65\%\text{--}85\%$** of all test samples (note that $8/367 = 2.2\%$ come from single-visit `batch=32` women who have $0$ other visits in the dataset, capping the theoretical maximum at $97.8\%$) to have **another sample from the exact same woman** as their Euclidean 1-nearest neighbour in standardized expression space, versus **$0.0\%$** by construction under woman-grouped splitting.
- **Why:** Euclidean squared distance across $32{,}830$ standardized genes sums differences over $3{,}720+$ high-repeatability donor genes ($R^2_{\text{woman}} > 0.50$) and $<50$ moderate GA genes ($R^2_{\text{GA}} \in [0.08, 0.165]$), so within-woman distance is vastly smaller than between-woman distance regardless of gestational week.
- **Outcome:** *(Pending `A2.2` nearest-neighbour audit.)*

### P4.3 — Project A (`A2.3`): Pre-CV gene screening on all training data vs. in-fold selection
- **Prediction (written before comparing leaky vs. in-fold feature screening):**
  - Under woman-grouped 5-fold CV, filtering the top-$K$ genes most correlated with GA ($K \in \{20, 50, 100, 500\}$) **once on all 367 training samples before CV** will artificially reduce reported RMSE by **$\approx 0.4\text{--}1.2$ weeks** compared with filtering strictly inside each training fold—with the severest optimism at small $K$ ($K=20\text{--}50$).
- **Why:** Because individual GA correlations are modest ($\max R^2_{\text{GA}} = 0.165$ out of $p = 32{,}830$ genes), ranking all $32{,}830$ genes using validation-fold labels promotes genes whose random donor noise happens to align with validation women's GA values (Lecture 5 Slide 44 & Varma & Simon 2006).
- **Outcome:** *(Pending `A2.3` evaluation.)*

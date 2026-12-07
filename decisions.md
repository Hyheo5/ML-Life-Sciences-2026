# Modelling & Validation Decision Log

Every preprocessing, probe-aggregation, data-splitting, evaluation-metric, threshold, model-family, and hyperparameter-range choice for Project A (`GSE149440`) and Project B (`GSE37250`) is logged here with explicit empirical/theoretical justification and pointers to supporting figures or tables.

---

## Project A — Gestational Age from Maternal Blood (`GSE149440`)

### D-A1 — Exclude `batch` from predictive features ("Clever Hans" recruitment confounder)
- **Decision:** Do **not** include processing `batch` (`projectA_train_metadata.csv` / `projectA_test_metadata.csv`) as an input feature in any regression model; rely solely on the $32{,}830$ $\log_2$ RMA gene-expression features.
- **Evidence & Justification (`A1.1`, `batch_table_a`, [fig_A1_1_metadata_batches.png](figures/fig_A1_1_metadata_batches.png)):**
  1. Every woman sits in a single batch, and **`batch=32`** ($32$ training samples across $16$ women) consists **100% of `Control` pregnancies** drawn predominantly late in gestation (mean GA $32.25$ weeks vs. $24.21\text{--}26.22$ weeks in batches `1–10`), yet **`batch=32` has $0$ samples in the test set**.
  2. Conversely, **`batch=5`** has only $7$ training samples from **$1$ single `sPTD` woman**, whereas **$67$ test samples ($18.2\%$ of the test set)** belong to `batch=5`. Fitting batch indicators would memorize a non-generalizable sub-cohort offset on `batch=32` and apply an noisy single-donor offset to nearly one-fifth of the test set.

### D-A2 — Retain all pregnancy groups during training while monitoring GA-truncation bias
- **Decision:** Train gestational age models across all $78$ women (`Control`, `PPROM`, `sPTD`, `Early_Preeclampsia`), while stratifying woman-level CV folds by `group` (once woman-level splitting is verified in Phase 2) and auditing group-specific residuals at matched GA in Phase 4.
- **Evidence & Justification (`A1.1–A1.2`, `table_a1_1`, [fig_A1_2_sampling_timeline.png](figures/fig_A1_2_sampling_timeline.png)):**
  - `projectA_test_metadata.csv` does not provide `group` at test time, so the deployed model must predict GA across both healthy and complicated pregnancies. However, because $0\%$ of complicated-pregnancy samples reach $\ge 37$ weeks (and $0\%$ of `Early_Preeclampsia` exceed $33.4$ weeks), unstratified folds could unevenly distribute late-term `Control` samples across validation splits.

### D-A3 — Split strictly by `woman_id` using 5-fold `StratifiedGroupKFold` (stratified on pregnancy `group`)
- **Decision:** Keep all blood draws of each `woman_id` together in a single fold using `StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)` stratified on pregnancy `group`, rejecting both sample-level `KFold` and unstratified `GroupKFold`.
- **Evidence & Justification (`A1.3`, `A2.1–A2.2`, `table_a2_1`, [fig_A1_3_woman_vs_week.png](figures/fig_A1_3_woman_vs_week.png), [fig_A2_1_2_split_and_1nn.png](figures/fig_A2_1_2_split_and_1nn.png)):**
  1. *Why woman-grouped over sample-random:* The held-out test set comprises $71$ completely unseen women, and $100\%$ of genes have $R^2_{\text{woman}} > R^2_{\text{GA}}$ (`A1.3`). Under sample `KFold(5)`, $35.7\%$ of test visits ($29.5\times$ random chance; $59.7\%$ in $\log_2$ RMA) have another visit from the same woman as their 1-NN, allowing sparse linear models (`Lasso`, $\alpha=0.30\text{--}0.50$) to cancel personal donor intercepts and understate true unseen-woman RMSE by $0.45\text{--}0.61$ weeks.
  2. *Why `StratifiedGroupKFold` over plain `GroupKFold`:* Plain `GroupKFold(5)` places **$18$ `Early_Preeclampsia` samples into Fold 1 and $0$ into Fold 4** (and $4$ vs. $27$ `PPROM` samples), whereas `StratifiedGroupKFold(5)` balances every fold to $32\text{--}33$ `Control`, $17\text{--}21$ `PPROM`, $15\text{--}16$ `sPTD`, and $6\text{--}9$ `Early_Preeclampsia` samples.

### D-A4 — Freeze Project A nested CV protocol, RMSE/MAE/$R^2$ metrics, and in-fold `Pipeline` selection (`protocol_projectA.md`)
- **Decision:** Encapsulate `StandardScaler` and all feature screening/selection strictly inside `Pipeline`, tune hyperparameters via an inner 5-fold `StratifiedGroupKFold` (`scoring="neg_root_mean_squared_error"`) with the 1-SE parsimony rule, and report outer-fold **RMSE (primary)**, **MAE**, and **$R^2$** (mean ± SD, `ddof=1`).
- **Evidence & Justification (`A2.1`, `A2.3`, `table_a2_3`, [fig_A2_3_selection_leakage.png](figures/fig_A2_3_selection_leakage.png)):**
  - Pre-CV univariate screening across all $367$ samples optimistically deflates woman-split RMSE by $+0.21\text{--}0.53$ weeks ($+0.42$ wks at $K=20$, where fold-to-fold gene Jaccard overlap is only $0.364$). Meanwhile, weaker `Lasso` regularization ($\alpha=0.30$) exhibits $2.4\times$ more donor-intercept overfitting ($+0.61$ wks gap) than stronger regularization ($\alpha=0.80$, $+0.25$ wks gap and best woman-split RMSE $= 6.715$ wks), justifying the 1-SE preference for stronger shrinkage.

---

## Project B — Active Tuberculosis from Blood Signature (`GSE37250`)

### D-B1 — Joint 12-cell stratification (`disease_state × hiv_status × country`) and metadata floor
- **Decision:** Stratify cross-validation splits on the composite 12-cell variable `disease_state × hiv_status × country` rather than binary `active_tb` alone, and require every expression model to beat the metadata-only baseline ($\text{ROC AUC} = 0.564 \pm 0.010$).
- **Evidence & Justification (`B1.1–B1.2`, `design_ct`, `table_b1_2`, [fig_B1_1_design_and_metadata_baseline.png](figures/fig_B1_1_design_and_metadata_baseline.png)):**
  1. Active TB prevalence differs substantially by country ($43.2\%$ in Malawi vs. $31.4\%$ in South Africa), and the three smallest cells in the cohort are Malawi non-TB controls (`OD HIV+` $n=24$, `OD HIV−` $n=27$, `LTBI HIV−` $n=28$). Stratifying only on binary `active_tb` allows the `LTBI` vs. `other disease` ratio and HIV/country balance to fluctuate across folds (`AUC SD = 0.018` vs. `0.010` under 12-cell stratification), which directly destabilizes specificity because `other disease` mimics TB inflammation far more than `LTBI`.
  2. Logistic regression on `hiv_status * country` achieves $\text{ROC AUC} = 0.564 \pm 0.010$ with zero gene-expression input solely from country prevalence imbalance, establishing the confounding floor.

### D-B2 — Compress non-log Illumina intensities with cofactor-scaled base-2 `arcsinh(x / 50) / ln(2)` + training-fold `StandardScaler`
- **Decision:** Transform raw Project B Illumina probe intensities via the stateless function $g(x) = \frac{\text{arcsinh}(x / 50)}{\ln 2}$ prior to training-fold `StandardScaler()` (and for base-2 expression contrasts such as the Sweeney score).
- **Evidence & Justification (`B1.3`, [fig_B1_3a_intensity_and_scree.png](figures/fig_B1_3a_intensity_and_scree.png)):**
  1. Raw background-subtracted intensities span $[-72.59, 57967.29]$ with **$29.08\%$ of entries $\le 0$** (making $\log_2(x)$ undefined) and strong right skew (the top $100$ probes carry $30.4\%$ of total raw variance).
  2. Naive unit-cofactor $\text{arcsinh}(x)/\ln 2$ ($s=1$) transitions from linear to logarithmic at $|x| \approx 1$, stretching background noise (negative RMS $= 25.36$) across $[-6.6, +6.6]$ so that unexpressed probes (`median <= 0`) absorb **$39.3\%$** of total variance. Setting cofactor $s = 50 \approx 2\,\text{RMS}_{\text{neg}}$ keeps background fluctuations in $[-50, +50]$ linear while behaving as $\log_2(2x/50) = \log_2(x) - 4.644$ for expressed transcripts ($x \gg 50$), cutting dead-probe variance share 3-fold to **$13.3\%$** while remaining defined on all $x \in \mathbb{R}$ (safe against unseen negative values in external test cohorts).

### D-B3 — Unsupervised expressed-probe averaging for multi-probe genes and Sweeney baseline bar
- **Decision:** When summarizing Illumina probes to the gene level (where $33.5\%$ of the $20{,}762$ annotated genes have $2\text{--}13$ probes), combine probes **without touching labels** by averaging transformed values across expressed probes whose **training-fold raw median exceeds $50$** ($2\,\text{RMS}_{\text{neg}}$ background cutoff), falling back to the mean of all mapped probes if none exceed $50$. Adopt the 3-gene Sweeney score ($\text{ROC AUC} = 0.913 \pm 0.024$) as the biological bar every Phase 3 model must beat.
- **Evidence & Justification (`B2.1`, `sweeney_probe_audit`, `table_b2_1`, [fig_B2_1_sweeney_baseline.png](figures/fig_B2_1_sweeney_baseline.png)):**
  - Auditing `projectB_probe_annotation.csv` shows `GBP5` (`ILMN_2114568`), `DUSP3` (`ILMN_1797522`), and `KLF2` (`ILMN_1735930`) each map 1-to-1 to a single high-intensity probe ($0\%$ $\le 0$, raw medians $4{,}730$, $4{,}133$, $25{,}506$), with $r = 0.9999$ agreement between exact $\log_2$ and `arcsinh(x/50)/ln(2)`. Filtering unexpressed isoform probes (`median <= 50`) in multi-probe genes prevents silent splice-variant probes from diluting active exon signals during `B3.2` small-panel discovery without introducing feature-selection label leakage.

### D-B4 — Freeze Project B nested CV protocol with inner-OOF WHO thresholding (`protocol_projectB.md`)
- **Decision:** Freeze evaluation as outer 5-fold 12-cell `StratifiedKFold(seed=42)` + inner 5-fold 12-cell `StratifiedKFold` hyperparameter tuning (`scoring="roc_auc"`, 1-SE rule), reporting outer ROC AUC, Sensitivity, and Specificity overall and by HIV status, with decision cutoff $\hat{c}_k$ chosen strictly from **inner out-of-fold training probabilities** at $\text{TPR}_{\text{inner-OOF}} \ge 0.90$.
- **Evidence & Justification (`B2.2–B2.3`, `table_b2_2`, `table_b2_3`, [fig_B2_2_cross_country.png](figures/fig_B2_2_cross_country.png), [fig_B2_3_threshold_leakage.png](figures/fig_B2_3_threshold_leakage.png)):**
  1. *Why pooled 12-cell stratified CV (with cross-country held as a Phase 4 diagnostic):* Both train ($44.3\%$ Malawi) and held-back test ($43.5\%$ Malawi) sample both countries in matching `(country, hiv_status)` ratios (`B1.1`), whereas single-country training (`B2.2`) halves sample size and leaves `Malawi -> SA` with only $51$ `other disease` controls ($\text{TB vs. OD AUC} = 0.728$). Meanwhile, `B2.2`'s $+5.28$ logit country shift shows dense $L_2$ models overfit site noise, motivating the **1-SE sparsity/regularization preference** during inner tuning.
  2. *Why inner-OOF thresholding:* Post-hoc evaluation-fold thresholding inflates `LogisticRegression` specificity by $+3.0\%$ (and Youden's $J$ by $+7.0\%$), while naive training *resubstitution* probabilities on $p = 47{,}323 \gg n = 343$ overfit toward $1.0$ and collapse validation sensitivity to **$37.0\%$** (`Table B2.3`). Inner-OOF probability calibration eliminates both biases (`Sens = 92.9%`, `Spec = 78.7%`).

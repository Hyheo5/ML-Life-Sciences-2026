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

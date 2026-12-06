# Prediction Log

This file records pre-experiment predictions and their reasoning **before** running each experiment or inspecting the corresponding data, followed by post-run comparisons explaining where and why expectations held or failed.

---

## P0 — Initial Predictions Before Opening Metadata

### P0.1 — Project A (`GSE149440`): Samples per woman and gestational age distribution across groups
- **Prediction (written before opening `projectA_train_metadata.csv`):**
  1. Across the 367 training samples from 78 pregnant women (`README.md`), the average contribution is $367 / 78 \approx 4.71$ blood draws per woman. I expect a tight unimodal distribution centered at **4 to 6 samples per woman** (scheduled longitudinal antenatal visits), with very few women having only 1–2 visits (dropouts or very early deliveries) or $>6$ visits.
  2. Normal (`Control`) pregnancies should span roughly **10 to 40 weeks** of gestational age (first-trimester booking visit through term). By contrast, complicated pregnancies—spontaneous preterm delivery (`sPTD`), preterm prelabour rupture of membranes (`PPROM`), and `Early_Preeclampsia`—deliver before 37 weeks (and early preeclampsia typically before 34 weeks), so their sample distributions will be **right-truncated** (missing late third-trimester visits $>34\text{--}37$ weeks) and have slightly fewer visits per woman on average.
- **Why:** Longitudinal pregnancy cohorts follow fixed clinical visit windows across trimesters, but once delivery occurs (spontaneously or via indicated preterm delivery in severe preeclampsia), antenatal maternal blood sampling stops. Consequently, gestational age and clinical group will not be independent in the training data: very high GA values ($>37$ weeks) can almost exclusively come from `Control` pregnancies.
- **Outcome:** *(Pending inspection of `projectA_train_metadata.csv` in Phase 1 / A1.1–A1.2.)*

### P0.2 — Project B (`GSE37250`): Cohort balance across `disease_state × hiv_status × country`
- **Prediction (written before opening `projectB_train_metadata.csv`):**
  1. Overall HIV status in the 429 training samples (~80% of 537 adults, where 274/537 = 51.0% are HIV-positive overall) will be nearly **50/50 balanced** between HIV-positive and HIV-negative patients, and active TB will represent roughly **30%–40%** of samples (one of three clinical groups alongside latent TB infection and other symptomatic diseases).
  2. However, the 12-cell cross-tabulation (`3 disease states × 2 HIV statuses × 2 countries`) will **not** be equally populated: recruitment between South Africa and Malawi likely differs in either HIV co-infection rates or control composition (latent TB vs. other diseases), leaving the smallest cells with roughly **15–25 patients** in training.
  3. Because of unequal cell proportions, a metadata-only classifier using only `hiv_status` and `country` (`B1.2`) will slightly beat random guessing ($\text{ROC AUC} \approx 0.53\text{--}0.60$), setting a non-trivial confounding floor above $0.50$.
- **Why:** Multi-site clinical case-control studies match major margins roughly by design, but hospital recruitment of "other diseases mimicking TB" vs. community/clinic recruitment of asymptomatic latent TB rarely balances identically across two countries with different background HIV epidemiology.
- **Outcome:** *(Pending inspection of `projectB_train_metadata.csv` in Phase 1 / B1.1–B1.2.)*

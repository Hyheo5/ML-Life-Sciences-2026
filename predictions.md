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

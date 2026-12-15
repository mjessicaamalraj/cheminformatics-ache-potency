# Acetylcholinesterase (AChE) Inhibitor Potency: Validated QSAR Pipeline

**Data:** ChEMBL human AChE (CHEMBL220), exact IC50 values in nM, loaded from the frozen ChEMBL snapshot.
4112 unique molecules after RDKit parsing, salt stripping and median aggregation of repeat measurements.
**Targets:** pIC50 (regression) and active = pIC50 >= 7, i.e. IC50 <= 100 nM (25.4% of molecules).
**Evaluation:** 5-fold CV grouped by Bemis-Murcko scaffold (no scaffold appears in both train and test), stratified by pIC50 quartile.

## Pipeline
1. RDKit organic descriptors, functional-group counts and 2048-bit Morgan fingerprints
2. Weak 1-feature baseline vs 5 models for regression and for classification (scaler fitted inside each fold)
3. Isolation Forest (300 trees, contamination=0.08, random_state=42) on peer-relative z-scores of structure only, fitted out-of-fold
4. Welch t-test and Fisher exact tests of potency in structural outliers, plus a supervised audit of the flags

## Regression benchmark (mean ± sd over 5 folds; RMSE in pIC50 units)
| Model | R2 | RMSE | Spearman | RMSE_potent10 |
|---|---|---|---|---|
| Weak baseline (MW) | 0.052 ± 0.065 | 1.436 ± 0.068 | 0.253 ± 0.156 | 2.633 ± 0.122 |
| Ridge | 0.522 ± 0.038 | 1.021 ± 0.071 | 0.728 ± 0.024 | 1.758 ± 0.269 |
| KNN | 0.563 ± 0.041 | 0.976 ± 0.082 | 0.745 ± 0.022 | 1.468 ± 0.406 |
| MLP | 0.490 ± 0.054 | 1.053 ± 0.078 | 0.735 ± 0.038 | 1.700 ± 0.455 |
| Decision Tree | 0.302 ± 0.017 | 1.233 ± 0.040 | 0.537 ± 0.013 | 2.152 ± 0.266 |
| Random Forest | 0.596 ± 0.053 | 0.938 ± 0.098 | 0.786 ± 0.036 | 1.720 ± 0.376 |

## Classification benchmark (mean ± sd over 5 folds; PR-AUC chance level = 0.254)
| Model | ROC_AUC | PR_AUC | Recall_active |
|---|---|---|---|
| Weak baseline (MW) | 0.630 ± 0.080 | 0.363 ± 0.076 | 0.015 ± 0.006 |
| Logistic Regression | 0.871 ± 0.021 | 0.704 ± 0.016 | 0.767 ± 0.051 |
| KNN | 0.849 ± 0.021 | 0.640 ± 0.033 | 0.542 ± 0.085 |
| MLP | 0.884 ± 0.010 | 0.716 ± 0.029 | 0.622 ± 0.056 |
| Decision Tree | 0.727 ± 0.024 | 0.483 ± 0.020 | 0.652 ± 0.143 |
| Random Forest | 0.894 ± 0.014 | 0.754 ± 0.006 | 0.649 ± 0.039 |

## Structural outliers and potency
Out-of-fold flags: 345/4112. The forest never saw pIC50.

- Welch t-test on pIC50: flagged 5.75 vs normal 6.00, Cohen's d = -0.17, p = 3.63e-03 (NOT below 0.001); Mann-Whitney p = 3.88e-03
- active (pIC50 >= 7): flagged 20.9% vs normal 25.8% (odds ratio 0.76, Fisher p = 4.52e-02)
- high potency (pIC50 >= 8): flagged 9.6% vs normal 9.3% (odds ratio 1.04, Fisher p = 8.46e-01)
- High-potency structural outliers (flagged and pIC50 >= 8): 33 molecules, listed in the notebook output

Features that define the outliers (Welch t-test, Bonferroni-adjusted p):

| feature | mean_flagged | mean_normal | cohens_d | p_bonf |
|---|---|---|---|---|
| TPSA | 103.764 | 55.644 | 1.385 | 0.0 |
| HBA | 6.278 | 4.078 | 0.995 | 0.0 |
| HeteroFrac | 0.266 | 0.188 | 0.974 | 0.0 |
| nO | 4.191 | 2.335 | 0.937 | 0.0 |
| HBD | 2.209 | 1.027 | 0.833 | 0.0 |
| nCharged | 1.154 | 0.236 | 0.784 | 0.0 |
| MW | 513.111 | 393.535 | 0.77 | 0.0 |
| fr_nitro | 0.397 | 0.027 | 0.705 | 0.0 |

## Supervised audit of the flags (raw descriptors -> flags, out-of-fold)
Recall 0.632 | Precision 0.924 | ROC-AUC 0.985 | PR-AUC 0.862 (chance 0.084)

Raw descriptors only partly reproduce the flags. This shows the flags are not trivially recoverable, but it does not by itself prove new information; see the potency tests in the previous cell.

## Limitations
- Mixed assays: IC50 values come from many labs and conditions; repeat measurements are aggregated by their median.
- The data is a frozen snapshot of ChEMBL records; the ChEMBL release of the snapshot is not stated by its host.
- Scaffold-grouped folds give lower but more honest scores than random splits on this series-heavy data.
- Outlier status reflects unusual physico-chemistry, not mechanism. p-values are not corrected across the headline tests.

## Files
`fig1_potency_distributions.png`, `fig2_regression_benchmark.png`, `fig3_classification_benchmark.png`, `fig4_pred_vs_measured.png`, `fig5_outliers_vs_potency.png`, `fig6_shap_potency_drivers.png`


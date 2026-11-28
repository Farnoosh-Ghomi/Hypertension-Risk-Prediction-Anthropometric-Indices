# Hypertension Risk Prediction & Anthropometric Indices

This repository contains the complete statistical analysis (R) and machine learning pipeline (Python) for evaluating anthropometric and body composition indices (BSA, CI, WWI, WHHR, LCI, CMI) in predicting hypertension.

## Project Structure

- `Table2_ROC_Analysis.R`: R script for comprehensive ROC curve generation and threshold metrics calculation (Youden Index, ROC01, Max Efficiency, and AUC with 95% CI).
- `Table2_Final.csv`: Final generated statistical table (`Table 2`).
- `ROC_Curves_Total_Male_Female.webp`: Generated ROC curves for Total, Male, and Female populations.
- `hypertension_indices_ml.ipynb`: Jupyter Notebook containing machine learning models (XGBoost, LightGBM, Random Forest) and Permutation Importance analysis.

## Requirements

- **R Packages**: `pROC`, `dplyr`, `readr`, `purrr`, `tibble`, `ggplot2`, `patchwork`
- **Python Libraries**: `scikit-learn`, `xgboost`, `lightgbm`, `pandas`, `numpy`

# Time Series Analysis and Forecasting 📈

## Overview

This repository contains the R implementation and full report for an applied time series analysis and forecasting project. The project applies classical Box–Jenkins and Seasonal ARIMA (SARIMA) methodologies to two real-world datasets:

- **Air Quality Modeling (`a23_nox.csv`):** Analyze daily mean nitrous oxides ($\text{N}_2\text{O}$) levels recorded at A23 Purley Way (Croydon, London) from February to September 2017, and identify a parsimonious SARIMA model that captures the underlying temporal structure.
- **Housing Market Forecasting (`em_house_prices.csv`):** Analyze monthly average house prices (£ GBP) in the East Midlands region from January 2010 to December 2019, validate out-of-sample predictive performance, and generate a 6-month forecast (with 80% and 95% confidence intervals) for the first half of 2020.

## Repository Structure

```text
.
├── data/
│   ├── a23_nox.csv             # Daily mean N2O levels (Feb–Sep 2017)
│   └── em_house_prices.csv     # Monthly East Midlands house prices (2010–2019)
├── analysis.R                  # Main R script for EDA, modeling, diagnostics, and forecasting
├── report.pdf                  # Full report
└── README.md
```

## Methodology

Both analyses follow a structured statistical workflow grounded in the **Principle of Parsimony** (selecting the simplest model that adequately explains the data without overfitting):

1. **Exploratory Time Series Analysis (EDA):**
   - Visual inspection of raw time plots to assess weak stationarity conditions: constant mean, homoscedasticity (constant variance), and time-independent covariance.
   - Examination of Sample Autocorrelation Functions (ACF) and Partial Autocorrelation Functions (PACF) to detect trends and seasonal periodicities.
   - Application of non-seasonal ($\nabla^d$) and seasonal ($\nabla_s^D$) differencing where necessary, while avoiding over-differencing.

2. **Model Identification & Estimation:**
   - Fitting candidate $\text{SARIMA}(p,d,q) \times (P,D,Q)_s$ models via Maximum Likelihood (`method = "ML"`).
   - Comparing models using residual variance ($\sigma^2$), Log-Likelihood, Akaike Information Criterion (AIC), parameter statistical significance (standard errors), and checking for parameter redundancy/overfitting.

3. **Diagnostic Checking:**
   - Inspecting residual time plots and residual ACFs to verify white-noise behavior.
   - Running a custom SARIMA-adjusted Ljung–Box test (`LB_test_SARIMA`, accounting for $k - p - q - P - Q$ degrees of freedom) to test residual independence at the $\alpha = 0.05$ significance level.

4. **Forecasting & Validation (House Prices):**
   - Evaluating out-of-sample accuracy using a 6-month holdout test set (last semester of 2019).
   - Refitting the validated model on the complete 10-year dataset to forecast the first 6 months of 2020.

## Setup

### Prerequisites

- **R** (version 4.0+ recommended)
- The `forecast` package:

```r
install.packages("forecast")
```

### Running the Analysis

1. Clone this repository and set your R working directory to the repository root.
2. Ensure `a23_nox.csv` and `em_house_prices.csv` are located inside the `data/` directory.
3. Run the R script:

```r
source("analysis.R")
```


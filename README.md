# Tensor Completion for Causal Inference with Multivariate Longitudinal Data

This repository contains the data and R code used for the empirical application and simulation studies in the manuscript:

**Tensor Completion for Causal Inference with Multivariate Longitudinal Data: A Case Study Reevaluating the Effectiveness of COVID-19 Mandates**

The materials are organized into two main parts:

1. Empirical Application
2. Simulation Studies

## Part 1: Empirical Application (`Application/`)

This folder contains the datasets and R code used for the empirical application reevaluating the effectiveness of COVID-19 mandates.

### Data/

Contains the datasets used in the empirical application.

### Log Linear Models/

Contains the R code used to implement the log-linear models.

### Matrix Completion/

Contains the R code used to implement the matrix completion method.

### Tensor Completion/

Contains the R code used to implement the tensor completion method, as well as the code for conducting inference using the resampling, rotation-debiasing, and Bayesian SVD approaches.

## Part 2: Simulation Studies (`Simulation/`)

This folder contains the R code used to conduct the simulation studies presented in the Appendix. Three simulation settings are considered under three missingness mechanisms in the primary outcome:

- MCAR: Missing Completely at Random
- MAR: Missing at Random
- MNAR: Missing Not at Random

The corresponding R scripts are listed below:

| Simulation Setting | MCAR | MAR | MNAR |
|---|---|---|---|
| Simulation 1 | `Tensor_completion_sim_1_MCAR.R` | `Tensor_completion_sim_1_MAR.R` | `Tensor_completion_sim_1_MNAR.R` |
| Simulation 2 | `Tensor_completion_sim_2_MCAR.R` | `Tensor_completion_sim_2_MAR.R` | `Tensor_completion_sim_2_MNAR.R` |
| Simulation 3 | `Tensor_completion_sim_3_MCAR.R` | `Tensor_completion_sim_3_MAR.R` | `Tensor_completion_sim_3_MNAR.R` |

## Software Requirements

All analyses are conducted using R.


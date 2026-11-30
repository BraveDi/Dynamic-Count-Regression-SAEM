# Dynamic Count Regression with Missing Responses

This repository contains R codes for estimating dynamic Poisson and Negative Binomial regression models with missing responses using the **Stochastic Approximation Expectation-Maximization (SAEM) algorithm** and **Gibbs sampling**.

## Repository Structure

- **`FINALDATA.csv`** – Agricultural dataset containing observations on Tomato Leaf Curl Disease (TLC) incidence and associated meteorological variables.
- **`Real_Data_Analysis/`** – Scripts for real-data analysis and visualization.
- **`Simulation_Study/`** – Scripts for simulation studies and visualization.

## Simulation Settings

- Sample sizes: 100, 300, 500, and 1000
- Missing rates: 5%, 10%, and 20%
- Monte Carlo replications: 100

## Requirements

Install R and the required packages:

```r
install.packages(c(
  "ggplot2", "MASS", "dplyr", "tidyr",
  "patchwork", "data.table", "readr", "scales"
))
```

## How to Run

1. Clone or download this repository.
2. Install the required R packages.
3. Run the relevant analysis script.
4. Run the corresponding plotting script to generate figures and results.

**Note:** Set the working directory to the repository location before running the scripts.

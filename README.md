#Dynamic Count Regression with Missing Responses

This repository contains R codes for estimating dynamic Poisson and Negative Binomial regression models with missing responses using the SAEM algorithm and Gibbs sampling.

Repository Structure

FINALDATA.csv- Contains the Agricultural dataset containing observations on Tomato Leaf Curl Disease (TLC) incidence and associated meteorological variables.

Real_Data_Analysis/ – Real-data analysis and plotting scripts.

Simulation_Study/ – Simulation and plotting scripts for both models.

Simulation Settings

Sample sizes: 100, 300, 500, 1000

Missing rates: 5%, 10%, 20%

Monte Carlo replications: 100

Requirements

R and the required packages:

install.packages(c("ggplot2", "MASS", "dplyr", "tidyr",
                   "patchwork", "data.table", "readr", "scales"))

How to Run

Download the repository.

Install the required packages.

Run the relevant analysis script.

Run the corresponding plotting script.

# CRC Screening Projection - Japan

Analysis code for:

**Forecasting Colorectal Cancer Screening in Japan: Regional and Sex Disparities Threaten National Targets**

## Data

`data/data.csv` — Prefecture-level CRC screening coverage (%) from the Comprehensive Survey of Living Conditions via Ganjoho, 2007-2022. The analysis uses 2013-2022 only (2007 and 2010 excluded due to a structural break following the 2012 Cancer Control Plan revision).

## Analysis

`analysis.R` fits Bayesian logit-linear models per prefecture and sex using JAGS (3 chains, 10K iterations), projects coverage to 2028 with posterior probabilities of reaching the 60% target, and runs out-of-sample validation (train on 2013-2019, predict 2022). Results are saved as CSVs in `output/`.

## Requirements

R 4.5.2, JAGS 4.3.2, tidyverse, janitor, rjags, coda

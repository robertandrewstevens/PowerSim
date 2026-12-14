# Filename:  Simulate.R
# Author:    Robert A. Stevens
# Created:   01/30/14
# Modified:
# Purpose:   Power simulation for life test plan

# Set parameters for simulation

Seed  <- 56497 # Random generator seed
Alpha <- 0.1   # Probability of declaring different when same
Beta  <- 2     # Weibull slope
CDF   <- 0.4   # CDF of "null" population
Size  <- 20    # Number of samples in each group

# Choose the simulated sampling plan by putting a "#" in front of the one you don't want

Simdata <- 1 # Type I (time) censored
#Simdata <- 2 # Censored when null population has %fail = CDF

# Choose the test you want by putting a "#" in front of the ones you don't want

Wbin <- 1 # 1-sided Binomial test for proportion censored
#Wbin <- 2 # 2-sided Binomial test for proportion censored

Wml <- 1 # 1-sided Weibull Maximum Likelihood Test
#Wm1 <- 2 # 2-sided Weibull Maximum Likelihood Test

Wmlc <- 1 # 1-sided Weibull Maximum Likelihood Test assuming equal slopes
#Wm1c <- 2 # 2-sided Weibull Maximum Likelihood Test assuming equal slopes

Wreg <- 1 # 1-sided Weibull Regression Test assuming equal slopes
#Wreg <- 2 # 2-sided Weibull Regression Test assuming equal slopes

## Make sure to pic the ouput data sets from the list below

## SAS code

DATA FINAL;
* MERGE OUT_BIN1 OUT_BIN2 OUT_ML1 OUT_ML2
        OUT_MLC1 OUT_MLC2 OUT_REG1 OUT_REG2;
  SET   OUT_MLC1;
  BY    ALPHA BETA CDF1 SIZE CDF2;
RUN;

PROC PRINT
  DATA = FINAL;
  BY     ALPAH BETA CDF1;
  PAGEBY;
* VAR SIZE CDF2 PR_BIN1 PR_BIN2 PR_ML1 RP_ML2
      PR_MLC1 PR_MLC2 PR_REG1 PR_REG2;
  VAR SIZE CDF2 PR_MLC1;
RUN;

DATA DATAOUT.&DSN;
  SET FINAL;
RUN;
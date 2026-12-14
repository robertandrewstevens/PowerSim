# Power Simulation for Type I (Time) Censored Weibull Data

by Robert Andrew Stevens, 01/30/14

# Outline

1. Introduction:  Objective; Test Plan

2. Terminology

3. Simulation:  Why; Program

4. Tests:  Binomial; Maximum Likelihood; Maximum Likelihood Constrained; Regression; Summary

5. Results:  By test; One-sided versus Two-sided; By Sample Size

6. What's Next?


# 1. Introduction

## Objective

* Determine the probability of declaring two populations different for a given sample size

* Determine the required sample size to declare two populations different with a given probability

## Test Plan

* Drive two different groups of cars until they experience a failure or reach 100K miles

# 2. Terminology

* Alpha:  Probability of declaring two populations different when they are actually the same.  Also call the Type I error rate.

* Beta:  Probability of declaring two populations the same when they are actually different.  Also called the Type II error rate.

* Power:  Probability of declaring two populations different when they are different (= 1 - Beta).

* Null Hypothesis (H0):  The hypothesis that two populations are equal.

* Alternative Hypothesis (H1):  The hypothesis that two populations are not equal.

* Censored:  Suspended, removed from the test before failure occurs.

* Type I censoring:  N items are put on test at the same time and testing continues until the Rth (R <= N) item fais.

* Type II censoring:  Each item remains on test until failure or until a specified time is reached (same for each item).  Also called time censoring.

# 3. Simulation

## Why

Why do a simulation?  Quotes from Lawless, p. 195-7

Life test plans under the Weibull model **have not been very thoroughly investigated**, however, because of the complexity of the associated distributional problems.  This is unfortunate and sometimes leads to the use of plans based on the exponential distribution when plans based on the Weibull distributions would be more appropriate.

Even for quite complicated plans the large-sample methods given for Type I censored data generally provide valid procedures.  However, it is almost always impossible to determine exact small-sample properties or to make effective compariison of plans, **except by simulation**.

Further development of test plans under a Weibull model would be useful.  Plans for comparing distributions are also of interest. Thoman and Bain (1969) present a few power functions for two-sample problems, **but not a great deal is available**...

## Program

Plan 1:  Type I censoring

Plan 2:  Mix of Type I and Type II

# 4. Tests

## Binomial

## Maximum likelihood

## Maximum likelihood constrained

## Regression

## Summary

# 5. Results

## By test

## One-sided versus two-sided

## By Sample Size

# 6. What's Next?

* Work on one-sided Maximum Likelihood Test

* More/better work on situations when slopes are not equal

* Include the Cox proportional hazards model

* Any suggestions?

# Filename:  PowerSimTestV2.R
# Author:    Robert A. Stevens
# Created:   02/05/14
# Modified:  02/08/14
# Purpose:   Check statistical tests for simulation data (using Type I censored data, but tests are the same)

library(survival)

# Summary of Tests, Test Statistics, and Rejection Criteria

# should use 2-sided -> alpha/2 and 1-sided -> alpha
# (change after verifying the results - will be the same if change from alpha = 0.1 -> 0.05)

alpha = 0.10

# Binomial (based on 2x2 contingency table)
#   BinStat = N*(N11*N2. - N21*N1.)^2/(N.1*N.2*N1.*N2.) [without continuity correction]
#   Reject H0 if:
#     2-sided:  BinStat > qchisq(1 - alpha, 1)
#     1-sided:  P1 > P2 and BinStat > qchisq(1 - 2*alpha, 1)

# Maximum Likelihood
#   mleStat = 2*((lnL(Full) - lnL(Reduced))
#   Reject H0 if:
#     2-sided:  mleStat > qchisq(1 - alpha, 2)
#     1-sided:  Theta1 > Theta2 and mleStat > qchisq(1 - 2*alpha, 2)

# Constrained Maixumum Likelihood
#   mlecStat = 2*lnL(Full) - lnL(Reduced))
#   Reject H0 if:
#     2-sided:  mlecStat > qchisq(1 - alpha, 1)
#     1-sided:  Theta1 > Theta2 and mlecStat > qchisq(1 - 2*alpha, 1)

# Regression
#   regStat = (b/se(b))^2
#   Reject H0 if:
#     2-sided:  regStat > qchisq(1 - alpha, 1)
#     1-sided:  b < 0 and regStat > qchisq(1 - 2*alpha, 1)

# Cox Proportional Hazards
#   cphStat = (b/se(b))^2
#   Reject H0 if:
#     2-sided:  cphStat > qchisq(1 - alpha, 1)
#     1-sided:  b < 0 and cphStat > qchisq(1 - 2*alpha, 1)

setwd("C:\\Users\\rs62172\\Documents\\PowerSim\\")
data <- read.csv("PowerSimTest.csv", header = TRUE, sep = ",") # sample data
str(data)

# Binomial (based on 2x2 contingency table)
(dataTable <- table(data$Sample, data$Censcode))
(BinTest <- chisq.test(dataTable, correct = FALSE)) # without continuity correction
(BinStat <- BinTest$statistic)
# 2-sided
(BinCritical2 <- qchisq(1 - alpha, 1))
BinStat > BinCritical2
# 1-sided
(P1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2]))
(P2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2]))
P1 > P2
(BinCritical1 <- qchisq(1 - 2*alpha, 1))
BinStat > BinCritical1

# Maximum Likelihood
summary(weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull"))
summary(weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1]))
# 2-sided
(mleCritical2 <- qchisq(1 - alpha, 2))
mleStat > mleCritical2
# 1-sided
(Theta1 <- exp(weibull0$coefficients))
(Theta2 <- exp(weibull1$coefficients))
Theta1 > Theta2
(mleCritical1 <- qchisq(1 - 2*alpha, 2))
mleStat > mleCritical2

# Maximum Likelihood Constrained Test (common Weibull Slope)
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mlecStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1]))
# 2-sided
(mlecCritical2 <- qchisq(1 - alpha, 1))
mlecStat > mlecCritical2
# 1-sided
(Theta1 <- exp(weibullF$coefficients[1]))
(Theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2]))
Theta1 > Theta2
(mlecCritical1 <- qchisq(1 - 2*alpha, 1))
mlecStat > mlecCritical1

# Regression
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
(b1 <- weibullF$coefficients[2])
(regStat <- (b1/sqrt(weibullF$var[2, 2]))^2)
# 2-sided
(regCritical2 <- qchisq(1 - alpha, 1))
regStat > regCritical2
# 1-sided
b1 < 0
(regCritical1 <- qchisq(1 - 2*alpha, 1))
regStat > regCritical1

# Cox Proportional Hazards
summary(coxph <- coxph(Surv(Time, Censcode) ~ Sample, data))
(b1 <- coxph$coefficients)
(cphStat <- (b1/sqrt(coxph$var))^2)
# 2-sided
(cphCritical2 <- qchisq(1 - alpha, 1))
cphStat > cphCritical2
# 1-sided
b1 > 0
(cphCritical1 <- qchisq(1 - 2*alpha, 1))
cphStat > cphCritical1

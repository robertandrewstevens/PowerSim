# Filename:  PowerSimTestV2.R
# Author:    Robert A. Stevens
# Created:   02/05/14
# Modified:  02/08/14
# Purpose:   Check statistical tests for simulation data (using Type I censored data, but tests are the same)

library(survival)

# Summary of Tests, Test Statistics, and Rejection Criteria

# should use 2-sided -> alpha/2 and 1-sided -> alpha
# (change after verifying the results - will be the same if change from alpha = 0.1 -> 0.05)

alpha = 0.20

# Binomial (based on 2x2 contingency table)
#   BinStat = N*(N11*N2. - N21*N1.)^2/(N.1*N.2*N1.*N2.) [without continuity correction]
#   Reject H0 if:
#     2-sided:  BinStat > qchisq(1 - alpha, 1)
#     1-sided:  P1 > P2 and BinStat > qchisq(1 - 2*alpha, 1)

# Maximum Likelihood
#   mleStat = 2*((lnL(Full) - lnL(Reduced))
#   Reject H0 if:
#     2-sided:  mleStat > qchisq(1 - alpha/2, 2)
#     1-sided:  Theta1 > Theta2 and mleStat > qchisq(1 - alpha, 2)

# Constrained Maixumum Likelihood
#   mlecStat = 2*lnL(Full) - lnL(Reduced))
#   Reject H0 if:
#     2-sided:  mlecStat > qchisq(1 - alpha/2, 1)
#     1-sided:  Theta1 > Theta2 and mlecStat > qchisq(1 - alpha, 1)

# Regression
#   regStat = (b/se(b))^2
#   Reject H0 if:
#     2-sided:  regStat > qchisq(1 - alpha/2, 1)
#     1-sided:  b < 0 and regStat > qchisq(1 - alpha, 1)

# Cox Proportional Hazards
#   cphStat = (b/se(b))^2
#   Reject H0 if:
#     2-sided:  cphStat > qchisq(1 - alpha/2, 1)
#     1-sided:  b < 0 and cphStat > qchisq(1 - alpha, 1)

setwd("C:\\Users\\rs62172\\Documents\\PowerSim\\")
data <- read.csv("PowerSimTest.csv", header = TRUE, sep = ",") # sample data
str(data)

# Binomial (based on 2x2 contingency table)
(dataTable <- table(data$Sample, data$Censcode))
(BinTest <- chisq.test(dataTable, correct = FALSE)) # without continuity correction
(BinStat <- BinTest$statistic)
# 2-sided
(BinCritical2 <- qchisq(1 - alpha/2, 1))
BinStat > BinCritical2
# 1-sided
(P1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2]))
(P2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2]))
P1 > P2
(BinCritical1 <- qchisq(1 - alpha, 1))
BinStat > BinCritical1

# Maximum Likelihood
summary(weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull"))
summary(weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1]))
# 2-sided
(mleCritical2 <- qchisq(1 - alpha/2, 2))
mleStat > mleCritical2
# 1-sided
(Theta1 <- exp(weibull0$coefficients))
(Theta2 <- exp(weibull1$coefficients))
Theta1 > Theta2
(mleCritical1 <- qchisq(1 - alpha, 2))
mleStat > mleCritical2

# Maximum Likelihood Constrained Test (common Weibull Slope)
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mlecStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1]))
# 2-sided
(mlecCritical2 <- qchisq(1 - alpha/2, 1))
mlecStat > mlecCritical2
# 1-sided
(Theta1 <- exp(weibullF$coefficients[1]))
(Theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2]))
Theta1 > Theta2
(mlecCritical1 <- qchisq(1 - alpha, 1))
mlecStat > mlecCritical1

# Regression
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
(b1 <- weibullF$coefficients[2])
(regStat <- (b1/sqrt(weibullF$var[2, 2]))^2)
# 2-sided
(regCritical2 <- qchisq(1 - alpha/2, 1))
regStat > regCritical2
# 1-sided
b1 < 0
(regCritical1 <- qchisq(1 - alpha, 1))
regStat > regCritical1

# Cox Proportional Hazards
summary(coxph <- coxph(Surv(Time, Censcode) ~ Sample, data))
(b1 <- coxph$coefficients)
(cphStat <- (b1/sqrt(coxph$var))^2)
# 2-sided
(cphCritical2 <- qchisq(1 - alpha/2, 1))
cphStat > cphCritical2
# 1-sided
b1 > 0
(cphCritical1 <- qchisq(1 - alpha, 1))
cphStat > cphCritical1


# make and test functions for each Stat test

binTest <-  function(Sample, Time, Censcode, alpha) { # Binomial (based on 2x2 contingency table)
  dataTable <- table(data$Sample, data$Censcode)
  binTest <- chisq.test(dataTable, correct = FALSE) # without continuity correction
  binStat <- binTest$statistic
  # 2-sided
  binCritical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(binStat > binCritical2, TRUE, FALSE)
  # 1-sided
  P1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  P2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  binCritical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(P1 > P2 & binStat > binCritical1, TRUE, FALSE)
  data.frame(P1, P2, binStat, binCritical2, decision2, binCritical1, decision1, row.names = NULL)
}

mleTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  mleCritical2 <- qchisq(1 - alpha/2, 2)
  decision2 <- ifelse(mleStat > mleCritical2, TRUE, FALSE)
  # 1-sided
  Theta1 <- exp(weibull0$coefficients)
  Theta2 <- exp(weibull1$coefficients)
  mleCritical1 <- qchisq(1 - alpha, 2)
  decision1 <- ifelse(Theta1 > Theta2 & mleStat > mleCritical2, TRUE, FALSE)
  data.frame(Theta1, Theta2, mleStat, mleCritical2, decision2, mleCritical1, decision1, row.names = NULL)
}

mlcTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  mlcStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  mlcCritical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(mlcStat > mlcCritical2, TRUE, FALSE)
  # 1-sided
  Theta1 <- exp(weibullF$coefficients[1])
  Theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  mlcCritical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(Theta1 > Theta2 &   mlcStat > mlcCritical1, TRUE, FALSE)
  data.frame(Theta1, Theta2, mlcStat, mlcCritical2, decision2, mlcCritical1, decision1, row.names = NULL)
}

regTest <- function(Sample, Time, Censcode, alpha) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  b1 <- weibullF$coefficients[2]
  regStat <- (b1/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  regCritical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(regStat > regCritical2, TRUE, FALSE)
  # 1-sided
  regCritical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(b1 < 0 & regStat > regCritical1, TRUE, FALSE)
  data.frame(b1, regStat, regCritical2, decision2, regCritical1, decision1, row.names = NULL)
}

cphTest <- function(Sample, Time, Censcode, alpha) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  b1 <- coxph$coefficients
  cphStat <- (b1/sqrt(coxph$var))^2
  # 2-sided
  cphCritical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(cphStat > cphCritical2, TRUE, FALSE)
  # 1-sided
  cphCritical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(b1 > 0 & cphStat > cphCritical1, TRUE, FALSE)
  data.frame(b1, cphStat, cphCritical2, decision2, cphCritical1, decision1, row.names = NULL)
}

with(data, binTest(Sample, Time, Censcode, alpha))
with(data, mleTest(Sample, Time, Censcode, alpha))
with(data, mlcTest(Sample, Time, Censcode, alpha))
with(data, regTest(Sample, Time, Censcode, alpha))
with(data, cphTest(Sample, Time, Censcode, alpha))

# commonize the functions, e.g. same names in returned data frame

binTest <-  function(Sample, Time, Censcode, alpha) { # Binomial (based on 2x2 contingency table)
  dataTable <- table(data$Sample, data$Censcode)
  binTest <- chisq.test(dataTable, correct = FALSE) # without continuity correction
  testStat <- binTest$statistic
  # 2-sided
  critical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  p1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  p2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  delta <- p1 - p2
  critical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mleTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - alpha/2, 2)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibull0$coefficients)
  theta2 <- exp(weibull1$coefficients)
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - alpha, 2)
  decision1 <- ifelse(delta > 0 & testStat > critical2, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mlcTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibullF$coefficients[1])
  theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

regTest <- function(Sample, Time, Censcode, alpha) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  delta <- weibullF$coefficients[2]
  testStat <- (delta/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  critical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(delta < 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

cphTest <- function(Sample, Time, Censcode, alpha) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  delta <- coxph$coefficients
  testStat <- (delta/sqrt(coxph$var))^2
  # 2-sided
  critical2 <- qchisq(1 - alpha/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

with(data, binTest(Sample, Time, Censcode, alpha))
with(data, mleTest(Sample, Time, Censcode, alpha))
with(data, mlcTest(Sample, Time, Censcode, alpha))
with(data, regTest(Sample, Time, Censcode, alpha))
with(data, cphTest(Sample, Time, Censcode, alpha))

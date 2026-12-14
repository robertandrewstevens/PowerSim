# Filename:  Simdat1.R
# Author:    Robert A. Stevens
# Created:   01/31/14
# Modified:
# Purpose:   Generate data for simulation with Type I censoring

library(survival)

lifedata <- function(alpha, beta, cdf1, size, testTime) {
  
  alphaVec <- rep(alpha, 2*size)
  betaVec <- rep(beta, 2*size)
  cdf1Vec <- rep(cdf1, 2*size)
  
  cdf2 <- 0.8 # seq(from = cdf1, to = 0.9, by = 0.05)
  cdf2Vec <- rep(cdf2, 2*size)
  
  theta1 <- testTime/((-log(1 - cdf1))^(1/beta))
  theta2 <- testTime/((-log(1 - cdf2))^(1/beta))
  thetaVec <- c(rep(theta1, size), rep(theta2, size))
  
  sizeVec <- rep(size, 2*size)
  indexVec <- rep(1, 2*size)
  sampleVec  <- c(rep(0, size), rep(1, size))
  obsVec  <- rep(seq(1, size, 1), 2)
  
  timeVec1 <- rweibull(size, beta, theta1)
  timeVec2 <- rweibull(size, beta, theta2)
  time1Vec  <- c(timeVec1, timeVec2)
  time2Vec  <- c(timeVec1, timeVec2)
  cens1Vec <- rep(1, 2*size) # initialize to 1
  cens2Vec <- rep(1, 2*size) # initialize to 1
  
  censored1 <- ifelse(time1Vec > testTime, TRUE, FALSE)
  time1Vec[censored1] <- testTime
  cens1Vec[censored1] <- 0
  
  rankVec1 <- rank(timeVec1)
  rankVec2 <- rank(timeVec2)
  rankVec  <- c(rankVec1, rankVec2)
  
  ranktime <- ceiling(cdf1*size)
  cens2time <- timeVec1[which(rankVec1 == ranktime)] # Type II censoring time
  
  censored2 <- ifelse(time2Vec > cens2time, TRUE, FALSE)
  time2Vec[censored2] <- cens2time
  cens2Vec[censored2] <- 0
  
  df <- data.frame(
          alpha = alphaVec,
          beta = betaVec,
          cdf1 = cdf1Vec,
          cdf2 = cdf2Vec,
          theta = thetaVec,
          size = sizeVec,
          index = indexVec,
          sample = sampleVec,
          obs = obsVec,
          time1 = time1Vec,
          cens1 = cens1Vec,
          rank = rankVec,
          time2 = time2Vec,
          cens2 = cens2Vec
          )
}

set.seed(56497)

testData <- lifedata(0.1, 2, 0.4, 15, 100)
testData

# enter sample data
# find R versions of SAS stat tests and check results
# then apply to this data

# try "replicate" function from Bayesian book (Albert) for the overall simulation?

# add Type II censored logic to the same code, so you have the same simulated data with different censoring?
# That is, time1 and censcode1 for time censored; time2 and censcode2 for failure censored data 
# (compare the two approaches with the same simulated data)

alpha = 0.10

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

cphTest <- function(Sample, Time, Censcode) { # Cox Proportional Hazards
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
}


cphTest <- function(Sample, Time, Censcode) { # Cox Proportional Hazards Test
  summary(coxph <- coxph(Surv(Time, Censcode) ~ Sample))
  (b1 <- coxph$coefficients)
  (cphStat <- (b1/sqrt(coxph$var))^2)
  # 2-sided
  (cphCritical2 <- qchisq(1 - alpha/2, 1))
  cphStat > cphCritical2
  decision2 <- ifelse(cphStat > cphCritical2, TRUE, FALSE)
  # 1-sided
  b1 > 0
  (cphCritical1 <- qchisq(1 - alpha, 1))
  decision1 <- ifelse(b1 > 0 & cphStat > cphCritical1, TRUE, FALSE)
  data.frame(b1, cphStat, cphCritical2, decision2, cphCritical1, decision1)
}

with(testData, cphTest(sample, time1, cens1))
with(testData, cphTest(sample, time2, cens2))


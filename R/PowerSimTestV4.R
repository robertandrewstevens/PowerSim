# Filename:  PowerSimTestV2.R
# Author:    Robert A. Stevens
# Created:   02/05/14
# Modified:  02/14/14
# Purpose:   Check statistical tests for simulation data (using Type I censored data, but tests are the same)

library(survival)

# Summary of Tests, Test Statistics, and Rejection Criteria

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

alpha = 0.10

# Binomial (based on 2x2 contingency table)
(dataTable <- table(data$Sample, data$Censcode))
(BinTest <- chisq.test(dataTable, correct = FALSE)) # without continuity correction
(BinStat <- BinTest$statistic)
# 2-sided
(BinCritical2 <- qchisq(1 - alpha, 1)) # qchisq(1 - alpha/2, 1) ?
BinStat > BinCritical2
# 1-sided
(P1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2]))
(P2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2]))
P1 > P2
(BinCritical1 <- qchisq(1 - 2*alpha, 1)) # qchisq(1 - alpha, 1) ?
BinStat > BinCritical1

# Maximum Likelihood
summary(weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull"))
summary(weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1]))
# 2-sided
(mleCritical2 <- qchisq(1 - alpha, 2)) # qchisq(1 - alpha/2, 2) ?
mleStat > mleCritical2
# 1-sided
(Theta1 <- exp(weibull0$coefficients))
(Theta2 <- exp(weibull1$coefficients))
Theta1 > Theta2
(mleCritical1 <- qchisq(1 - 2*alpha, 2)) # qchisq(1 - alpha, 2) ?
mleStat > mleCritical2

# Maximum Likelihood Constrained Test (common Weibull Slope)
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
summary(weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))
(mlecStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1]))
# 2-sided
(mlecCritical2 <- qchisq(1 - alpha, 1)) # qchisq(1 - alpha/2, 1) ?
mlecStat > mlecCritical2
# 1-sided
(Theta1 <- exp(weibullF$coefficients[1]))
(Theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2]))
Theta1 > Theta2
(mlecCritical1 <- qchisq(1 - 2*alpha, 1)) # qchisq(1 - alpha, 1) ?
mlecStat > mlecCritical1

# Regression
summary(weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))
(b1 <- weibullF$coefficients[2])
(regStat <- (b1/sqrt(weibullF$var[2, 2]))^2)
# 2-sided
(regCritical2 <- qchisq(1 - alpha, 1)) # qchisq(1 - alpha/2, 1) ?
regStat > regCritical2
# 1-sided
b1 < 0
(regCritical1 <- qchisq(1 - 2*alpha, 1)) # qchisq(1 - alpha, 1) ?
regStat > regCritical1

# Cox Proportional Hazards
summary(coxph <- coxph(Surv(Time, Censcode) ~ Sample, data))
(b1 <- coxph$coefficients)
(cphStat <- (b1/sqrt(coxph$var))^2)
# 2-sided
(cphCritical2 <- qchisq(1 - alpha, 1)) # qchisq(1 - alpha/2, 1) ?
cphStat > cphCritical2
# 1-sided
b1 > 0
(cphCritical1 <- qchisq(1 - 2*alpha, 1)) # qchisq(1 - alpha, 1) ?
cphStat > cphCritical1

# make and test functions for each Stat test

binTest <-  function(Sample, Time, Censcode, alpha) { # Binomial (based on 2x2 contingency table)
  dataTable <- table(data$Sample, data$Censcode)
  binTest <- chisq.test(dataTable, correct = FALSE) # without continuity correction
  binStat <- binTest$statistic
  # 2-sided
  binCritical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(binStat > binCritical2, TRUE, FALSE)
  # 1-sided
  P1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  P2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  binCritical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(P1 > P2 & binStat > binCritical1, TRUE, FALSE)
  data.frame(P1, P2, binStat, binCritical2, decision2, binCritical1, decision1, row.names = NULL)
}

mleTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  mleCritical2 <- qchisq(1 - alpha, 2)
  decision2 <- ifelse(mleStat > mleCritical2, TRUE, FALSE)
  # 1-sided
  Theta1 <- exp(weibull0$coefficients)
  Theta2 <- exp(weibull1$coefficients)
  mleCritical1 <- qchisq(1 - 2*alpha, 2)
  decision1 <- ifelse(Theta1 > Theta2 & mleStat > mleCritical2, TRUE, FALSE)
  data.frame(Theta1, Theta2, mleStat, mleCritical2, decision2, mleCritical1, decision1, row.names = NULL)
}

mlcTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  mlcStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  mlcCritical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(mlcStat > mlcCritical2, TRUE, FALSE)
  # 1-sided
  Theta1 <- exp(weibullF$coefficients[1])
  Theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  mlcCritical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(Theta1 > Theta2 &   mlcStat > mlcCritical1, TRUE, FALSE)
  data.frame(Theta1, Theta2, mlcStat, mlcCritical2, decision2, mlcCritical1, decision1, row.names = NULL)
}

regTest <- function(Sample, Time, Censcode, alpha) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  b1 <- weibullF$coefficients[2]
  regStat <- (b1/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  regCritical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(regStat > regCritical2, TRUE, FALSE)
  # 1-sided
  regCritical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(b1 < 0 & regStat > regCritical1, TRUE, FALSE)
  data.frame(b1, regStat, regCritical2, decision2, regCritical1, decision1, row.names = NULL)
}

cphTest <- function(Sample, Time, Censcode, alpha) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  b1 <- coxph$coefficients
  cphStat <- (b1/sqrt(coxph$var))^2
  # 2-sided
  cphCritical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(cphStat > cphCritical2, TRUE, FALSE)
  # 1-sided
  cphCritical1 <- qchisq(1 - 2*alpha, 1)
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
  critical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  p1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  p2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  delta <- p1 - p2
  critical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mleTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - alpha, 2)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibull0$coefficients)
  theta2 <- exp(weibull1$coefficients)
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - 2*alpha, 2)
  decision1 <- ifelse(delta > 0 & testStat > critical2, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mlcTest <-  function(Sample, Time, Censcode, alpha) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibullF$coefficients[1])
  theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

regTest <- function(Sample, Time, Censcode, alpha) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
  delta <- weibullF$coefficients[2]
  testStat <- (delta/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  critical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(delta < 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

cphTest <- function(Sample, Time, Censcode, alpha) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  delta <- coxph$coefficients
  testStat <- (delta/sqrt(coxph$var))^2
  # 2-sided
  critical2 <- qchisq(1 - alpha, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - 2*alpha, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

with(data, binTest(Sample, Time, Censcode, alpha))
with(data, mleTest(Sample, Time, Censcode, alpha))
with(data, mlcTest(Sample, Time, Censcode, alpha))
with(data, regTest(Sample, Time, Censcode, alpha))
with(data, cphTest(Sample, Time, Censcode, alpha))

# only need "decision1" and "decision2" returned from the function,
# with TRUE = 1 and FALSE = 0

binTest <-  function(Sample, Time, Censcode, a) { # Binomial (based on 2x2 contingency table)
  dataTable <- table(Sample, Censcode)
  binTest <- chisq.test(dataTable, correct = FALSE) # without continuity correction
  testStat <- binTest$statistic
  # 2-sided
  critical2 <- qchisq(1 - a, 1) # qchisq(1 - a/2, 1)?
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  p1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  p2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  delta <- p1 - p2
  critical1 <- qchisq(1 - 2*a, 1) # qchisq(1 - a, 1)?
  decision1 <- ifelse(delta > 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

mleTest <-  function(Sample, Time, Censcode, a) { # Maximum Likelihood
  data <- data.frame(Sample, Time, Censcode)
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - a, 2) # qchisq(1 - a/2, 2) ?
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  theta1 <- exp(weibull0$coefficients)
  theta2 <- exp(weibull1$coefficients)
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - 2*a, 2) # qchisq(1 - a, 2) ?
  decision1 <- ifelse(delta > 0 & testStat > critical2, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

mlcTest <-  function(Sample, Time, Censcode, a) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, dist = "weibull")
  testStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - a, 1) # qchisq(1 - a/2, 1) ?
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  theta1 <- exp(weibullF$coefficients[1])
  theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - 2*a, 1) # qchisq(1 - a, 1) ?
  decision1 <- ifelse(delta > 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

regTest <- function(Sample, Time, Censcode, a) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  delta <- weibullF$coefficients[2]
  testStat <- (delta/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  critical2 <- qchisq(1 - a, 1) # qchisq(1 - a/2, 1) ?
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  critical1 <- qchisq(1 - 2*a, 1) # qchisq(1 - a, 1) ?
  decision1 <- ifelse(delta < 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

cphTest <- function(Sample, Time, Censcode, a) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  delta <- coxph$coefficients
  testStat <- (delta/sqrt(coxph$var))^2
  # 2-sided
  critical2 <- qchisq(1 - a, 1) # qchisq(1 - a/2, 1) ?
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  critical1 <- qchisq(1 - 2*a, 1) # qchisq(1 - a, 1) ?
  decision1 <- ifelse(delta > 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

with(data, binTest(Sample, Time, Censcode, alpha))
with(data, mleTest(Sample, Time, Censcode, alpha))
with(data, mlcTest(Sample, Time, Censcode, alpha))
with(data, regTest(Sample, Time, Censcode, alpha))
with(data, cphTest(Sample, Time, Censcode, alpha))

# Function to generate random values from Weibull distribution and censor them

lifedata <- function(alpha, beta, cdf1, cdf2, size, testTime) {
  
  #alphaVec <- rep(alpha, 2*size)
  #betaVec <- rep(beta, 2*size)
  #cdf1Vec <- rep(cdf1, 2*size)
  #cdf2Vec <- rep(cdf2, 2*size)
  
  theta1 <- testTime/((-log(1 - cdf1))^(1/beta))
  theta2 <- testTime/((-log(1 - cdf2))^(1/beta))
  #thetaVec <- c(rep(theta1, size), rep(theta2, size))
  
  #sizeVec <- rep(size, 2*size)
  #indexVec <- rep(1, 2*size)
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
    #alpha = alphaVec,
    #beta = betaVec,
    #cdf1 = cdf1Vec,
    #cdf2 = cdf2Vec,
    #theta = thetaVec,
    #size = sizeVec,
    #index = indexVec,
    sample = sampleVec,
    obs = obsVec,
    time1 = time1Vec,
    cens1 = cens1Vec,
    rank = rankVec,
    time2 = time2Vec,
    cens2 = cens2Vec
  )
}

# Now ready for the simulation - try 500 to start

set.seed(56497)
CDF1 <- 0.4
nSim <- 500
slope <- 2
sampleSize <- 15
tTime <- 100
Alpha <- 0.1

CDF2 <- seq(CDF1, 0.9, 0.05)
simSize <- length(CDF2)*nSim

results <- data.frame(
  Alpha = rep(Alpha, simSize),
  Slope = rep(slope, simSize),
  CDF1 = rep(CDF1, simSize),
  CDF2 = rep(CDF2, nSim),
  samples = rep(sampleSize, nSim),
  tTime = rep(tTime, simSize),
  bin11 = rep(0, simSize),
  bin12 = rep(0, simSize),
  bin21 = rep(0, simSize),
  bin22 = rep(0, simSize),
  mle11 = rep(0, simSize),
  mle12 = rep(0, simSize),
  mle21 = rep(0, simSize),
  mle22 = rep(0, simSize),
  mlc11 = rep(0, simSize),
  mlc12 = rep(0, simSize),
  mlc21 = rep(0, simSize),
  mlc22 = rep(0, simSize),
  reg11 = rep(0, simSize),
  reg12 = rep(0, simSize),
  reg21 = rep(0, simSize),
  reg22 = rep(0, simSize),
  cph11 = rep(0, simSize),
  cph12 = rep(0, simSize),
  cph21 = rep(0, simSize),
  cph22 = rep(0, simSize)
)

# Would like to find a way to do this without a "for" loop and
# using data frame column names, not numbers

for(i in seq(1:simSize)) {
  testData <- with(results[i, ], lifedata(Alpha, Slope, CDF1, CDF2, samples, tTime))
  results[i,  7] <- with(testData, binTest(sample, time1, cens1, Alpha))$decision1
  results[i,  8] <- with(testData, binTest(sample, time1, cens1, Alpha))$decision2
  results[i,  9] <- with(testData, binTest(sample, time2, cens2, Alpha))$decision1
  results[i, 10] <- with(testData, binTest(sample, time2, cens2, Alpha))$decision2
  
  results[i, 11] <- with(testData, mleTest(sample, time1, cens1, Alpha))$decision1
  results[i, 12] <- with(testData, mleTest(sample, time1, cens1, Alpha))$decision2
  results[i, 13] <- with(testData, mleTest(sample, time2, cens2, Alpha))$decision1
  results[i, 14] <- with(testData, mleTest(sample, time2, cens2, Alpha))$decision2
  
  results[i, 15] <- with(testData, mlcTest(sample, time1, cens1, Alpha))$decision1
  results[i, 16] <- with(testData, mlcTest(sample, time1, cens1, Alpha))$decision2
  results[i, 17] <- with(testData, mlcTest(sample, time2, cens2, Alpha))$decision1
  results[i, 18] <- with(testData, mlcTest(sample, time2, cens2, Alpha))$decision2
  
  results[i, 19] <- with(testData, regTest(sample, time1, cens1, Alpha))$decision1
  results[i, 20] <- with(testData, regTest(sample, time1, cens1, Alpha))$decision2
  results[i, 21] <- with(testData, regTest(sample, time2, cens2, Alpha))$decision1
  results[i, 22] <- with(testData, regTest(sample, time2, cens2, Alpha))$decision2
  
  results[i, 23] <- with(testData, cphTest(sample, time1, cens1, Alpha))$decision1
  results[i, 24] <- with(testData, cphTest(sample, time1, cens1, Alpha))$decision2
  results[i, 25] <- with(testData, cphTest(sample, time2, cens2, Alpha))$decision1
  results[i, 26] <- with(testData, cphTest(sample, time2, cens2, Alpha))$decision2
}

str(results)

plot1Test <- function(simData, simVar) {
  Var <- simData[[simVar]]
  testAgg <- aggregate(Var ~ CDF2, simData, mean)
  require(ggplot2)
  ggplot(testAgg, aes(y = Var, x = CDF2)) +
    geom_smooth(method = loess, se = FALSE) +
    scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
    scale_y_continuous(breaks = seq(0.0, 1.0, 0.10), limits = c(0,1)) +
    labs(y = paste("Mean", simVar))
}

plot1Test(results, "bin11")
plot1Test(results, "bin12")
plot1Test(results, "bin21")
plot1Test(results, "bin22")

plot1Test(results, "mle11")
plot1Test(results, "mle12")
plot1Test(results, "mle21")
plot1Test(results, "mle22")

plot1Test(results, "mlc11")
plot1Test(results, "mlc12")
plot1Test(results, "mlc21")
plot1Test(results, "mlc22")

plot1Test(results, "reg11")
plot1Test(results, "reg12")
plot1Test(results, "reg21")
plot1Test(results, "reg22")

plot1Test(results, "cph11")
plot1Test(results, "cph12")
plot1Test(results, "cph21")
plot1Test(results, "cph22")

# Combine/stack variables to show combinations of lines on the same plots
# For each of the 5 tests
#   Type I, 1-sided (11)
#   Type I, 2-sided (12)
#   Type II, 1-sided (21)
#   Type II, 2-sided (22)
# Then for each Type and side combination (4), show 5 tests together

plotNTests <- function(simData, plotTitle, plotVars) {
  require(ggplot2) # for "gglot"
  require(reshape2) # for "melt"
  # id.vars = all the variables to keep but not split apart on
  # measure.vars = source columns
  # variable.name = name of the destination column that will identify the original
  # column that the measurement came from
  # value.name = value of variable.name
  plotData <- melt(simData,
                   id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                   measure.vars = plotVars,
                   variable.name = "Test",
                   value.name = "Reject")
  testAgg <- aggregate(Reject ~ Test + CDF2, plotData, mean)
  ggplot(testAgg, aes(y = Reject, x = CDF2, color = Test)) + 
    geom_smooth(data = testAgg, method = loess, se = FALSE) +
    scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
    scale_y_continuous(breaks = seq(0.0, 1.0, 0.10), limits = c(0, 1)) +
    labs(title = plotTitle, x = "Sample 2 Failure Proportion", y = "Probability Reject")
}

plotTitle <- "Binomial Test Power Comparison"
plotVars <- c("bin11", "bin12", "bin21", "bin22")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "MLE Test Power Comparison"
plotVars <- c("mle11", "mle12", "mle21", "mle22")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "MLE Constrained Test Power Comparison" 
plotVars <- c("mlc11", "mlc12", "mlc21", "mlc22")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "Regression Power Comparison"
plotVars <- c("reg11", "reg12", "reg21", "reg22")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "Cox Proportional Hazards Power Comparison"
plotVars <- c("cph11", "cph12", "cph21", "cph22")
plotNTests(results, plotTitle, plotVars)                         

plotTitle <- "Type I Censored, 1-sided Test Power Comparison"
plotVars <- c("bin11", "mle11", "mlc11", "reg11", "cph11")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "Type I Censored, 2-sided Test Power Comparison"
plotVars <- c("bin12", "mle12", "mlc12", "reg12", "cph12")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "Type II Censored, 1-sided Test Power Comparison"
plotVars <- c("bin21", "mle21", "mlc21", "reg21", "cph21")
plotNTests(results, plotTitle, plotVars)

plotTitle <- "Type II Censored, 2-sided Test Power Comparison"
plotVars <- c("bin22", "mle22", "mlc22", "reg22", "cph22")
plotNTests(results, plotTitle, plotVars)


rm(list = ls()) # optional - remove objects to save space and make sure old variables are not used
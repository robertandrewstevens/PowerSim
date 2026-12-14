# Filename:  Simdat1.R
# Author:    Robert A. Stevens
# Created:   01/31/14
# Modified:
# Purpose:   Generate data for simulation with Type I censoring

library(survival)

lifedata <- function(alpha, beta, cdf1, cdf2, size, testTime) {
  
  alphaVec <- rep(alpha, 2*size)
  betaVec <- rep(beta, 2*size)
  cdf1Vec <- rep(cdf1, 2*size)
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

Alpha = 0.10 # be careful "alpha" is inside the data frame (remove it?)

binTest <-  function(Sample, Time, Censcode, a) { # Binomial (based on 2x2 contingency table)
  dataTable <- table(Sample, Censcode)
  binTest <- chisq.test(dataTable, correct = FALSE) # without continuity correction
  testStat <- binTest$statistic
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  p1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  p2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  delta <- p1 - p2
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mleTest <-  function(Sample, Time, Censcode, a) { # Maximum Likelihood
  data <- data.frame(Sample, Time, Censcode)
  weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
  weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
  testStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - a/2, 2)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibull0$coefficients)
  theta2 <- exp(weibull1$coefficients)
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - a, 2)
  decision1 <- ifelse(delta > 0 & testStat > critical2, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

mlcTest <-  function(Sample, Time, Censcode, a) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, dist = "weibull")
  testStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  theta1 <- exp(weibullF$coefficients[1])
  theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

regTest <- function(Sample, Time, Censcode, a) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  delta <- weibullF$coefficients[2]
  testStat <- (delta/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta < 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

cphTest <- function(Sample, Time, Censcode, a) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  delta <- coxph$coefficients
  testStat <- (delta/sqrt(coxph$var))^2
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, TRUE, FALSE)
  # 1-sided
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, TRUE, FALSE)
  data.frame(delta, testStat, critical2, decision2, critical1, decision1, row.names = NULL)
}

with(testData, binTest(sample, time1, cens1, Alpha))
with(testData, binTest(sample, time2, cens2, Alpha)) # no difference for Type I & II?
with(testData, mleTest(sample, time1, cens1, Alpha))
with(testData, mleTest(sample, time2, cens2, Alpha))
with(testData, mlcTest(sample, time1, cens1, Alpha))
with(testData, mlcTest(sample, time2, cens2, Alpha))
with(testData, regTest(sample, time1, cens1, Alpha))
with(testData, regTest(sample, time2, cens2, Alpha))
with(testData, cphTest(sample, time1, cens1, Alpha))
with(testData, cphTest(sample, time2, cens2, Alpha)) # no difference for Type I & II?

CDF1 <- 0.4
Nsim <- 1
Slope <- 2
CDF1 <- 0.4
Samples <- 15
testTime <- 100

results <- data.frame(
  bin1 = numeric(0), 
  bin2 = numeric(0),  
  mle1 = numeric(0), 
  mle2 = numeric(0), 
  mlc1 = numeric(0), 
  mlc2 = numeric(0), 
  reg1 = numeric(0), 
  reg2 = numeric(0), 
  cph1 = numeric(0), 
  cph2 = numeric(0))
results

#for(CDF2 in seq(CDF1, 0.9, 0.05)) {
for(CDF2 in CDF1) {
  for(i in c(1:Nsim))
    testData <- lifedata(Alpha, Slope, CDF1, CDF2, Samples, testTime)
    results$bin1 <- with(testData, binTest(sample, time1, cens1, Alpha))[4]
    results$bin2 <- with(testData, binTest(sample, time2, cens2, Alpha))[4] 
    results$mle1 <- with(testData, mleTest(sample, time1, cens1, Alpha))[4]
    results$mle2 <- with(testData, mleTest(sample, time2, cens2, Alpha))[4]
    results$mlc1 <- with(testData, mlcTest(sample, time1, cens1, Alpha))[4]
    results$mlc2 <- with(testData, mlcTest(sample, time2, cens2, Alpha))[4]
    results$reg1 <- with(testData, regTest(sample, time1, cens1, Alpha))[4]
    results$reg2 <- with(testData, regTest(sample, time2, cens2, Alpha))[4]
    results$cph1 <- with(testData, cphTest(sample, time1, cens1, Alpha))[4]
    results$cph2 <- with(testData, cphTest(sample, time2, cens2, Alpha))[4] 
    if(i == 1) {
      
    }
}

data <- lifedata(Alpha, Slope, CDF1, CDF2, Samples, testTime)
data

results
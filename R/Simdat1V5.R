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

testData <- lifedata(0.1, 2, 0.4, 0.4, 15, 100)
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
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  p1 <- dataTable[1, 1]/(dataTable[1, 1] + dataTable[1, 2])
  p2 <- dataTable[2, 1]/(dataTable[2, 1] + dataTable[2, 2])
  delta <- p1 - p2
  critical1 <- qchisq(1 - a, 1)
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
  critical2 <- qchisq(1 - a/2, 2)
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  theta1 <- exp(weibull0$coefficients)
  theta2 <- exp(weibull1$coefficients)
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - a, 2)
  decision1 <- ifelse(delta > 0 & testStat > critical2, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

mlcTest <-  function(Sample, Time, Censcode, a) { # Maximum Likelihood Constrained Test (common Weibull Slope)
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  weibullR <- survreg(Surv(Time, Censcode) ~ 1, dist = "weibull")
  testStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1])
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  theta1 <- exp(weibullF$coefficients[1])
  theta2 <- exp(weibullF$coefficients[1] + weibullF$coefficients[2])
  delta <- theta1 - theta2
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

regTest <- function(Sample, Time, Censcode, a) { # Regression Test
  weibullF <- survreg(Surv(Time, Censcode) ~ Sample, dist = "weibull")
  delta <- weibullF$coefficients[2]
  testStat <- (delta/sqrt(weibullF$var[2, 2]))^2
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta < 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

cphTest <- function(Sample, Time, Censcode, a) { # Cox Proportional Hazards Test
  coxph <- coxph(Surv(Time, Censcode) ~ Sample)
  delta <- coxph$coefficients
  testStat <- (delta/sqrt(coxph$var))^2
  # 2-sided
  critical2 <- qchisq(1 - a/2, 1)
  decision2 <- ifelse(testStat > critical2, 1, 0)
  # 1-sided
  critical1 <- qchisq(1 - a, 1)
  decision1 <- ifelse(delta > 0 & testStat > critical1, 1, 0)
  return(list("decision1" = decision1, "decision2" = decision2))
}

with(testData, binTest(sample, time1, cens1, Alpha))
with(testData, binTest(sample, time2, cens2, Alpha)) 
with(testData, mleTest(sample, time1, cens1, Alpha))
with(testData, mleTest(sample, time2, cens2, Alpha))
with(testData, mlcTest(sample, time1, cens1, Alpha))
with(testData, mlcTest(sample, time2, cens2, Alpha))
with(testData, regTest(sample, time1, cens1, Alpha))
with(testData, regTest(sample, time2, cens2, Alpha))
with(testData, cphTest(sample, time1, cens1, Alpha))
with(testData, cphTest(sample, time2, cens2, Alpha))

CDF1 <- 0.4
nSim <- 500
slope <- 2
sampleSize <- 15
tTime <- 100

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
#results

nSim
simSize
dim(results)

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
head(results)

library(ggplot2)

# write a function to do this??? (might not use them anyway)

qplot(CDF2, bin11, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, bin12, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, bin21, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, bin22, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mle11, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mle12, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mle21, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mle22, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mlc11, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mlc12, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mlc21, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, mlc22, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, reg11, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, reg12, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, reg21, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, reg22, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, cph11, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, cph12, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, cph21, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 

qplot(CDF2, cph22, data = results, geom = c("point", "smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1)) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) 


# combine/stack variables to show combinations of lines on the same plots - for each of the 5 tests
# Type I, 1-sided
# Type I, 2-sided
# Type II, 1-sided
# Type II, 2-sided
# then for each Type and side combination (4), show 5 tests


library(reshape2)

names(results)

binPlotData <- melt(results,
                # ID variables - all the variables to keep but not split apart on
                id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                # The source columns
                measure.vars = c("bin11", "bin12", "bin21", "bin22"),
                # Name of the destination column that will identify the original
                # column that the measurement came from
                variable.name = "Test",
                value.name = "Reject"
)

qplot(CDF2, Reject, data = binPlotData, geom = "smooth", ylim = c(0, 1), color=Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Binomial Test Power Comparison",
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

mlePlotData <- melt(results,
                    # ID variables - all the variables to keep but not split apart on
                    id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                    # The source columns
                    measure.vars = c("mle11", "mle12", "mle21", "mle22"),
                    # Name of the destination column that will identify the original
                    # column that the measurement came from
                    variable.name = "Test",
                    value.name = "Reject"
)

qplot(CDF2, Reject, data = mlePlotData, geom = "smooth", ylim = c(0, 1), color=Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "MLE Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

mlcPlotData <- melt(results,
                    # ID variables - all the variables to keep but not split apart on
                    id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                    # The source columns
                    measure.vars = c("mlc11", "mlc12", "mlc21", "mlc22"),
                    # Name of the destination column that will identify the original
                    # column that the measurement came from
                    variable.name = "Test",
                    value.name = "Reject"
)

qplot(CDF2, Reject, data = mlcPlotData, geom = "smooth", ylim = c(0, 1), color=Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "MLE Constrained Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

regPlotData <- melt(results,
                    # ID variables - all the variables to keep but not split apart on
                    id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                    # The source columns
                    measure.vars = c("reg11", "reg12", "reg21", "reg22"),
                    # Name of the destination column that will identify the original
                    # column that the measurement came from
                    variable.name = "Test",
                    value.name = "Reject"
)

qplot(CDF2, Reject, data = regPlotData, geom = "smooth", ylim = c(0, 1), color=Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Regression Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

cphPlotData <- melt(results,
                    # ID variables - all the variables to keep but not split apart on
                    id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                    # The source columns
                    measure.vars = c("cph11", "cph12", "cph21", "cph22"),
                    # Name of the destination column that will identify the original
                    # column that the measurement came from
                    variable.name = "Test",
                    value.name = "Reject"
)

qplot(CDF2, Reject, data = cphPlotData, geom = "smooth", ylim = c(0, 1), color=Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Cox Proportional Hazards Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")


test11PlotData <- melt(results,
                    # ID variables - all the variables to keep but not split apart on
                    id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                    # The source columns
                    measure.vars = c("bin11", "mle11", "mlc11", "reg11", "cph11"),
                    # Name of the destination column that will identify the original
                    # column that the measurement came from
                    variable.name = "Test",
                    value.name = "Reject"
)

qplot(CDF2, Reject, data = test11PlotData, geom = c("smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1), color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Type I Censored, 1-sided Test Power Comparison", 
     x = "Sample 2 Failure Proportion", y = "Probability Reject")

test12PlotData <- melt(results,
                       # ID variables - all the variables to keep but not split apart on
                       id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                       # The source columns
                       measure.vars = c("bin12", "mle12", "mlc12", "reg12", "cph12"),
                       # Name of the destination column that will identify the original
                       # column that the measurement came from
                       variable.name = "Test",
                       value.name = "Reject"
)

qplot(CDF2, Reject, data = test12PlotData, geom = c("smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1), color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Type I Censored, 2-sided Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

test21PlotData <- melt(results,
                       # ID variables - all the variables to keep but not split apart on
                       id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                       # The source columns
                       measure.vars = c("bin21", "mle21", "mlc21", "reg21", "cph21"),
                       # Name of the destination column that will identify the original
                       # column that the measurement came from
                       variable.name = "Test",
                       value.name = "Reject"
)

qplot(CDF2, Reject, data = test21PlotData, geom = c("smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1), color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Type II Censored, 1-sided Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

test22PlotData <- melt(results,
                       # ID variables - all the variables to keep but not split apart on
                       id.vars = c("Alpha", "Slope", "CDF1", "CDF2", "samples"),
                       # The source columns
                       measure.vars = c("bin22", "mle22", "mlc22", "reg22", "cph22"),
                       # Name of the destination column that will identify the original
                       # column that the measurement came from
                       variable.name = "Test",
                       value.name = "Reject"
)

qplot(CDF2, Reject, data = test22PlotData, geom = c("smooth"), alpha = I(2/nSim), 
      ylim = c(0, 1), color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10)) +
  labs(title = "Type II Censored, 2-sided Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

qplot(CDF2, Reject, data = test22PlotData, geom = c("smooth"), alpha = I(2/nSim), 
     color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10), limits = c(0, 1)) +
  labs(title = "Type II Censored, 2-sided Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

qplot(CDF2, Reject, data = test22PlotData, geom = "smooth", alpha = I(2/nSim), 
      color = Test) +
  scale_x_continuous(breaks = seq(0.4, 0.9, 0.10)) +
  scale_y_continuous(breaks = seq(0.0, 1.0, 0.10), limits = c(0, 1)) +
  labs(title = "Type II Censored, 2-sided Test Power Comparison", 
       x = "Sample 2 Failure Proportion", y = "Probability Reject")

plotTitle <- "Type II Censored, 2-sided Test Power Comparison"
plotVars <- 
# Filename:  Simdat1.R
# Author:    Robert A. Stevens
# Created:   01/31/14
# Modified:
# Purpose:   Generate data for simulation with Type I censoring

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
  timeVec  <- c(timeVec1, timeVec2)
  censcodeVec <- rep(1, 2*size)
  
  censored <- ifelse(timeVec > testTime, TRUE, FALSE)
  timeVec[censored] <- testTime
  censcodeVec[censored] <- 0
  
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
          time = timeVec,
          censcode = censcodeVec
          )
}

set.seed(56497)

testData <- lifedata(0.1, 2, 0.4, 15, 100)
testData

# enter sample data
# find R versions of SAS stat tests and check results
# then apply to this data

# try "replicate" function from Bayesian book (Albert) for the overall simulation


# add Type II censored logic to the same code, so you have the same simulated data with different censoring?
# That is, time1 and censcode1 for time censored; time2 and censcode2 for failure censored data 
# (compare the two approaches with the same simulated data)

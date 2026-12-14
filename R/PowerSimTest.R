# Filename:  PowerSimTest.R
# Author:    Robert A. Stevens
# Created:   02/05/14
# Modified:  02/08/14
# Purpose:   Check statistical tests for simulation data (using Type I censoring data, but tests are the same)

# Summary of Tests, Test Statistic and Rejection Criteria

# should use 2-sided -> alpha/2 and 1-sided -> alpha (change after verifying the results)

# Binomial
#   BinStat = N*(N11*N2. - N21*N1.)^2/(N.1*N.2*N1.*N2.)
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
table(data$Sample, data$Censcode)

# find R versions of SAS stat tests and check results

# http://ww2.coastal.edu/kingw/statistics/R-tutorials/proport.html
prop.test(x = c(128, 170), n = c(428, 682), alternative = "two.sided", conf.level = 0.99)

with(data, prop.test(x = c(sum(Censcode[Sample == 0]) , sum(Censcode[Sample == 1])), 
                     n = c(length(Sample[Sample == 0]) , length(Sample[Sample == 1])), 
                     alternative = "two.sided", conf.level = 0.90))
# result matches "Fisher's Exact Test (2-Tail)"

# http://ww2.coastal.edu/kingw/statistics/R-tutorials/independ.html
row1 = c(91, 90, 51)                   # or col1 = c(91,150,109)
row2 = c(150, 200, 155)                # and col2 = c(90,200,198)
row3 = c(109, 198, 172)                # and col3 = c(51,155,172)
data.table = rbind(row1, row2, row3)   # and data.table = cbind(col1,col2,col3)
data.table
chisq.test(data.table)

dataTable <- table(data$Sample, data$Censcode)
chisq.test(dataTable)
chisq.test(dataTable, correct = FALSE)
# matches the SAS results!


# Try Cox Proportional Hazards

library(survival)
coxph(Surv(Time, Censcode) ~ Sample, data)
summary(coxph(Surv(Time, Censcode) ~ Sample, data))

# Try survreg

survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
summary(survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull"))

summary(survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull"))
summary(survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull"))
summary(survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull"))

WeibullFul <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
WeibullRed <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
anova(WeibullRed, WeibullFul)

weibull0 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 0, ], dist = "weibull")
weibull1 <- survreg(Surv(Time, Censcode) ~ 1, data[data$Sample == 1, ], dist = "weibull")
weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")

weibull0$loglik
weibull1$loglik
weibullR$loglik

mleStat <- 2*((weibull0$loglik[1] + weibull1$loglik[1]) - weibullR$loglik[1])
mleStat # matches SAS results!
pchisq(mleStat, 2)
qchisq(0.9, 2)
qchisq(0.9, 2) > mleStat
# 1-sided
alpha <- 0.1
qchisq(1- 2*alpha, 2)
qchisq(1- 2*alpha, 2) > mleStat

# Maximum Likelihood Constrained Test (common Weibull Slope)
weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
summary(weibullF)
weibullF$loglik[1]
weibullF$loglik[2]
weibullR <- survreg(Surv(Time, Censcode) ~ 1, data, dist = "weibull")
summary(weibullR)
weibullR$loglik[1]
mleStat <- 2*(weibullF$loglik[2] - weibullR$loglik[1]) # matches SAS results!
mleStat # matches SAS results!

qchisq(1 - alpha, 1)
qchisq(1 - alpha, 1) > mleStat
qchisq(1- 2*alpha, 1)
qchisq(1- 2*alpha, 1) > mleStat

# Regression Test
weibullF <- survreg(Surv(Time, Censcode) ~ Sample, data, dist = "weibull")
summary(weibullF)
names(weibullF)
weibullF$coefficients[2] # matches SAS results!
sqrt(weibullF$var[2, 2]) # matches SAS results!
regStat <- (weibullF$coefficients[2]/sqrt(weibullF$var[2, 2]))^2
regStat # very close (good enough?  rounding error?)

alpha = 0.10
# 2-sided
qchisq(1 - alpha, 1)
qchisq(1 - alpha, 1) > regStat
# 1-sided
qchisq(1- 2*alpha, 1)
qchisq(1- 2*alpha, 1) > regStat
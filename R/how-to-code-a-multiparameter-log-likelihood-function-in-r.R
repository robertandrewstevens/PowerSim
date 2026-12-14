# How to code a multiparameter log-likelihood function in R
# http://stackoverflow.com/questions/20786249/how-to-code-a-multiparameter-log-likelihood-function-in-r

LL.reduced.exact <- function(par, data){
  sum(log(dweibull(data, shape= par[1], scale = par[2])))
}

LL.reduced.interval.censored <- function(par, data.lower, data.upper) {
  sum(log((1 - pweibull(data.lower, par[1], par[2])) - (1 - pweibull(data.upper, par[1], par[2]))))
}

# n (sample size) = 500
# sim (number of simulations) = 1000
# alpha  = .05
# Parameters of Weibull distributions: 
#group 1: a1=1, b1=20
#group 2: a2=1*1.5 b2=b1

n <- 500
sim <- 1000
alpha <- 0.05
a1 <- 1
b1 <- 20
a2 <- a1*1.5
b2 <- b1
#OR: a1=1, b1=20, a2=a1*1.5, b2=b1*0.5 

# the main question is how to build this log-likelihood model, when a1!=a2, and b1=b2
# (or a1!=a2, and b1!=b2)
LL.full <- ????? 
LL.reduced <- function(par, data) {
  sum(log(dweibull(data, shape = par[1], scale = par[2])))
}

LR.test<-function(red,full,df) {
  lrt<-(-2)*(red-full)
  pvalue<-1-pchisq(lrt,df)
  return(data.frame(lrt,pvalue))
}

rejections <- NULL

for (i in 1:sim) {
  
  RV1 <- rweibull (n, a1, b1)
  RV2 <- rweibull (n, a2, b2)
  RV.Total <- c(RV1, RV2)
  
  par.start <- c(1, 15)
  
  mle.full <- ????????????  
  mle.reduced <- optim(par.start, LL, data=RV.Total, control=list(fnscale=-1))
  
  LL.full<-????? 
  LL.reduced<-mle.reduced$value
  
  LRT<-LR.test(LL.reduced, LL.full, 1)
  
  rejections1<-ifelse(LRT$pvalue<alpha,1,0)
  rejections<-c(rejections, rejections1)
}

table(rejections)
sum(table(rejections)[[2]])/sim   # estimated power



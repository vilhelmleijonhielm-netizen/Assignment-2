#Estimator 1
#creates function
olsFun <- function(data){
#Extract the first column to get a vector of only y
y <- data[, 1]
#Extract the second column to get a vector of only x
x<- data[ , 2]
#Count amount of x-variables
n<-length(x)
#Creates an intercept vector with 1 as the intercept
vec1<-rep(1, n)
#combines the vector with x and the one with the intercept
X<-cbind(vec1, x)

#transposes X so R only has to do it once.
transX<-t(X)
#Creates a 2*1 matrix with intercept and slope. t() transposes matrix
# %*% mulitplies the matrices
olsbeta<-(solve(transX%*%X)%*%(transX%*%y))
#Extracts second row to get slope
beta_ols<-olsbeta[2, ]
#returns the slope
return(beta_ols)
}

#Estimator 2
#creates function
wlsFun <- function(data, lambda){
#Stops if Lambda is not numeric and returns "Lambda must be numeric"
if(!is.numeric(lambda)){stop("Lambda must be numeric")}
#Extract the first column to get a vector of only y
y <- data[, 1]
#Extract the second column to get a vector of only x
x<- data[ , 2]
#Count amount of x-variables
n<-length(x)
#Creates an intercept vector as the intercept
vec1<-rep(1, n)
#combines the vector with x and the one with the intercept
X<-cbind(vec1, x)
#Multiply every term in x vector with lambda to get 
#exponent for error covariance
exponent<-x*lambda
#Calculate terms for covariance matrix
covariance<-exp(exponent)
#Make it to be the diagonal matrix
omega<-diag(covariance)

#transposes X so R only has to do it once.
transX<-t(X)
#inverse of omega so R only has to do it once
invomega<-solve(omega)
#Creates a 2*1 matrix with intercept and slope. 
wlsbeta<-(solve(transX%*%invomega%*%X)%*%transX%*%invomega%*%y)
#Extracts second row to get slope
beta_wls<-wlsbeta[2, ]
#returns the slope
return(beta_wls)
}

#Estimator 3
fwlsFun <- function(data, trueVar){
#Start to estimate error covariance matrix
#Extract the first column to get a vector of only y
y <- data[, 1]
#Extract the second column to get a vector of only x
x<- data[ , 2]
#regression to get the estimated y
reg<-lm(y~x)
#get residuals
resid<-residuals(reg)
#squared residuals 
resid2<-resid^2
#Count amount of x-variables
n<-length(x)
#Creates an intercept vector 
vec1<-rep(1, n)
#combines the vector with x and the one with the intercept
X<-cbind(vec1, x)

#estimate lambda
lambdares<-log(resid2)
lambdahat2<-(solve(t(X)%*%X)%*%(t(X)%*%lambdares))
lambdahat<-lambdahat2[2, ]

#Exponent for estimated covariance error matrix
exponenthat<-x*lambdahat

#Logical argument for the function to decide covariance error matric
if (trueVar == TRUE) {
  covariancehat <- exp(exponenthat)
} else {
  covariancehat <- exponenthat + 1
}

#Now we estimate beta

#Make it to be the diagonal matrix
omegahat<-diag(covariancehat)

#transposes X so R only has to do it once.
transX<-t(X)
#inverse of omega so R only has to do it once
invomegahat<-solve(omegahat)
#Creates a 2*1 matrix with intercept and slope according to FWLS equation
fwlsbeta<-(solve(transX%*%invomegahat%*%X)%*%transX%*%invomegahat%*%y)
#Extracts second row to get slope
beta_fwls<-fwlsbeta[2, ]
#returns the slope
return(beta_fwls)
}

#Function for data generation
DataFun <- function(n, lambda) {
  
#Generating the x-values
xvalues<-runif(n, 0, 2)

#Generating the errors
#Start by calculating their variances
#exponent for error covariance
exponentdata<-xvalues*lambda
#Calculate errors
covariancedata<-exp(exponentdata)
#Generate. rnorm uses standard deviation and not variance, therefore we have sqrt
error<-rnorm(n, mean=0, sd=sqrt(covariancedata))

#Specify beta value given in the task
beta<-2

#Calculate the y-values
y<-beta*xvalues+error

#combines y and x to a matrix
yxmatrix<-cbind(y, xvalues)
   return(yxmatrix)
}



#Simulation function
SimFun <- function(n, sim_reps, seed, lambda) {
#Sets a seed
set.seed(seed)
#Preallocates vector for all four beta estimates
result <- matrix(NA, nrow = sim_reps, ncol = 4)

#Loop for repeated simulation
for (i in 1:sim_reps) { 
#Calls the data generating function to get data
simulateddata<-DataFun(n, lambda)

#Calls the OLS function and stores the estimate in the matrix previously created
olsest<-olsFun(simulateddata)
result[i, 1]<-olsest

#Same thing for WLS and FWLS
wlsest<-wlsFun(simulateddata, lambda)
result[i, 2]<-wlsest

fwlsesttrue<-fwlsFun(simulateddata, trueVar=TRUE)
result[i, 3]<-fwlsesttrue

fwlsestfalse<-fwlsFun(simulateddata, trueVar=FALSE)
result[i, 4]<-fwlsestfalse
}

#Calculates the different variances for the estimates
olsvar<-var(result[, 1])
wlsvar<-var(result[, 2])
fwlstruevar<-var(result[, 3])
fwlsfalsevar<-var(result[, 4])

#combines to the same vector
varvector<-c(olsvar, wlsvar, fwlstruevar, fwlsfalsevar)

#Rerurns the variance vector
   return(varvector)
}

#Now on to the simulation
#Runs the simulation for all n, store the results
n25reps1000 <- SimFun(25, 1000, 020713, 2)

n50reps1000 <- SimFun(50, 1000, 020713, 2)

n100reps1000 <- SimFun(100, 1000, 020713, 2)

n200reps1000 <- SimFun(200, 1000, 020713, 2)

n400reps1000 <- SimFun(400, 1000, 020713, 2)

#Prints the results
n25reps1000

n50reps1000 

n100reps1000 

n200reps1000 

n400reps1000

#gets them in the same table by combining the rows
fulltable<-rbind(n25reps1000, n50reps1000, n100reps1000, n200reps1000, n400reps1000)

#change names of rows and columns for a better looking table
colnames(fulltable)<-c("OLS", "WLS", "FWLS correct variance", "FWLS incorrect variance")
rownames(fulltable)<-c("n=25", "n=50", "n=100", "n=200", "n=400")

#Prints full table
fulltable

#Gets the code for latex
install.packages ("knitr")
library(knitr)
knitr:: kable(fulltable, "latex", digits=4, caption="Variance estimates for the different estimators")
##Write three functions, one for each estimator, with the following structures
#that implements the estimators using the formulae in Equations 1-3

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
#Creates a 2*1 matrix with intercept and slope. t() transposes matrix
# %*% mulitplies the matrices
olsbeta<-(solve(t(X)%*%X)%*%(t(X)%*%y))
#Extracts second row to get slope
beta_ols<-beta[2, ]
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
#Creates an intercept vector with 1 as the intercept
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
#Creates a 2*1 matrix with intercept and slope. 
wlsbeta<-(solve(t(X)%*%solve(omega)%*%X)%*%t(X)%*%solve(omega)%*%y)
#Extracts second row to get slope
beta_wls<-wlsbeta[2, ]
#returns the slope
return(beta_wls)
}


#fwlsFun <- function(data, trueVar){
# Your code
#return(beta_fwls)
#}


  #fwlsFun(data = testData, trueVar = FALSE), use.names = F)


#Write a function for data generation with the structure
#DataFun <- function(n, lambda) {
  # Your code
  # return(an n x 2 matrix or data frame)
#}


#which generates data suitable for a simple linear regression. More
#specifically it should generate the following:
 # xi ∼ U(0, 2),
#εi ∼ N(0, exiλ
#),
#β = 2,
#yi = βxi + εi
#.





#Write a simulation function with structure
#SimFun <- function(n, sim_reps, seed, lambda) {
  # Your code
  # return(Vector of four variance estimates)
#}

variancematrix<-rep
omega<-diag(variancematrix)




testData <- cbind( c(0.62, 0.18, 3.92, 0.80, -5.15),
                   c(0.44, 1.49, 0.69, 0.13, 1.90) )

y <- data[, 1]
x<- data[ , 2]
n<-length(x)
vec1<-rep(1, n)
X<-cbind(vec1, x)


variancematrix<-matrix(1:n)

omega<-diag(variancematrix)


xfore<-x*lambda
covariance<-exp(xfore)
omega<-diag(covariance)






is.numeric(2)
is.numeric("hello")

##Write three functions, one for each estimator, with the following structures
#that implements the estimators using the formulae in Equations 1-3

#Estimator 1
olsFun <- function(data){
y <- data[, 1]
x<- data[ , 2]
n<-length(x)
vec1<-rep(1, n)
X<-cbind(vec1, x)
olsbeta<-(solve(t(X)%*%X)%*%(t(X)%*%y))
beta_ols<-beta[2, ]
return(beta_ols)
}

#Estimator 2
wlsFun <- function(data, lambda){
if(!is.numeric(lambda)){stop("Lambda must be numeric")}
y <- data[, 1]
x<- data[ , 2]
n<-length(x)
vec1<-rep(1, n)
X<-cbind(vec1, x)
xfore<-x*lambda
covariance<-exp(xfore)
omega<-diag(covariance)
wlsbeta<-(solve(t(X)%*%solve(omega)%*%X)%*%t(X)%*%solve(omega)%*%y)
beta_wls<-wlsbeta[2, ]
return(beta_wls)
}


#fwlsFun <- function(data, trueVar){
# Your code
#return(beta_fwls)
#}

#You can test your functions with the following example data:
#testData <- cbind( c(0.62, 0.18, 3.92, 0.80, -5.15),
             #      c(0.44, 1.49, 0.69, 0.13, 1.90) )
#c(olsFun(data = testData),
  #wlsFun(data = testData, lambda = 2),
  #fwlsFun(data = testData, trueVar = TRUE),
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

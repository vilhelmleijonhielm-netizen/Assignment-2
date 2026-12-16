#test 1

# we assume K hidden groups
# we have bold z with length K, which has 1 in one index and 0 elsewhere
# sum(Z) = 1
# p(x,z) = p(z)*p(x|z)   augmented likelihood

# p(zk = 1) = πk

#p(z bold) = prod(πk) up to K

#p(x|z) = prod[ N(mu_k,sigma_k)^z_k ]

#p(x) whole sample = sum 1 to K πk*N(  xBold | mu_k, sigma_k  )

#loglik of whole sample is: sum 1 to N of ln(p(x))

#gamma_k = π_k*N(x_n | u_k , sigma_k^2) / sum π_j*N(x_n | u_j , sigma_j^2)

# gamma is basically how strongly an observation belongs to group k


df <- galaxies

gammaUpdate = function(x, mu, sigma, pi){
  # your code to implement E step
  # returns an n x K matrix
  # each row should sum to one
  
  # x is an n x 1 vector of observations
  # mu, sigma and pi are vectors of length K
  n = length(x)
  K = length(mu)
  svar = matrix(0, nrow = n, ncol = K)
  
  for (i in seq(1:n)){ # outer loop over each observation
  
    for (j in seq(1:K)){ # inner loop over groups
      svar[i,j] = pi[j]*dnorm(x[i],mean=mu[j],sd=sigma[j])
    }
    #when all groups have been iterated over, then:
    svar[i,] = svar[i,]/sum(svar[i,]) # divide the row by it's sum
    
  } 
  return(svar)
}





muUpdate = function(x, gamma, sigma){
  # your code here
  
  # x is n x 1, gamma is n x K, sigma is K x 1
  K = length(sigma)
  # each observation times row j in gamma, each row in gamma holds group probabilities for x_n
  # gamma[i,]*x[i]
  new_mu = rep(0,K)
  for (k in seq(1:K)){
    # for each group k
    #new_mu[k] = #new mu 
    numerator = rep(0,length(x)) #new weighted gammas
      for (j in seq(1:length(x))){
        #iterate over each observation and multiply by gamma_{j,k}
        numerator[j] = gamma[j,k]*x[j]
      }
    numerator = sum(numerator) #numerator in (8)
    denominator = sum(gamma[,k])# denominator sum over each column in gamma
    new_mu[k] = numerator/denominator # new mu for group k
  }
  return(new_mu)
}

sigmaUpdate = function(x, gamma, NEW_mu){
  # your code here
  # gamma is n x k, NEW_mu is k x 1, x is n x 1
  
  
  new_sigma_vec = rep(0,length(NEW_mu))
  #for group k:
  
  for (i in seq(1:length(NEW_mu))){
    gamma_xk_newmu_sq = gamma[,i]*((x-NEW_mu[i])^2) # N length vector
    #denominator_k = sum(gamma[,k])
    numerator_k = sum(gamma_xk_newmu_sq)
    print(numerator_k)
    
    denominator = colSums(gamma)[i] #N_{k}
    
    new_sigma_vec[i] = numerator_k/denominator #
  }
  
  return(new_sigma_vec)
}

piUpdate = function(gamma){
  N = dim(gamma)[1]
  N_k = colSums(gamma)# sum over column k
  
  return(N_k/N) #returns a vector of length K
}


#why two functions for llik???
llik = function(x, mu, sigma, pi){
  lvec = rep(0,length(x))
  for (i in seq(1:length(x))){
    for (k in seq(1:length(pi))){
      ee = pi*dnorm(x,mean = mu[k], sd = sqrt(sigma[k]))  
      }
    
    lvec[i] = log(sum(ee)) # sum over groups for each x_
    
    
    }
  }

#best function
llik2 = function(x,mu,sigma,pi){
  # new mu, sigma and pi
  
  n = length(x)
  K = length(pi)
  
  svar = matrix(0,nrow=n,ncol=K)
  for (k in seq(1:K)){ #for each group k
    pi[k]*dnorm(x,mu[k],sqrt(sigma[k])) #calculates density*weight for each observation
  }
  svar = log(rowSums(svar))
  return(sum(svar))
  
}


mu = c(10, 20, 30)
sigma = c(2, 2, 2)
probs = c(1/3, 1/3, 1/3)
resp = gammaUpdate(galaxies, mu, sigma, probs)
mu = muUpdate(galaxies, resp, sigma)
sigma = sigmaUpdate(galaxies, resp, mu)
probs = piUpdate(resp)
cat("mu:", mu,
    "\nsigma:", sigma,
    "\nprobs:", probs,
    "\nresp[1,]", resp[1,])
#mu: 9.813276 21.12324 28.68597
#sigma: 0.9105702 1.921966 3.732547
#probs: 0.08675691 0.8225157 0.09072738
#resp[1,] 0.9999995 4.702504e-07 3.071118e-24



# Estimation
hist(df)
# it seems like K = 3?

# decide on j iterations
# create an j x 3 matrix for each group
# where column 1 is mu, col 2 is sigma, 3 is pi

# then create a list of loglik

update_step <- function(x, old_mu, old_sigma, old_pi, old_gamma){
  
  #new_gamma = gammaUpdate(x,old_mu,old_sigma, old_pi) # is a n x k
  
  new_mu = muUpdate(x, new_gamma, old_sigma) 
  
  new_sigma = sigmaUpdate(x,old_gamma, new_mu)
  
  new_pi = piUpdate(new_gamma)
  
  d = c(new_gamma, new_mu, new_sigma, new_pi)
  return(d) # [i] gamma, mu, sigma, pi
  
}

Mstep <- function(x,mu,sigma,pi,gamma){
  new_mu = muUpdate(x, new_gamma, old_sigma) 
  
  new_sigma = sigmaUpdate(x,old_gamma, new_mu)
  
  new_pi = piUpdate(new_gamma)
  
  d = c(new_mu, new_sigma, new_pi)
  return(d) # [i] mu, sigma, pi
}







initialValues = function(x, K, reps = 100){
  mu = rnorm(K, mean(x), 5)
  sigma = sqrt(rgamma(10, 5))
  p = runif(K)
  p = p/sum(p)
  currentLogLik = loglik(x, p, mu, sigma)
  for(i in 1:reps){
    mu_temp = rnorm(K, mean(x), 10)
    sigma_temp = sqrt(rgamma(10, 5))
    p_temp = runif(K)
    p_temp = p_temp/sum(p_temp)
    tempLogLik = loglik(x, p_temp, mu_temp, sigma_temp)
    if(tempLogLik > currentLogLik){
      mu = mu_temp
      sigma = sigma_temp
      p = p_temp
      currentLogLik = tempLogLik
    }
  }
  return(list("mu" = mu, "sigma" = sigma, "p" = p))
}





EM = function(x, K, tol = 0.001){
  inits = initialValues(x, K, 1000)
  mu = inits$mu
  sigma = inits$sigma
  prob = inits$p
  
  # first calculate initial E-step gamma
  # E-step
  
  n = length(x)
  k = length(mu)
  
  oldnew_para = matrix(c(mu,sigma,prob,0,0,0),nrow=2,ncol=3,byrow=TRUE) 
  #has "old parameters in top row, new in bottom row
  
  ll = c(0,0)
  
  gam = matrix(0, nrow=n, ncol=k)
  
  while((ll[2]-ll[1]) >= tol){
    # E-step
    old_new_
  }
  
  return(list("loglik" = logLik, "mu" = mu, "sigma" = sigma, "prob" = prob))
}


a = c(1,2,3,4,0,0,0,0)
B <- matrix(a, nrow = 2, ncol = 4, byrow = TRUE)
print(B)

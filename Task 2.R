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


galaxies = readRDS(file = "galaxies.RData")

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
  tt = rep(0,K)
  # each observation times row j in gamma, each row in gamma holds group probabilities for x_n
  # gamma[i,]*x[i]
  
  for (k in seq(1:K)){
    # for each group k
    new_mu[k] = #new mu 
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
  
  #for group k:
  new_sigma_vec = rep(0,length(NEW_mu))
  for (i in seq(1:length(NEW_mu))){
    gamma_xk_newmu_sq = gamma[,k]*(x-NEW_mu[k])^2
    denominator_k = sum(gamma[,k])
    new_sigma_vec[i] = gamma_xk_newmu_sq/denominator_k
  }
  return(new_sigma_vec)
}

piUpdate = function(gamma){
  N = dim(gamma)[1]
  N_k = colSums(gamma)# sum over column k
  return(N_k/N)
}



llik = function(x, mu, sigma, pi){
  lvec = rep(0,length(x))
  for (i in seq(1:length(x))){
    for (k in seq(1:length(pi))){
      ee = pi*dnorm(x,mean = mu[k], sd = sqrt(sigma[k]))  
    }
    
    lvec[i] = log(sum(ee)) # sum over groups for each x_
    
    
  }
  }


llik2 = function(x,mu,sigma,pi){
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


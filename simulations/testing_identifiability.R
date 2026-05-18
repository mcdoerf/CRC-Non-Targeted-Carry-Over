##########################5/17/26###########################
######################Michael Doerfler######################

#The point of this program is to look at identifiability for the non-targeted carry-over.  The model I am
#looking at is the one where S4 is conditionally independent of the other streams, while S1 and S2 are 
#conditionally dependent, and S1 and S3 are conditionally dependent.

#Here is the MCMC code. The SE_init and SP_init are the initial values for the SE and SP parameters in the
#MCMC chain.  We will be varying these to see whether the mcmc algorithm can still find the true values.

library(here)
source(here::here("./source/cell_probs_given_diseased.R"))
source(here::here("./source/run_sim.R"))
source(here::here("./source/mcmc_pop2.R"))


###Now, in this first set of experiments, we simulate with pi = 0.3, SE1 = 0.4, SP1 = 0.98,
### SE21 = 0.45, SE2not1 = 0.25, SP21 = 0.95, SP2not1 = 0.99, SE31 = 0.45, SE3not1 = 0.24,
### SP31 = 0.98, SP3not1 = 0.99, SE4 = 0.35, SP4 = 0.99


probs <- cell_probs(0.3, 0.4, 0.98, 0.45, 0.25, 0.95, 0.99, 0.45, 0.24, 0.98, 0.99, 0.35, 0.99)

data <- simulate_pop2(10000000, probs = probs)

##The first time we apply the MCMC algorithm, we initialize the SE and SP parameters to sum to 
##greater than 1.

res1 <- mcmc(data = data, niter = 5000, burnin = 2000, pi_init = 0.4, SE_init = 0.25, SP_init = 0.9)

lapply(res1, function(x) mean(x))

##As we can see, the mcmc finds the true values.  Next: let us initialize the sensitivties and specificities
##so that they sum to less than 1.

res2 <- mcmc(data = data, niter = 5000, burnin = 2000, pi_init = 0.4, SE_init = 0.25, SP_init = 0.5)

lapply(res2, function(x) mean(x))

##We can see that now, the mcmc does not recover the true values!  This is the label switching problem.
##Specifically, what has happened is that we now converge to 1-pi.  Instead of the SE1, we converge to
## 1 - SP1.  Instead, of SP1, we converge to 1 - SE1, etc.

#Next, what I do is see if the label switching problem still happens if we have the initial SE and SP summing to 
#greater than 1, but the initial guesses are poor.

res3 <- mcmc(data = data, niter = 5000, burnin = 2000, pi_init = 0.4, SE_init = 0.9, SP_init = 0.25)

lapply(res3, function(x) mean(x))


#It actually manages to still find the true values.  So, it appears that we just need to initialize the
#SE and SP so that they sum to more than 1.

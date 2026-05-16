####5/16/2026####################################
####Michael Doerfler#############################
####Code for running MCMC in non-targeted carry-over####
####We have selected our model for population 2, and this script does the inference####


####data is the input data from population 2

mcmc <- function(data, length, burnin){
  
  
  #####Extract data
  
  combos <- expand.grid(replicate(4, 0:1, simplify = FALSE))
  
  col_names <- apply(combos, 1, paste0, collapse = "")
  
  for (nm in col_names) {
    assign(paste0("n", nm), data[paste0("p", nm),])
  }
  
  
  #### Extract the total size of the population
  
  Ntot <- sum(data)
  
  #####Create vectors to store parameters
  
  pi_vec <- SE1_vec <- SP1_vec <- SE21_vec <- SE2not1_vec <- SP21_vec <- SP2not1_vec <- SE31_vec <- SE3not1_vec <- SP31_vec <- SP3not1_vec <- SE4_vec <- SP4_vec <- rep(NA, burnin + length)
  
  ####Initiralize parameters
  
  pi_vec[1] <- 0.5
  SE1_vec[1] <- SE21_vec[1] <- SE2not1_vec[1] <- SE31_vec[1] <- SE3not1_vec[1] <- SE4_vec[1] <- 0.25
  SP1_vec[1] <- SP21_vec[1] <- SP2not1_vec[1] <- SP31_vec[1] <- SP3not1_vec[1] <- SP4_vec[1] <- 0.9
  
  ####MCMC Loop
  
  for (i in 1:(burnin + length)){
    
    #16 cell probabilities
    cell_probs_i <- cell_probs(pi = pi_vec[i], SE1 = SE1_vec[i],
                        SP1 = SP1_vec[i], SE21 = SE21_vec[i],
                        SE2not1 = SE2not1_vec[i], SP21 = SP21_vec[i],
                        SP2not1 = SP2not1_vec[i], SE31 = SE31_vec[i],
                        SE3not1 = SE3not1_vec[i], SP31 = SP31_vec[i],
                        SP3not1 = SP3not1_vec[i], SE4 = SE4_vec[i],
                        SP4 = SP4_vec[i])
    #16 probabilities of being sampled into cell given diseased
    cell_probs_diseased_i <- cell_probs_pop2_given_diseased(SE1 = SE1_vec[i],
                                                       SP1 = SP1_vec[i], SE21 = SE21_vec[i],
                                                       SE2not1 = SE2not1_vec[i], SP21 = SP21_vec[i],
                                                       SP2not1 = SP2not1_vec[i], SE31 = SE31_vec[i],
                                                       SE3not1 = SE3not1_vec[i], SP31 = SP31_vec[i],
                                                       SP3not1 = SP3not1_vec[i], SE4 = SE4_vec[i],
                                                       SP4 = SP4_vec[i])
  #Get posterior draws of the number of diseased in each cell 
  for (nm in col_names){
    assign(paste0("n", nm, "d"), rbinom(1, get(paste0("n", nm)), 
                                        pi_vec[i] * cell_probs_diseased_i[paste0("p", nm, "d")] / cell_probs_i[paste0("p", nm)]))
  }
    
  #Get total number of diseased and total number of non-diseased

  nd <- sum(sapply(col_names, function(nm) get(paste0("n", nm, "d"))))
  
  nh <- Ntot - nd  
  
  #Get total number of diseased that tested positive on test 1
  
  nd_pos1 <- sum(sapply(col_names[startsWith(col_names, "1")], function(nm) get(paste0("n", nm, "d"))))
  
  #Get total number of non-diseased that tested negative on test 1
  
  nh_neg1 <- sum(sapply(col_names[startsWith(col_names, "0")], function(nm) get(paste0("n", nm)))) - sum(sapply(col_names[startsWith(col_names, "0")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested positive on test 4
  
  nd_pos4 <- sum(sapply(col_names[endsWith(col_names, "1")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of non-diseased that tested negative on test 4
  
  nh_neg4 <- sum(sapply(col_names[endsWith(col_names, "0")], function(nm) get(paste0("n", nm)))) - sum(sapply(col_names[endsWith(col_names, "0")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested 
  
    
  #Get posterior draws of each parameter
  pi_vec[i+1] = rbeta(1, nd + 0.5, Ntot - nd + 0.5)
  
  SE1_vec[i + 1] = rbeta(1, n1111d + n)
    
    
  
  }

  
  
  
}



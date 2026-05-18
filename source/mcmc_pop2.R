####5/16/2026####################################
####Michael Doerfler#############################
####Code for running MCMC in non-targeted carry-over####
####We have selected our model for population 2, and this script does the inference####


####data is the input data from population 2

library(here)
source(here::here("./source/cell_probs_given_diseased.R"))
source(here::here("./source/run_sim.R"))



mcmc <- function(data, niter, burnin, pi_init, SE_init, SP_init){
  
  
  #####Extract data
  
  combos <- expand.grid(replicate(4, 0:1, simplify = FALSE))
  
  col_names <- apply(combos, 1, paste0, collapse = "")
  
  for (nm in col_names) {
    assign(paste0("n", nm), data[paste0("p", nm),])
  }
  
  
  #### Extract the total size of the population
  
  Ntot <- sum(data)
  
  #####Create vectors to store parameters
  
  pi_vec <- SE1_vec <- SP1_vec <- SE21_vec <- SE2not1_vec <- SP21_vec <- SP2not1_vec <- SE31_vec <- SE3not1_vec <- SP31_vec <- SP3not1_vec <- SE4_vec <- SP4_vec <- rep(NA, burnin + niter)
  
  ####Initialize parameters
  
  pi_vec[1] <- pi_init
  SE1_vec[1] <- SE21_vec[1] <- SE2not1_vec[1] <- SE31_vec[1] <- SE3not1_vec[1] <- SE4_vec[1] <- SE_init
  SP1_vec[1] <- SP21_vec[1] <- SP2not1_vec[1] <- SP31_vec[1] <- SP3not1_vec[1] <- SP4_vec[1] <- SP_init
  
  ####MCMC Loop
  
  for (i in 1:(burnin + niter - 1)){
    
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
    
    
  ################## Getting components for updating pi ##################################################
    
  #Get total number of diseased and total number of non-diseased

  nd <- sum(sapply(col_names, function(nm) get(paste0("n", nm, "d"))))
  
  nh <- Ntot - nd  
  
  
  ##################### Getting components for updating SE1 and SP1 ########################################
  
  #Get total number of diseased that tested positive on test 1
  
  nd_pos1 <- sum(sapply(col_names[startsWith(col_names, "1")], function(nm) get(paste0("n", nm, "d"))))
  
  #Get total number of diseased that tested negative on test 1
  
  nd_neg1 <- sum(sapply(col_names[startsWith(col_names, "0")], function(nm) get(paste0("n", nm, "d"))))
  
  #Get total number of non-diseased that tested negative on test 1
  
  nh_neg1 <- sum(sapply(col_names[startsWith(col_names, "0")], function(nm) get(paste0("n", nm)))) - nd_neg1
  
  #Get total number of non-diseased that tested positive on test 1
  
  nh_pos1 <- sum(sapply(col_names[startsWith(col_names, "1")], function(nm) get(paste0("n", nm)))) - nd_pos1
  
  
  #################Getting components for updating SE4 and SP4 ##############################################
  
  
  
  # Get the total number of diseased that tested positive on test 4
  
  nd_pos4 <- sum(sapply(col_names[endsWith(col_names, "1")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested negative on test4
  
  nd_neg4 <- sum(sapply(col_names[endsWith(col_names, "0")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of non-diseased that tested negative on test 4
  
  nh_neg4 <- sum(sapply(col_names[endsWith(col_names, "0")], function(nm) get(paste0("n", nm)))) - nd_neg4
  
  # Get the total number of non-diseased that tested positive on test 4
  
  nh_pos4 <- sum(sapply(col_names[endsWith(col_names, "1")], function(nm) get(paste0("n", nm)))) - nd_pos4
  
 
  
  
 ############Getting components for updating SE21, SE2not1, SP21, SP2not1####################################### 
  
  
  
  # Get the total number of diseased that tested positive on test 1 and test 2
  
  nd_pos1pos2 <- sum(sapply(col_names[startsWith(col_names, "11")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested positive on test 1 and negative on test 2
  
  nd_pos1neg2 <- sum(sapply(col_names[startsWith(col_names, "10")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested negative on test 1 and positive on test 2
  
  nd_neg1pos2 <- sum(sapply(col_names[startsWith(col_names, "01")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested negative on test 1 and negative on test 2
  
  nd_neg1neg2 <- sum(sapply(col_names[startsWith(col_names, "00")], function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of non-diseased with the previous patterns.
  
  nh_pos1pos2 <- sum(sapply(col_names[startsWith(col_names, "11")], function(nm) get(paste0("n", nm)))) - nd_pos1pos2
  
  nh_pos1neg2 <- sum(sapply(col_names[startsWith(col_names, "10")], function(nm) get(paste0("n", nm)))) - nd_pos1neg2
  
  nh_neg1pos2 <- sum(sapply(col_names[startsWith(col_names, "01")], function(nm) get(paste0("n", nm)))) - nd_neg1pos2
  
  nh_neg1neg2 <- sum(sapply(col_names[startsWith(col_names, "00")], function(nm) get(paste0("n", nm)))) - nd_neg1neg2
  


############# Getting components for updating parameters SE31, SE3not1, SP31, SP3not1 ##############

  # Get the total number of diseased that tested positive on test 1 and test 3
  
  nd_pos1pos3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "1" & substr(col_names, 3, 3) == "1"], 
                            function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested positive on test 1 and negative on test 3
  
  nd_pos1neg3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "1" & substr(col_names, 3, 3) == "0"], 
                                             function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested negative on test 1 and positive on test 3
  
  nd_neg1pos3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "0" & substr(col_names, 3, 3) == "1"], 
                            function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of diseased that tested negative on test 1 and negative on test 3
  
  nd_neg1neg3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "0" & substr(col_names, 3, 3) == "0"], 
                            function(nm) get(paste0("n", nm, "d"))))
  
  # Get the total number of non-diseased with the previous patterns.
  
  nh_pos1pos3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "1" & substr(col_names, 3, 3) == "1"], 
                            function(nm) get(paste0("n", nm)))) - nd_pos1pos3
  
  nh_pos1neg3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "1" & substr(col_names, 3, 3) == "0"], 
                            function(nm) get(paste0("n", nm)))) - nd_pos1neg3
  
  nh_neg1pos3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "0" & substr(col_names, 3, 3) == "1"], 
                            function(nm) get(paste0("n", nm)))) - nd_neg1pos3
  
  nh_neg1neg3 <- sum(sapply(col_names[substr(col_names, 1, 1) == "0" & substr(col_names, 3, 3) == "0"], 
                            function(nm) get(paste0("n", nm)))) - nd_neg1neg3
  
  
######################### Updating parameters ##########################################
  
    
  #Get posterior draws of each parameter
  
  # pi
  pi_vec[i+1] = rbeta(1, nd + 0.5, Ntot - nd + 0.5)
  
  
  #SE1 and SP1
  SE1_vec[i + 1] = rbeta(1, nd_pos1 + 0.5, nd_neg1 + 0.5)
  
  SP1_vec[i + 1] = rbeta(1, nh_neg1 + 0.5, nh_pos1 + 0.5)
  
  #SE21, SE2not1, SP21, and SP2not1
  SE21_vec[i + 1] = rbeta(1, nd_pos1pos2 + 0.5, nd_pos1neg2 + 0.5)
  
  SE2not1_vec[i + 1] = rbeta(1, nd_neg1pos2 + 0.5, nd_neg1neg2 + 0.5)
  
  SP21_vec[i + 1] = rbeta(1, nh_pos1neg2 + 0.5, nh_pos1pos2 + 0.5)
  
  SP2not1_vec[i + 1] = rbeta(1, nh_neg1neg2 + 0.5, nh_neg1pos2 + 0.5)
  
  #SE31, SE3not1, SP31, and SP3not1
  SE31_vec[i + 1] = rbeta(1, nd_pos1pos3 + 0.5, nd_pos1neg3 + 0.5)
  
  SE3not1_vec[i + 1] = rbeta(1, nd_neg1pos3 + 0.5, nd_neg1neg3 + 0.5)
  
  SP31_vec[i + 1] = rbeta(1, nh_pos1neg3 + 0.5, nh_pos1pos3 + 0.5)
  
  SP3not1_vec[i + 1] = rbeta(1, nh_neg1neg3 + 0.5, nh_neg1pos3 + 0.5)
  
  #SE4 and SP4
  SE4_vec[i + 1] = rbeta(1, nd_pos4 + 0.5, nd_neg4 + 0.5)
  
  SP4_vec[i + 1] = rbeta(1, nh_neg4 + 0.5, nh_pos4 + 0.5)
  

  
  
  }


return( list(
  pi_vec = pi_vec[burnin : (burnin + niter)],
  
  SE1_vec = SE1_vec[burnin : (burnin + niter)],
  
  SP1_vec = SP1_vec[burnin : (burnin + niter)],
  
  SE21_vec = SE21_vec[burnin : (burnin + niter)],
  
  SE2not1_vec = SE2not1_vec[burnin : (burnin + niter)],
  
  SP21_vec = SP21_vec[burnin : (burnin + niter)],
  
  SP2not1_vec = SP2not1_vec[burnin : (burnin + niter)],
  
  SE31_vec = SE31_vec[burnin : (burnin + niter)],
  
  SE3not1_vec = SE3not1_vec[burnin : (burnin + niter)],
  
  SP31_vec = SP31_vec[burnin : (burnin + niter)],
  
  SP3not1_vec = SP3not1_vec[burnin : (burnin + niter)],
  
  SE4_vec = SE4_vec[burnin : (burnin + niter)],
  
  SP4_vec = SP4_vec[burnin : (burnin + niter)]
  
)
)
  
  
}






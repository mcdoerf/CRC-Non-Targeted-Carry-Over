#####05/16/2026#####
#####Michael Doerfler####
#####This script contains a function for finding the probability of ending up in each of
#####The 16 cells given that an individual is diseased. This is useful for the MCMC function.

cell_probs_pop2_given_diseased <- function(SE1, SP1,
                       SE21, SE2not1,
                       SP21, SP2not1,
                       SE31, SE3not1,
                       SP31, SP3not1,
                       SE4, SP4){
  
  results <- c(
    p1111d = SE1 * SE21 * SE31 * SE4,
    
    p1110d = SE1 * SE21 * SE31 * (1 - SE4),
    
    p1101d = SE1 * SE21 * (1 - SE31) * SE4,
    
    p1011d = SE1 * (1 - SE21) * (SE31) * SE4,
    
    p0111d = (1 - SE1) * (SE2not1) * (SE3not1) * SE4,
    
    p1100d = SE1 * SE21 * (1 - SE31) * (1 - SE4),
    
    p1010d = SE1 * (1 - SE21) * (SE31) * (1 - SE4),
    
    p0110d = (1 - SE1) * SE2not1 * SE3not1 * (1 - SE4),
    
    p1001d = SE1 * (1 - SE21) * (1 - SE31) * SE4,
    
    p0101d = (1 - SE1) * (SE2not1) * (1 - SE3not1) * SE4,
    
    p0011d = (1 - SE1) * (1 - SE2not1) * SE3not1 * SE4,
    
    p1000d = SE1 * (1 - SE21) * (1 - SE31) * (1 - SE4),
    
    p0100d = (1 - SE1) * SE2not1 * (1 - SE3not1) * (1 - SE4),
    
    p0010d = (1 - SE1) * (1 - SE2not1) * SE3not1 * (1 - SE4),
    
    p0001d = (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (SE4),
    
    p0000d = (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (1 - SE4)
    
  )
  
  return(results)
  
}

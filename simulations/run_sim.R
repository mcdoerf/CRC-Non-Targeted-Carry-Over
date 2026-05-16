#####05/16/2026###############################
#####Michael Doerfler#########################


####Code for generating cell probabilities when we have four streams,
####under the assumption that Stream 4 is conditionally independent of the rest,
###and stream 3 is conditionally indepdent of stream 1.

cell_probs <- function(pi, SE1, SP1,
                       SE21, SE2not1,
                       SP21, SP2not1,
                       SE31, SE3not1,
                       SP31, SP3not1,
                       SE4, SP4){
 
results <- c(
  p1111 = pi * SE1 * SE21 * SE31 * SE4 + (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (1 - SP4),
  
  p1110 = pi * SE1 * SE21 * SE31 * (1 - SE4) + (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (SP4),
  
  p1101 = pi * SE1 * SE21 * (1 - SE31) * SE4 + (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (1 - SP4),
  
  p1011 = pi * SE1 * (1 - SE21) * (SE31) * SE4 + (1 - pi) * (1 - SP1) * SP21 * (1 - SP31) * (1 - SP4),
  
  p0111 = pi * (1 - SE1) * (SE2not1) * (SE3not1) * SE4 + (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * (1 - SP4),
  
  p1100 = pi * SE1 * SE21 * (1 - SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (SP4),
  
  p1010 = pi * SE1 * (1 - SE21) * (SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (SP21) * (1 - SP31) * (SP4),
  
  p0110 = pi * (1 - SE1) * SE2not1 * SE3not1 * (1 - SE4) + (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * SP4,
  
  p1001 = pi * SE1 * (1 - SE21) * (1 - SE31) * SE4 + (1 - pi) * (1 - SP1) * SP21 * SP31 * (1 - SP4),
  
  p0101 = pi * (1 - SE1) * (SE2not1) * (1 - SE3not1) * SE4 + (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * (1 - SP4),
  
  p0011 = pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * SE4 + (1 - pi) * SP1 * SP2not1 * (1 - SP3not1) * (1 - SP4),
  
  p1000 = pi * SE1 * (1 - SE21) * (1 - SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (SP21) * (SP31) * SP4,
  
  p0100 = pi * (1 - SE1) * SE2not1 * (1 - SE3not1) * (1 - SE4) + (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * SP4,
  
  p0010 = pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * (1 - SE4) + (1 - pi) * SP1 * SP2not1 * (1- SP3not1) * SP4,
  
  p0001 = pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (SE4) + (1 - pi) * SP1 * SP2not1 * SP3not1 * (1 - SP4),
  
  p0000 = pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (1 - SE4) + (1 - pi) * SP1 * SP2not1 * SP3not1 * SP4
  
)

return(results)
  
}




#####Code for simulating a single dataset from population 2 with four streams, 

simulate_pop2 <- function(Ntot2, probs){
  return(rmultinom(1, Ntot2, prob = probs))
}

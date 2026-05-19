#####05/16/2026###############################
#####Michael Doerfler#########################


####Code for generating cell probabilities when we have four streams,
####under the assumption that Stream 4 is conditionally independent of the rest,
###and stream 3 is conditionally indepdent of stream 1.

cell_probs_pop1 <- function(pi, SE1, SP1,
                       SE21, SE2not1,
                       SP21, SP2not1,
                       SE31, SE3not1,
                       SP31, SP3not1,
                       SE4, SP4, psi){
  
  results <- c(
    
    # Tested positive in anchor
    p11111 = pi * SE1 * SE21 * SE31 * SE4 * psi,
    
    p11101 = pi * SE1 * SE21 * SE31 * (1 - SE4) * psi,
    
    p11011 = pi * SE1 * SE21 * (1 - SE31) * SE4 * psi,
    
    p10111 = pi * SE1 * (1 - SE21) * (SE31) * SE4 * psi,
    
    p01111 = pi * (1 - SE1) * (SE2not1) * (SE3not1) * SE4 * psi,
    
    p11001 = pi * SE1 * SE21 * (1 - SE31) * (1 - SE4) * psi,
    
    p10101 = pi * SE1 * (1 - SE21) * (SE31) * (1 - SE4) * psi,
    
    p01101 = pi * (1 - SE1) * SE2not1 * SE3not1 * (1 - SE4) * psi,
    
    p10011 = pi * SE1 * (1 - SE21) * (1 - SE31) * SE4 * psi,
    
    p01011 = pi * (1 - SE1) * (SE2not1) * (1 - SE3not1) * SE4 * psi,
    
    p00111 = pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * SE4 * psi,
    
    p10001 = pi * SE1 * (1 - SE21) * (1 - SE31) * (1 - SE4) * psi,
    
    p01001 = pi * (1 - SE1) * SE2not1 * (1 - SE3not1) * (1 - SE4) * psi,
    
    p00101 = pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * (1 - SE4) * psi,
    
    p00011 = pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (SE4) * psi,
    
    p00001 = pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (1 - SE4) * psi,
    
    #Tested negative in anchor
    
    p11110 = (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (1 - SP4) * psi,
    
    p11100 = (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (SP4) * psi,
    
    p11010 = (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (1 - SP4) * psi,
    
    p10110 = (1 - pi) * (1 - SP1) * SP21 * (1 - SP31) * (1 - SP4) * psi,
    
    p01110 = (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * (1 - SP4) * psi,
    
    p11000 = (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (SP4) * psi,
    
    p10100 = (1 - pi) * (1 - SP1) * (SP21) * (1 - SP31) * (SP4) * psi,
    
    p01100 = (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * SP4 * psi,
    
    p10010 = (1 - pi) * (1 - SP1) * SP21 * SP31 * (1 - SP4) * psi,
    
    p01010 = (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * (1 - SP4) * psi,
    
    p00110 = (1 - pi) * SP1 * SP2not1 * (1 - SP3not1) * (1 - SP4) * psi,
    
    p10000 = (1 - pi) * (1 - SP1) * (SP21) * (SP31) * SP4* psi,
    
    p01000 = (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * SP4* psi,
    
    p00100 = (1 - pi) * SP1 * SP2not1 * (1- SP3not1) * SP4* psi,
    
    p00010 = (1 - pi) * SP1 * SP2not1 * SP3not1 * (1 - SP4)* psi,
    
    p00000 = (1 - pi) * SP1 * SP2not1 * SP3not1 * SP4 * psi, 

    
    #Was not sampled in anchor
    
    p1111n = (pi * SE1 * SE21 * SE31 * SE4 + (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (1 - SP4) )* (1 - psi),
    
    p1110n = (pi * SE1 * SE21 * SE31 * (1 - SE4) + (1 - pi) * (1 - SP1) * (1 - SP21) * (1 - SP31) * (SP4) )* (1 - psi),
    
    p1101n = (pi * SE1 * SE21 * (1 - SE31) * SE4 + (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (1 - SP4) )* (1 - psi),
    
    p1011n = (pi * SE1 * (1 - SE21) * (SE31) * SE4 + (1 - pi) * (1 - SP1) * SP21 * (1 - SP31) * (1 - SP4)) * (1 - psi),
    
    p0111n = (pi * (1 - SE1) * (SE2not1) * (SE3not1) * SE4 + (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * (1 - SP4)) * (1 - psi),
    
    p1100n = (pi * SE1 * SE21 * (1 - SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (1 - SP21) * (SP31) * (SP4) )* (1 - psi),
    
    p1010n = (pi * SE1 * (1 - SE21) * (SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (SP21) * (1 - SP31) * (SP4)) * (1 - psi),
    
    p0110n = (pi * (1 - SE1) * SE2not1 * SE3not1 * (1 - SE4) + (1 - pi) * (SP1) * (1 - SP2not1) * (1 - SP3not1) * SP4) * (1 - psi),
    
    p1001n = (pi * SE1 * (1 - SE21) * (1 - SE31) * SE4 + (1 - pi) * (1 - SP1) * SP21 * SP31 * (1 - SP4) )* (1 - psi),
    
    p0101n = (pi * (1 - SE1) * (SE2not1) * (1 - SE3not1) * SE4 + (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * (1 - SP4)) * (1 - psi),
    
    p0011n = (pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * SE4 + (1 - pi) * SP1 * SP2not1 * (1 - SP3not1) * (1 - SP4) )* (1 - psi),
    
    p1000n = (pi * SE1 * (1 - SE21) * (1 - SE31) * (1 - SE4) + (1 - pi) * (1 - SP1) * (SP21) * (SP31) * SP4) * (1 - psi),
    
    p0100n = (pi * (1 - SE1) * SE2not1 * (1 - SE3not1) * (1 - SE4) + (1 - pi) * SP1 * (1 - SP2not1) * SP3not1 * SP4) * (1 - psi),
    
    p0010n = (pi * (1 - SE1) * (1 - SE2not1) * SE3not1 * (1 - SE4) + (1 - pi) * SP1 * SP2not1 * (1- SP3not1) * SP4) * (1 - psi),
    
    p0001n = (pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (SE4) + (1 - pi) * SP1 * SP2not1 * SP3not1 * (1 - SP4)) * (1 - psi),
    
    p0000n = (pi * (1 - SE1) * (1 - SE2not1) * (1 - SE3not1) * (1 - SE4) + (1 - pi) * SP1 * SP2not1 * SP3not1 * SP4) * (1 - psi)
    
  )
  
  return(results)
  
}



#####Code for simulating a single dataset from population 2 with four streams, 

simulate_pop1 <- function(Ntot1, probs){
  return(rmultinom(1, Ntot1, prob = probs))
}



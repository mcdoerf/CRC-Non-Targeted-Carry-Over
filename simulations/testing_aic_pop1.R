library(here)
source(here::here("./source/cell_probs_given_diseased.R"))
source(here::here("./source/run_sim_pop1.R"))
source(here::here("./source/mcmc_pop2.R"))
library(tidyverse)


########################05/18/2026###############################
###################Michael Doerfler##############################

#The point of this is to examine whether AIC is capable of distinguishing between different 
#models for population 2.  Here, I am examining 12 different models: these are based on which
#stream we label as stream 1 and which stream we label as stream 4 in the model discussed in the
# 2026-05-16 notes.


#First, we define the negative log-likelihood.
neg_log_lik_pop1 <- function(par, data){
  
  pi      <- par[1]
  SE1     <- par[2]
  SP1     <- par[3]
  SE21    <- par[4]
  SE2not1 <- par[5]
  SP21    <- par[6]
  SP2not1 <- par[7]
  SE31    <- par[8]
  SE3not1 <- par[9]
  SP31    <- par[10]
  SP3not1 <- par[11]
  SE4     <- par[12]
  SP4     <- par[13]
  psi     <- par[14]
  
  -t(data)%*%log(cell_probs_pop1(pi = pi,
                            SE1 = SE1, SP1 = SP1,
                            SE21 = SE21, SE2not1 = SE2not1,
                            SP21 = SP21, SP2not1 = SP2not1,
                            SE31 = SE31, SE3not1 = SE3not1,
                            SP31 = SP31, SP3not1 = SP3not1,
                            SE4 = SE4, SP4 = SP4, psi = psi
  ))
  
  
}

##Next, we define some permuatation functions that will allow us to fit each of the different models.

permute_label <- function(label, rule_vec) {
  # Remove the 'p' and split into individual characters
  chars <- strsplit(sub("^p", "", label), "")[[1]]
  
  # Create an empty vector of the same length to hold the new order
  new_chars <- vector("character", length(chars))
  
  # Place each character into the position specified by rule_vec
  new_chars[rule_vec] <- chars
  
  # Paste it all back together
  paste0("p", paste(new_chars, collapse = ""))
}



permute_dataset <- function(df, rule) {
  rule_vec <- as.integer(strsplit(as.character(rule), "")[[1]])
  
  # For each row, compute what its new label will be
  new_labels <- as.vector(sapply(rownames(df), permute_label, rule_vec = rule_vec))
  
  # Build result: the count from old row i goes to the slot of new_labels[i]
  result <- df[as.vector(new_labels), , drop = FALSE]
  
  result
}


##Next, we do a small simulation study: we simulate from a model 1000 times.  Each time, we 
##fit each of the candidate models and see which one AIC picks.

# 1. Your list of permutations
permutations <- list(
  "12345", "21345", "31245", "12435",
  "21435", "41235", "13425", "31425",
  "41325", "23415", "32415", "43215"
)

#Name the list elements by their own values for easier tracking
names(permutations) <- permutations

set.seed(1234)

probs <- cell_probs_pop1(0.3, 0.4, 0.98, 0.45, 0.25, 0.95, 0.99, 0.45, 0.24, 0.98, 0.99, 0.35, 0.99, 0.1)

initial_guesses <- c(0.5, 0.25, 0.9, 0.25, 0.25, 0.9, 0.9, 0.25, 0.25, 0.9, 0.9, 0.25, 0.9, 0.3)

col_names <- paste0(rep(c("AIC", "pihat"), length(permutations)), rep(permutations, each = 2))


results <- as_tibble(matrix(NA, nrow = 100, ncol = length(col_names), dimnames = list(NULL, col_names)))

# View the structure
print(results)

for (j in (1:100)){
  
  if (j %% 100 == 0){
    print(paste0(j, "th simulation"))
  } 
  
  data <- simulate_pop1(100000, probs = probs)
  
  #Use lapply to loop through the rules
  permuted_results <- lapply(permutations, permute_dataset, df = data)
  
  AIC <- rep(NA, length(permuted_results))
  
  for (i in 1:length(permuted_results)){
    data_permuted <- permuted_results[[i]]
    
    fit <- optim(
      par = initial_guesses,
      fn = neg_log_lik_pop1,
      data = data_permuted,
      method = "L-BFGS-B",
      lower = c(rep(0.0001, 14)),
      upper = c(rep(0.9999, 14))
    )
    
    results[[paste0("AIC", permutations[i])]][j] <- 2 * fit$value + 2 * 13
    
    results[[paste0("pihat", permutations[i])]][j] <- fit$par[1]
    
  }
  
  
  
  
}




result <- results %>%
  # 1. Create a unique ID for each row to track them
  mutate(row_id = row_number()) %>%
  
  # 2. Pivot the columns into a long format
  pivot_longer(
    cols = -row_id,
    names_to = c(".value", "model"),
    names_pattern = "(AIC|pihat)(.*)"
  ) %>%
  
  # 3. For each original row, keep only the model with the lowest AIC
  group_by(row_id) %>%
  slice_min(AIC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  
  # 4. Clean up by removing the row ID tracker
  select(model, min_AIC = AIC, corresponding_pihat = pihat)

# View the final dataset
print(result)

result |>
  count(model)

result |>
  group_by(model) |>
  summarize(mean_pihat = mean(corresponding_pihat))


## record data for analysis: create directory for resutls
Date = gsub("-", "", Sys.Date())
dir.create(file.path(here::here("results"), Date), showWarnings = FALSE)

filename = paste0(here::here("results", Date), "/", "AIC_for_pop1", ".RDA")
save(results,
     file = filename)

filename2 = paste0(here::here("results", Date), "/", "AIC_for_pop1_selected_models", ".RDA")
save(result,
     file = filename2)

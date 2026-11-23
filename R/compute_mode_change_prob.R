set.seed(123)

# # --- 1. Simulation Parameters ---
# t_start <- 18
# t_end   <- 65
# years   <- t_start:t_end
# n_years <- length(years) - 1  # 47 steps
# 
# --- 2. Generate Ground Truth (Smoothly varying probabilities) ---
# We'll simulate switching probabilities p12 and p21 as smooth functions of time
# true_p12 <- 0.15 + 0.10 * sin(seq(0, 3, length.out = n_years))
# true_p21 <- 0.20 + 0.2 * cos(seq(0, 3, length.out = n_years))
# # We can then store age dependent switching probabilities M_(t,t+1):
# true_M_list <- list()
# for(i in 1:n_years) {
#   true_M_list[[i]] <- matrix(c(1 - true_p12[i], true_p12[i],
#                                true_p21[i], 1 - true_p21[i]),
#                              nrow = 2, byrow = TRUE)
# }
# 
# # --- 3. Generate Observables (p_t and M_10yr) ---
# ## Start generating age specific usage shares p_t:
# # Start with an initial state distribution
# p_obs <- matrix(0, nrow = length(years), ncol = 2)
# p_obs[1, ] <- c(0.6, 0.4) # Starting at t=18
# 
# for(i in 1:n_years) {
#   p_obs[i+1, ] <- p_obs[i, , drop=FALSE] %*% true_M_list[[i]]
# }
# 
# # Generate 10-year transition matrices M_10yr_(t,t+10)
# M_10yr_obs <- list()
# for(i in 1:(n_years - 9)) {
#   prod_M <- true_M_list[[i]]
#   for(j in 1:9) {
#     prod_M <- prod_M %*% true_M_list[[i+j]]
#   }
#   # Add slight measurement noise to make it realistic
#   M_10yr_obs[[i]] <- prod_M + matrix(rnorm(4, 0, 0.01), nrow=2)
#   M_10yr_obs[[i]] <- M_10yr_obs[[i]] / rowSums(M_10yr_obs[[i]]) # Re-normalize
# }
# 
# --- 4. Define Objective Function ---
objective <- function(params, p_obs, M_10yr_obs, lambda_smooth = 2.0) {
  # Back-transform from logit to probabilities
  p12_vec <- plogis(params[1:n_years])
  p21_vec <- plogis(params[(n_years + 1):(2 * n_years)])

  m_list <- lapply(1:n_years, function(i) {
    matrix(c(1 - p12_vec[i], p12_vec[i],
             p21_vec[i], 1 - p21_vec[i]), nrow = 2, byrow = TRUE)
  })

  loss <- 0

  # A. State Consistency Loss
  for(i in 1:n_years) {
    p_pred <- p_obs[i, , drop=FALSE] %*% m_list[[i]]
    loss <- loss + sum((p_pred - p_obs[i+1, ])^2)
  }

  # B. 10-Year Window Loss
  for(i in 1:(n_years - 9)) {
    M_prod <- m_list[[i]]
    for(j in 1:9) { M_prod <- M_prod %*% m_list[[i+j]] }
    loss <- loss + sum((M_prod - M_10yr_obs[[i]])^2)
  }

  # C. Smoothness Penalty (Difference between adjacent years)
  loss <- loss + lambda_smooth * sum(diff(p12_vec)^2)
  loss <- loss + lambda_smooth * sum(diff(p21_vec)^2)

  return(loss)
}

# Get observed underground share by age in 1991
p_obs <- data_ons_ls_cleaned %>% 
  filter(in_london_1991 == 1, 
         between(age_1991, 18, 64)) %>% 
  mutate(underground_1991 = if_else(transit_1991 != "Underground" | is.na(transit_1991), 0, 1),
         underground_2001 = if_else(transit_2001 != "Underground" | is.na(transit_2001), 0, 1)) %>%
  summarise(prob_tube_1991 = mean(underground_1991), 
            prob_not_tube_1991 = 1 - prob_tube_1991, 
            .by = age_1991) %>% 
  select(prob_tube_1991, prob_not_tube_1991) %>% 
  as.matrix()

# Estimate 10-year transition matrix
data_transition_prob <- data_ons_ls_cleaned %>% 
  filter(in_london_1991 == 1, 
         between(age_1991, 18, 64)) %>% 
  mutate(underground_1991 = if_else(transit_1991 != "Underground" | is.na(transit_1991), 0, 1),
         underground_2001 = if_else(transit_2001 != "Underground" | is.na(transit_2001), 0, 1)) %>% 
  summarise(prob_tube = mean(underground_2001), 
            prob_not_tube = 1 - prob_tube, 
            .by = c(underground_1991, age_1991)) %>% 
  arrange(age_1991, -underground_1991) # Important to sort underground == 1 first so that transition matrix is in right shape

m <- as.matrix(data_transition_prob[, (ncol(data_transition_prob) - 1):ncol(data_transition_prob)])
M_10yr_obs <- lapply(seq(1, nrow(m) - 20, by = 2), function(k) m[k:(k+1),]) # Here exclude final 10 years of transition probabilities

# --- 5. Run Optimization ---
# Start with a flat guess (0.1 for all probabilities)
years <- 18:64 # Don't hard code! 
n_years <- length(years) - 1 # Length of p_obs - 1!
init_params <- rep(qlogis(0.1), n_years * 2)

cat("Starting optimization... this may take a few seconds.\n")
fit <- optim(
  par = init_params,
  fn = objective,
  p_obs = p_obs,
  M_10yr_obs = M_10yr_obs,
  lambda_smooth = 0.01, # Increased for better stability
  method = "BFGS",
  control = list(maxit = 2000)
)

# --- 6. Extract and Visualize Results ---
inferred_p12 <- plogis(fit$par[1:n_years])
inferred_p21 <- plogis(fit$par[(n_years + 1):(2 * n_years)])

# # Plot results for P(1 -> 2)
# plot(years[-1], true_p12, type = "l", col = "blue", lwd = 2, ylim = c(0, 1),
#      main = "Inference of Transition Probabilities", xlab = "Age (t)", ylab = "Probability")
# lines(years[-1], inferred_p12, col = "red", lty = 2, lwd = 2)
# legend("topright", legend = c("True p12", "Inferred p12"), col = c("blue", "red"), lty = 1:2)
# 
# 
# # Plot results for P(2 -> 1)
# plot(years[-1], true_p21, type = "l", col = "blue", lwd = 2, ylim = c(0, 1),
#      main = "Inference of Transition Probabilities", xlab = "Age (t)", ylab = "Probability")
# lines(years[-1], inferred_p21, col = "red", lty = 2, lwd = 2)
# legend("topright", legend = c("True p12", "Inferred p12"), col = c("blue", "red"), lty = 1:2)
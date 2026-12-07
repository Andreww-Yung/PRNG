weibull_icdf <- function(n, k = 2, lambda = 1.5){
  if (n <= 0 || n != as.integer(n)) {
    return
  }
  if (k <= 0 || lambda <= 0) {
    return
  }
  
  u <- runif(n)
  x <- lambda * (-log(1 - u))^(1 / k)
  
  return(x)
}

x <- weibull_icdf(1e6)
hist(x, freq = F, breaks = 100, col = 'lightblue', border = "white")

hist(x, freq = FALSE, breaks = 100, col = "lightblue", border = "white",
     main = "Simulated vs. Actual Weibull Distribution",
     xlab = "x", ylab = "Density")

curve(dweibull(x, shape = 2, scale = 1.5), 
      col = "red", lwd = 2, add = TRUE)

legend("topright", legend = c("Sample", "Theoretical"),
       fill = c("lightblue", NA), border = c("white", NA),
       col = c(NA, "red"), lwd = c(NA, 2), bty = "n")

sample_mean_cdf <- mean(x)
theo_mean <- 1.5 * gamma(1 + 1 / 2)

sample_var_cdf <- var(x)
theo_var <- 1.5^2 * (gamma(1 + 2 / 2) - (gamma(1 + 1 / 2))^2)

cat(sprintf("Mean: Simulated: %.4f | Theoretical: %.4f\n", sample_mean_cdf, theo_mean))
cat(sprintf("Variance: Simulated: %.4f | Theoretical: %.4f\n\n", sample_var_cdf, theo_var))


rweibull_ar <- function(n, k, lambda) {
  b <- lambda * (-log(1 - 0.999))^(1/k)
  x0 <- lambda * ((k - 1) / k)^(1 / k)
  f_max <- (k / lambda) * (x0 / lambda)^(k - 1) * exp(-(x0 / lambda)^k)
  
  samples <- numeric(n)
  accepted <- 0
  
  while (accepted < n) {
    batch_size <- n - accepted
    Y <- runif(batch_size, min = 0, max = b)
    U <- runif(batch_size, min = 0, max = 1)
    
    f_Y <- (k / lambda) * (Y / lambda)^(k - 1) * exp(-(Y / lambda)^k)
    acceptance_ratio <- f_Y / f_max
    
    valid_indices <- which(U <= acceptance_ratio)
    
    if (length(valid_indices) > 0) {
      num_to_take <- min(length(valid_indices), n - accepted)
      samples[(accepted + 1):(accepted + num_to_take)] <- Y[valid_indices[1:num_to_take]]
      accepted <- accepted + num_to_take
    }
  }
  
  return(samples)
}

set.seed(42)         
n <- 1e6            
k_val <- 2        
lambda_val <- 1.5    

sim_data <- rweibull_ar(n, k_val, lambda_val)

hist(sim_data, probability = TRUE, breaks = 100, col = "lightblue", border = "white",
     main = "Histogram vs. True Density", xlab = "x")
curve(dweibull(x, shape = k_val, scale = lambda_val), add = TRUE, col = "red", lwd = 2)
legend("topright", legend = c("Sample", "Theoretical"), col = c("lightblue", "red"), lwd = c(10, 2), bty = "n")


sample_mean_ar <- mean(sim_data)
sample_var_ar <- var(sim_data)

theo_mean <- lambda_val * gamma(1 + 1/k_val)
theo_var <- lambda_val^2 * (gamma(1 + 2/k_val) - gamma(1 + 1/k_val)^2)

cat(sprintf("Sample Mean:     %.4f | Theoretical Mean: %.4f\n", sample_mean_ar, theo_mean))
cat(sprintf("Sample Variance: %.4f | Theoretical Var:  %.4f\n", sample_var_ar, theo_var))


cat(sprintf("Inverse Sample Mean:     %.4f |A-R Sample Variance: %.4f | Theoretical Mean: %.4f\n", sample_mean_cdf, sample_mean_ar, theo_mean))
cat(sprintf("Inverse Sample Variance: %.4f |A-R Sample Variance: %.4f | Theoretical Var:  %.4f\n", sample_var_cdf, sample_var_ar, theo_var))

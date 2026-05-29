# ============================================
# POPULATION-LEVEL ANALYSIS WITH BIAS CORRECTION
# ============================================

library(tibble)
library(tidyr)
library(dplyr)
library(ggplot2)
library(hierfstat)
library(MASS)

# ============================================
# PART 1: LOAD DATA AND CALCULATE OBSERVED VALUES
# ============================================

# Read data using read.fstat (original method)
data <- read.fstat("nucella_indepsnps_ordered_pop.DAT")
lat <- c(43.364069, 43.185539, 42.926033, 41.823869, 41.62792, 
         41.496471, 39.175175, 38.727714, 38.6995)
pop_names <- c("SAD", "ARO", "GAL", "ANC", "CAR", "BEL", "SRI", "GUI", "DIT")

# Calculate observed diversity indices
ho <- Ho(data, diploid = TRUE, digits = 4)
he <- Hs(data, diploid = TRUE, digits = 4)
ar <- allelic.richness(data, min.n = NULL, diploid = TRUE)

# Process allelic richness data (following original order)
colnames(ar[["Ar"]]) <- pop_names
arreg <- as.data.frame(ar[["Ar"]])
arreg <- arreg %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

means <- arreg %>%
  group_by(Variable) %>%
  summarise(Means_Value = mean(Value, na.rm = TRUE))

# Create observed data frame with CORRECT ordering of Ar values
# Original order: SAD, ARO, GAL, ANC, CAR, BEL, SRI, GUI, DIT
df_obs <- data.frame(
  Pop = pop_names,
  Latitude = lat,
  Ho = ho,
  He = he,
  Ar = c(means$Means_Value[8], means$Means_Value[2], means$Means_Value[6],
         means$Means_Value[1], means$Means_Value[4], means$Means_Value[3],
         means$Means_Value[9], means$Means_Value[7], means$Means_Value[5])
)

cat("=== OBSERVED DATA ===\n")
print(df_obs)

# Fit multivariate linear model
mlm_obs <- lm(cbind(Ho, He, Ar) ~ Latitude, data = df_obs)

# Extract slopes
slope_obs_vector <- coef(mlm_obs)["Latitude", ]
cat("\n=== OBSERVED SLOPES ===\n")
print(slope_obs_vector)

# Multivariate test statistics
manova_summary <- summary(manova(mlm_obs))
pillai_obs <- manova_summary$stats[1, "Pillai"]
wilks_result <- anova(mlm_obs, test = "Wilks")
wilks_obs <- wilks_result$Wilks[2]
slope_norm_obs <- sum(slope_obs_vector^2)

cat("\n=== OBSERVED MULTIVARIATE STATISTICS ===\n")
cat("Pillai's trace:", round(pillai_obs, 4), "\n")
cat("Wilks' lambda:", round(wilks_obs, 4), "\n")
cat("Slope norm:", round(slope_norm_obs, 6), "\n")

# ============================================
# PART 2: BOOTSTRAP WITH STRATIFIED RESAMPLING
# ============================================

# Read raw data for bootstrapping
raw_lines <- readLines("nucella_indepsnps_ordered_pop.DAT")
header_end <- which(grepl("^3113687:127:+", raw_lines))[1]
start_line <- header_end + 1
first_data_line <- readLines("nucella_indepsnps_ordered_pop.DAT", n = start_line)[start_line]
n_cols <- length(strsplit(first_data_line, "\\s+")[[1]])

dat <- read.table("nucella_indepsnps_ordered_pop.DAT", skip = start_line - 1, 
                  colClasses = rep("character", n_cols), header = FALSE)
colnames(dat) <- c("pop", paste0("locus", 1:(ncol(dat) - 1)))

# Get population codes and sizes
pop_codes <- unique(dat$pop)
pop_sizes <- table(dat$pop)
cat("\nPopulation sizes:\n")
print(pop_sizes)

# Bootstrap parameters
nboot <- 1000  # Start with 30 for testing, then change to 1000
set.seed(42)

# Storage matrices
boot_coefs <- matrix(NA, nrow = nboot, ncol = 3)
colnames(boot_coefs) <- c("Ho", "He", "Ar")

boot_pillai <- numeric(nboot)
boot_wilks <- numeric(nboot)
boot_slope_norm <- numeric(nboot)

# Storage for bootstrap diversity values (optional, for diagnostics)
boot_ho_values <- matrix(NA, nrow = nboot, ncol = length(pop_names))
colnames(boot_ho_values) <- pop_names
boot_he_values <- matrix(NA, nrow = nboot, ncol = length(pop_names))
colnames(boot_he_values) <- pop_names
boot_ar_values <- matrix(NA, nrow = nboot, ncol = length(pop_names))
colnames(boot_ar_values) <- pop_names

pb <- txtProgressBar(min = 0, max = nboot, style = 3)

for (b in 1:nboot) {
  setTxtProgressBar(pb, b)
  
  # STRATIFIED BOOTSTRAP: Resample WITH replacement WITHIN each population
  dat_boot_list <- list()
  for(pop in pop_codes) {
    pop_indices <- which(dat$pop == pop)
    pop_data <- dat[pop_indices, ]
    boot_idx <- sample(1:nrow(pop_data), size = nrow(pop_data), replace = TRUE)
    dat_boot_list[[pop]] <- pop_data[boot_idx, ]
  }
  dat_boot <- do.call(rbind, dat_boot_list)
  
  # Convert to numeric format for hierfstat
  dat_boot_num <- dat_boot
  dat_boot_num$pop <- as.numeric(dat_boot_num$pop)
  dat_boot_num[,-1] <- lapply(dat_boot_num[,-1], as.numeric)
  dat_boot_num[,-1] <- lapply(dat_boot_num[,-1, drop = FALSE], function(x) {
    x_char <- as.character(x)
    x_char[nchar(x_char) != 4] <- NA
    as.numeric(x_char)
  })
  
  tryCatch({
    # Calculate Ho and He
    ho_boot <- Ho(dat_boot_num)
    he_boot <- Hs(dat_boot_num)
    
    # Calculate allelic richness
    ar_boot <- allelic.richness(dat_boot_num)
    ar_matrix <- as.data.frame(ar_boot[["Ar"]])
    colnames(ar_matrix) <- as.character(1:ncol(ar_matrix))
    
    # Calculate mean Ar across loci
    ar_long <- ar_matrix %>%
      pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")
    
    ar_means <- ar_long %>%
      group_by(Variable) %>%
      summarise(Means_Value = mean(Value, na.rm = TRUE))
    
    # Map population codes to names (1-9 correspond to SAD, ARO, etc.)
    # Need to determine the correct mapping based on your data
    pop_code_to_name <- setNames(pop_names, as.character(1:length(pop_names)))
    ar_means$Pop <- pop_code_to_name[ar_means$Variable]
    
    # Reorder Ar to match original population order
    ar_boot_vec <- ar_means$Means_Value[match(pop_names, ar_means$Pop)]
    
    # Store diversity values
    boot_ho_values[b, ] <- ho_boot
    boot_he_values[b, ] <- he_boot
    boot_ar_values[b, ] <- ar_boot_vec
    
    # Create bootstrap data frame
    df_boot <- data.frame(
      Pop = pop_names,
      Latitude = lat,
      Ho = ho_boot,
      He = he_boot,
      Ar = ar_boot_vec
    )
    
    # Fit multivariate model
    mlm_boot <- lm(cbind(Ho, He, Ar) ~ Latitude, data = df_boot)
    
    # Store coefficients
    boot_coefs[b, ] <- coef(mlm_boot)["Latitude", ]
    
    # Store multivariate statistics
    manova_sum <- summary(manova(mlm_boot))
    boot_pillai[b] <- manova_sum$stats[1, "Pillai"]
    
    wilks_boot <- anova(mlm_boot, test = "Wilks")
    boot_wilks[b] <- wilks_boot$Wilks[2]
    
    boot_slope_norm[b] <- sum(boot_coefs[b, ]^2)
    
    # Diagnostic for first 3 bootstraps
    if(b <= 3) {
      cat("\n\n=== BOOTSTRAP", b, "===")
      cat("\nHo slopes:", boot_coefs[b, "Ho"])
      cat("\nHe slopes:", boot_coefs[b, "He"])
      cat("\nAr slopes:", boot_coefs[b, "Ar"])
    }
    
  }, error = function(e) {
    if(b <= 3) cat("\nBootstrap", b, "failed:", e$message)
  })
}

close(pb)

# Remove NAs
valid <- complete.cases(boot_coefs)
boot_coefs <- boot_coefs[valid, ]
boot_pillai <- boot_pillai[valid]
boot_wilks <- boot_wilks[valid]
boot_slope_norm <- boot_slope_norm[valid]
n_effective <- length(valid[valid == TRUE])

cat("\n\nEffective bootstraps:", n_effective, "out of", nboot, "\n")

# ============================================
# PART 3: BIAS-CORRECTED RESULTS
# ============================================

# Calculate bias and bias-corrected confidence intervals
p_values <- data.frame(
  Metric = c("Ho slope", "He slope", "Ar slope", 
             "Pillai's trace", "Wilks' lambda", "Slope norm"),
  Observed = c(slope_obs_vector, pillai_obs, wilks_obs, slope_norm_obs),
  P_value = NA,
  CI_lower = NA,
  CI_upper = NA,
  Bias = NA
)

# For slopes (with bias correction)
for (i in 1:3) {
  boot_dist <- boot_coefs[, i]
  obs_val <- slope_obs_vector[i]
  
  # Calculate bias
  bias <- mean(boot_dist) - obs_val
  p_values$Bias[i] <- bias
  
  # Bias-corrected bootstrap distribution
  boot_dist_corrected <- boot_dist - bias
  
  # Confidence intervals from corrected distribution
  p_values$CI_lower[i] <- quantile(boot_dist_corrected, 0.025, na.rm = TRUE)
  p_values$CI_upper[i] <- quantile(boot_dist_corrected, 0.975, na.rm = TRUE)
  
  # P-value from centered distribution (testing against zero)
  boot_null <- boot_dist - mean(boot_dist)
  p_values$P_value[i] <- mean(abs(boot_null) >= abs(obs_val))
  
  cat("\n", names(slope_obs_vector)[i], 
      "\n  Observed:", round(obs_val, 6),
      "\n  Bootstrap mean:", round(mean(boot_dist), 6),
      "\n  Bias:", round(bias, 6),
      "\n  Bias-corrected CI: [", round(p_values$CI_lower[i], 6), ",", round(p_values$CI_upper[i], 6), "]",
      "\n  Observed inside CI:", obs_val >= p_values$CI_lower[i] && obs_val <= p_values$CI_upper[i])
}

# For Pillai's trace
bias_pillai <- mean(boot_pillai) - pillai_obs
p_values$Bias[4] <- bias_pillai
boot_pillai_corrected <- boot_pillai - bias_pillai
p_values$CI_lower[4] <- quantile(boot_pillai_corrected, 0.025, na.rm = TRUE)
p_values$CI_upper[4] <- quantile(boot_pillai_corrected, 0.975, na.rm = TRUE)
boot_null_pillai <- boot_pillai - mean(boot_pillai)
p_values$P_value[4] <- mean(boot_null_pillai >= pillai_obs)

# For Wilks' lambda (note: smaller = stronger effect)
bias_wilks <- mean(boot_wilks) - wilks_obs
p_values$Bias[5] <- bias_wilks
boot_wilks_corrected <- boot_wilks - bias_wilks
p_values$CI_lower[5] <- quantile(boot_wilks_corrected, 0.025, na.rm = TRUE)
p_values$CI_upper[5] <- quantile(boot_wilks_corrected, 0.975, na.rm = TRUE)
boot_null_wilks <- boot_wilks - mean(boot_wilks)
p_values$P_value[5] <- mean(boot_null_wilks <= wilks_obs)

# For slope norm
bias_norm <- mean(boot_slope_norm) - slope_norm_obs
p_values$Bias[6] <- bias_norm
boot_norm_corrected <- boot_slope_norm - bias_norm
p_values$CI_lower[6] <- quantile(boot_norm_corrected, 0.025, na.rm = TRUE)
p_values$CI_upper[6] <- quantile(boot_norm_corrected, 0.975, na.rm = TRUE)
boot_null_norm <- boot_slope_norm - mean(boot_slope_norm)
p_values$P_value[6] <- mean(boot_null_norm >= slope_norm_obs)

cat("\n\n========================================\n")
cat("BIAS-CORRECTED RESULTS\n")
cat("========================================\n")
print(p_values)

# ============================================
# PART 4: SAVE RESULTS
# ============================================

# Save bootstrap distributions
boot_results_df <- data.frame(
  boot_coefs,
  Pillai = boot_pillai,
  Wilks = boot_wilks,
  Slope_norm = boot_slope_norm
)
write.csv(boot_results_df, "bootstrap_distributions_pop.csv", row.names = FALSE)

# Save bias-corrected results
write.csv(p_values, "multivariate_bootstrap_results_pop.csv", row.names = FALSE)

# Save diversity value matrices (optional)
write.csv(boot_ho_values, "boot_ho_values_pop.csv", row.names = FALSE)
write.csv(boot_he_values, "boot_he_values_pop.csv", row.names = FALSE)
write.csv(boot_ar_values, "boot_ar_values_pop.csv", row.names = FALSE)

# ============================================
# PART 5: VISUALIZATIONS
# ============================================

# 1. Bootstrap distributions of slopes with bias correction info
boot_df <- as.data.frame(boot_coefs)
colnames(boot_df) <- c("Ho", "He", "Ar")
boot_long <- boot_df %>%
  pivot_longer(cols = everything(), names_to = "Index", values_to = "Slope")

p1 <- ggplot(boot_long, aes(x = Slope, fill = Index)) +
  geom_histogram(alpha = 0.6, bins = 30, position = "identity") +
  geom_vline(data = data.frame(Index = names(slope_obs_vector), 
                                obs = slope_obs_vector),
             aes(xintercept = obs), linetype = "dashed", size = 1, color = "red") +
  geom_vline(data = data.frame(Index = names(slope_obs_vector),
                                mean_slope = c(mean(boot_coefs[, "Ho"]), 
                                               mean(boot_coefs[, "He"]), 
                                               mean(boot_coefs[, "Ar"]))),
             aes(xintercept = mean_slope), linetype = "dotted", size = 0.8, color = "blue") +
  facet_wrap(~Index, scales = "free") +
  labs(title = "Bootstrap Distributions of Slopes (Population Level)",
       subtitle = "Red dashed = observed slope, Blue dotted = bootstrap mean",
       x = "Slope", y = "Frequency") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("Bootstrap_slopes_pop.png", p1, width = 10, height = 6, dpi = 300)

# 2. Multivariate statistics distributions with bias correction
# Calculate bias-corrected values for plotting
pillai_corrected <- boot_pillai - bias_pillai
wilks_corrected <- boot_wilks - bias_wilks
norm_corrected <- boot_slope_norm - bias_norm

png("Multivariate_distr_pop.png", width = 12, height = 4, units = "in", res = 300)
par(mfrow = c(1, 3))

hist(pillai_corrected, main = "Pillai's Trace (bias-corrected)", 
     xlab = "Value", breaks = 30, col = "lightblue")
abline(v = pillai_obs, col = "red", lwd = 2, lty = 2)
abline(v = quantile(pillai_corrected, c(0.025, 0.975)), col = "blue", lty = 2)

hist(wilks_corrected, main = "Wilks' Lambda (bias-corrected)", 
     xlab = "Value", breaks = 30, col = "lightgreen")
abline(v = wilks_obs, col = "red", lwd = 2, lty = 2)
abline(v = quantile(wilks_corrected, c(0.025, 0.975)), col = "blue", lty = 2)

hist(norm_corrected, main = "Slope Norm (bias-corrected)", 
     xlab = "Value", breaks = 30, col = "lightcoral")
abline(v = slope_norm_obs, col = "red", lwd = 2, lty = 2)
abline(v = quantile(norm_corrected, c(0.025, 0.975)), col = "blue", lty = 2)

dev.off()

# 3. Bivariate relationship between indices
png("relationships_indexes_pop.png", width = 8, height = 8, units = "in", res = 300)
pairs(df_obs[, c("Ho", "He", "Ar")], 
      main = "Relationships between Genetic Diversity Indices (Population Level)",
      pch = 19, col = "blue", cex = 1.5)
dev.off()

# 4. Multivariate response plot
df_long_obs <- df_obs %>%
  pivot_longer(cols = c(Ho, He, Ar), 
               names_to = "Index", values_to = "Value")

p2 <- ggplot(df_long_obs, aes(x = Latitude, y = Value, color = Index)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2) +
  labs(title = "Multivariate Response to Latitude (Population Level)",
       x = "Latitude", y = "Genetic Diversity Value") +
  theme_minimal() +
  scale_color_manual(values = c("Ho" = "blue", "He" = "red", "Ar" = "green"))

ggsave("predictions_pop.png", p2, width = 10, height = 6, dpi = 300)

# 5. Bias-corrected confidence intervals plot
ci_df <- data.frame(
  Index = c("Ho", "He", "Ar", "Pillai", "Wilks", "Slope_norm"),
  Observed = c(slope_obs_vector, pillai_obs, wilks_obs, slope_norm_obs),
  CI_lower = p_values$CI_lower[1:6],
  CI_upper = p_values$CI_upper[1:6]
)

# Normalize Wilks for better visualization (since it's on different scale)
ci_df_norm <- ci_df
ci_df_norm$Observed_norm <- ci_df_norm$Observed
ci_df_norm$CI_lower_norm <- ci_df_norm$CI_lower
ci_df_norm$CI_upper_norm <- ci_df_norm$CI_upper

p3 <- ggplot(ci_df_norm[1:3,], aes(x = Index, y = Observed)) +
  geom_point(size = 4, color = "red") +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.2, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(title = "Bias-Corrected 95% Confidence Intervals for Slopes",
       subtitle = "Red points = observed slopes, Error bars = bias-corrected 95% CI",
       x = "Genetic Diversity Index", y = "Slope (Latitude effect)") +
  theme_minimal()

ggsave("bias_corrected_CIs_pop.png", p3, width = 6, height = 5, dpi = 300)

# ============================================
# PART 6: SUMMARY OUTPUT
# ============================================

cat("\n\n========================================\n")
cat("MULTIVARIATE POPULATION ANALYSIS SUMMARY\n")
cat("========================================\n\n")

cat("Observed slope vector (Latitude effect on each index):\n")
print(round(slope_obs_vector, 6))

cat("\nMultivariate test statistics:\n")
cat("  Pillai's trace:", round(pillai_obs, 6), 
    "(bootstrap p =", round(p_values$P_value[4], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[4], 5), ",", round(p_values$CI_upper[4], 5), "])\n")
cat("  Wilks' lambda:", round(wilks_obs, 6), 
    "(bootstrap p =", round(p_values$P_value[5], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[5], 5), ",", round(p_values$CI_upper[5], 5), "])\n")
cat("  Slope norm:", round(slope_norm_obs, 6), 
    "(bootstrap p =", round(p_values$P_value[6], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[6], 6), ",", round(p_values$CI_upper[6], 6), "])\n")

cat("\nBootstrap bias information:\n")
cat("  Ho bias:", round(p_values$Bias[1], 6), "\n")
cat("  He bias:", round(p_values$Bias[2], 6), "\n")
cat("  Ar bias:", round(p_values$Bias[3], 6), "\n")
cat("  Pillai bias:", round(p_values$Bias[4], 6), "\n")
cat("  Wilks bias:", round(p_values$Bias[5], 6), "\n")
cat("  Slope norm bias:", round(p_values$Bias[6], 6), "\n")

cat("\nInterpretation:\n")
if (p_values$P_value[4] < 0.05) {
  cat("- Significant multivariate effect of latitude detected (Pillai's trace)\n")
} else {
  cat("- No significant multivariate effect of latitude detected (Pillai's trace)\n")
}

if (p_values$P_value[5] < 0.05) {
  cat("- Significant multivariate effect of latitude detected (Wilks' lambda)\n")
} else {
  cat("- No significant multivariate effect of latitude detected (Wilks' lambda)\n")
}

if (any(p_values$P_value[1:3] < 0.05)) {
  cat("\nSignificant univariate effects detected for:\n")
  if (p_values$P_value[1] < 0.05) cat("  * Ho (observed heterozygosity): p =", round(p_values$P_value[1], 4), "\n")
  if (p_values$P_value[2] < 0.05) cat("  * He (expected heterozygosity): p =", round(p_values$P_value[2], 4), "\n")
  if (p_values$P_value[3] < 0.05) cat("  * Ar (allelic richness): p =", round(p_values$P_value[3], 4), "\n")
} else {
  cat("\nNo significant univariate effects detected\n")
}

cat("\nNote: Bias correction was applied to confidence intervals to account for\n")
cat("systematic underestimation/overestimation of statistics by the bootstrap procedure.\n")
cat("P-values are based on bootstrap distributions centered at zero.\n")
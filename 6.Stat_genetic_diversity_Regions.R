# ============================================
# COMPLETE SCRIPT WITH BIAS CORRECTION
# ============================================

library(tibble)
library(tidyr)
library(dplyr)
library(ggplot2)
library(hierfstat)

# ============================================
# PART 1: LOAD DATA AND CALCULATE OBSERVED VALUES
# ============================================

lat <- c(43.185539, 41.62792, 38.727714)
region_names <- c("NORTHERN", "CENTRAL", "SOUTHERN")

# Read raw data for manual conversion
raw_lines <- readLines("nucella_indepsnps_ordered_reg.DAT")
header_end <- which(grepl("^3113687:127:+", raw_lines))[1]
start_line <- header_end + 1
first_data_line <- readLines("nucella_indepsnps_ordered_reg.DAT", n = start_line)[start_line]
n_cols <- length(strsplit(first_data_line, "\\s+")[[1]])

dat <- read.table("nucella_indepsnps_ordered_reg.DAT", skip = start_line - 1, 
                  colClasses = rep("character", n_cols), header = FALSE)
colnames(dat) <- c("pop", paste0("locus", 1:(ncol(dat) - 1)))

# Convert data for observed values
dat_num <- dat
dat_num$pop <- as.numeric(as.factor(dat_num$pop))
dat_num[,-1] <- lapply(dat_num[,-1], as.numeric)
dat_num[,-1] <- lapply(dat_num[,-1, drop = FALSE], function(x) {
  x_char <- as.character(x)
  x_char[nchar(x_char) != 4] <- NA
  as.numeric(x_char)
})

# Calculate observed indices
ho_obs <- Ho(dat_num)
he_obs <- Hs(dat_num)
ar_result_obs <- allelic.richness(dat_num)
ar_matrix_obs <- as.data.frame(ar_result_obs[["Ar"]])
colnames(ar_matrix_obs) <- c("1", "2", "3")

# Calculate mean Ar across loci
ar_long_obs <- ar_matrix_obs %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

ar_means_obs <- ar_long_obs %>%
  group_by(Variable) %>%
  summarise(Means_Value = mean(Value, na.rm = TRUE))

# Map to regions and reorder
pop_to_region <- c("1" = "NORTHERN", "2" = "CENTRAL", "3" = "SOUTHERN")
ar_means_obs$Region <- pop_to_region[ar_means_obs$Variable]
region_order <- c("NORTHERN", "CENTRAL", "SOUTHERN")
ar_obs <- ar_means_obs$Means_Value[match(region_order, ar_means_obs$Region)]

# Get Ho and He in region order
names(ho_obs) <- pop_to_region[as.character(1:3)]
names(he_obs) <- pop_to_region[as.character(1:3)]
ho_obs <- ho_obs[region_order]
he_obs <- he_obs[region_order]

# Create observed data frame
df_obs <- data.frame(
  Region = region_order,
  Latitude = lat,
  Ho = ho_obs,
  He = he_obs,
  Ar = ar_obs
)

# Fit models
lm_ho <- lm(Ho ~ Latitude, data = df_obs)
lm_he <- lm(He ~ Latitude, data = df_obs)
lm_ar <- lm(Ar ~ Latitude, data = df_obs)

slope_obs_ho <- coef(lm_ho)[2]
slope_obs_he <- coef(lm_he)[2]
slope_obs_ar <- coef(lm_ar)[2]
slope_obs_vector <- c(Ho = slope_obs_ho, He = slope_obs_he, Ar = slope_obs_ar)
slope_norm_obs <- sum(slope_obs_vector^2)
combined_r2 <- mean(c(summary(lm_ho)$r.squared, summary(lm_he)$r.squared, summary(lm_ar)$r.squared))

# ============================================
# PART 2: BOOTSTRAP
# ============================================

pop_codes <- unique(dat$pop)
pop_sizes <- table(dat$pop)

nboot <- 1000 
set.seed(42)

# Storage matrices
boot_coefs <- matrix(NA, nrow = nboot, ncol = 3)
colnames(boot_coefs) <- c("Ho", "He", "Ar")

boot_ar_values <- matrix(NA, nrow = nboot, ncol = 3)
colnames(boot_ar_values) <- region_order

boot_slope_norm <- numeric(nboot)
boot_combined_r2 <- numeric(nboot)

pb <- txtProgressBar(min = 0, max = nboot, style = 3)

for (b in 1:nboot) {
  setTxtProgressBar(pb, b)
  
  dat_boot_list <- list()
  for(pop in pop_codes) {
    pop_indices <- which(dat$pop == pop)
    pop_data <- dat[pop_indices, ]
    boot_idx <- sample(1:nrow(pop_data), size = nrow(pop_data), replace = TRUE)
    dat_boot_list[[pop]] <- pop_data[boot_idx, ]
  }
  dat_boot <- do.call(rbind, dat_boot_list)
  
  dat_boot_num <- dat_boot
  dat_boot_num$pop <- as.numeric(dat_boot_num$pop)
  dat_boot_num[,-1] <- lapply(dat_boot_num[,-1], as.numeric)
  dat_boot_num[,-1] <- lapply(dat_boot_num[,-1, drop = FALSE], function(x) {
    x_char <- as.character(x)
    x_char[nchar(x_char) != 4] <- NA
    as.numeric(x_char)
  })
  
  tryCatch({
    ho_pop <- Ho(dat_boot_num)
    he_pop <- Hs(dat_boot_num)
    
    ar_result <- allelic.richness(dat_boot_num)
    ar_matrix <- as.data.frame(ar_result[["Ar"]])
    colnames(ar_matrix) <- as.character(1:ncol(ar_matrix))
    
    ar_long <- ar_matrix %>%
      pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")
    
    ar_means <- ar_long %>%
      group_by(Variable) %>%
      summarise(Means_Value = mean(Value, na.rm = TRUE))
    
    ar_means$Region <- pop_to_region[ar_means$Variable]
    ar_values <- ar_means$Means_Value[match(region_order, ar_means$Region)]
    
    boot_ar_values[b, ] <- ar_values
    
    names(ho_pop) <- pop_to_region[as.character(1:3)]
    names(he_pop) <- pop_to_region[as.character(1:3)]
    ho_values <- ho_pop[region_order]
    he_values <- he_pop[region_order]
    
    df_boot <- data.frame(
      Region = region_order,
      Latitude = lat,
      Ho = ho_values,
      He = he_values,
      Ar = ar_values
    )
    
    boot_coefs[b, "Ho"] <- coef(lm(Ho ~ Latitude, data = df_boot))[2]
    boot_coefs[b, "He"] <- coef(lm(He ~ Latitude, data = df_boot))[2]
    boot_coefs[b, "Ar"] <- coef(lm(Ar ~ Latitude, data = df_boot))[2]
    
    boot_slope_norm[b] <- sum(boot_coefs[b, ]^2)
    boot_combined_r2[b] <- mean(c(
      summary(lm(Ho ~ Latitude, data = df_boot))$r.squared,
      summary(lm(He ~ Latitude, data = df_boot))$r.squared,
      summary(lm(Ar ~ Latitude, data = df_boot))$r.squared
    ))
    
  }, error = function(e) {})
}

close(pb)

# Remove NAs
valid <- complete.cases(boot_coefs)
boot_coefs <- boot_coefs[valid, ]
boot_ar_values <- boot_ar_values[valid, ]
boot_slope_norm <- boot_slope_norm[valid]
boot_combined_r2 <- boot_combined_r2[valid]
n_effective <- nrow(boot_coefs)

cat("\n\nEffective bootstraps:", n_effective, "\n")

# ============================================
# PART 3: BIAS-CORRECTED RESULTS
# ============================================

p_values <- data.frame(
  Metric = c("Ho slope", "He slope", "Ar slope", "Slope norm", "Combined R²"),
  Observed = c(slope_obs_vector, slope_norm_obs, combined_r2),
  P_value = NA,
  CI_lower = NA,
  CI_upper = NA
)

for (i in 1:3) {
  boot_dist <- boot_coefs[, i]
  obs_val <- slope_obs_vector[i]
  
  # Bias correction
  bias <- mean(boot_dist) - obs_val
  boot_dist_corrected <- boot_dist - bias
  
  p_values$CI_lower[i] <- quantile(boot_dist_corrected, 0.025)
  p_values$CI_upper[i] <- quantile(boot_dist_corrected, 0.975)
  
  # P-value from centered distribution
  boot_null <- boot_dist - mean(boot_dist)
  p_values$P_value[i] <- mean(abs(boot_null) >= abs(obs_val))
}

# Slope norm bias correction
bias_norm <- mean(boot_slope_norm) - slope_norm_obs
boot_norm_corrected <- boot_slope_norm - bias_norm
p_values$CI_lower[4] <- quantile(boot_norm_corrected, 0.025)
p_values$CI_upper[4] <- quantile(boot_norm_corrected, 0.975)
boot_null_norm <- boot_slope_norm - mean(boot_slope_norm)
p_values$P_value[4] <- mean(boot_null_norm >= slope_norm_obs)

# Combined R²
if(abs(mean(boot_combined_r2) - combined_r2) < 0.05) {
  boot_r2_null <- boot_combined_r2 - mean(boot_combined_r2)
  p_values$P_value[5] <- mean(boot_r2_null >= combined_r2)
} else {
  p_values$P_value[5] <- mean(boot_combined_r2 >= combined_r2)
}
p_values$CI_lower[5] <- quantile(boot_combined_r2, 0.025)
p_values$CI_upper[5] <- quantile(boot_combined_r2, 0.975)

# ============================================
# PART 4: SAVE BOOTSTRAP MATRICES
# ============================================

# Reconstruct results_ho, results_he, results_ar from bootstrap values
# Note: You'll need to store these during bootstrap if you want them
# For now, we'll save what we have

# Save slopes
slopes_df <- data.frame(
  Bootstrap = 1:n_effective,
  Ho_slope = boot_coefs[, "Ho"],
  He_slope = boot_coefs[, "He"],
  Ar_slope = boot_coefs[, "Ar"],
  Slope_norm = boot_slope_norm,
  Combined_R2 = boot_combined_r2
)
write.csv(slopes_df, "bootstrap_slopes_regional.csv", row.names = FALSE)

# Save bootstrap distributions
boot_distributions <- data.frame(
  Ho_slope = boot_coefs[, "Ho"],
  He_slope = boot_coefs[, "He"],
  Ar_slope = boot_coefs[, "Ar"],
  Slope_norm = boot_slope_norm,
  Combined_R2 = boot_combined_r2
)
write.csv(boot_distributions, "bootstrap_distributions_regional.csv", row.names = FALSE)

# Save Ar values from bootstrap (if stored)
if(!all(is.na(boot_ar_values))) {
  ar_boot_df <- as.data.frame(t(boot_ar_values))
  colnames(ar_boot_df) <- paste0("boot_", 1:n_effective)
  rownames(ar_boot_df) <- region_order
  write.csv(ar_boot_df, "ar_bootstrap_values_regional.csv", row.names = TRUE)
}

# Save results summary
write.csv(p_values, "regional_bootstrap_results.csv", row.names = FALSE)

# ============================================
# PART 5: VISUALIZATIONS
# ============================================

# Custom colors for regions
custom_colors <- c("NORTHERN" = "dodgerblue", 
                   "CENTRAL" = "mediumorchid", 
                   "SOUTHERN" = "mediumseagreen")

# 1. Plot all three indices together with observed data
df_long_obs <- df_obs %>%
  pivot_longer(cols = c(Ho, He, Ar), 
               names_to = "Index", values_to = "Value")

# Create equation labels for each index
eq_ho <- paste0("Ho: y = ", round(slope_obs_ho, 4), "x + ", round(coef(lm_ho)[1], 4))
eq_he <- paste0("He: y = ", round(slope_obs_he, 4), "x + ", round(coef(lm_he)[1], 4))
eq_ar <- paste0("Ar: y = ", round(slope_obs_ar, 4), "x + ", round(coef(lm_ar)[1], 4))

p1 <- ggplot(df_long_obs, aes(x = Latitude, y = Value, color = Region, shape = Index)) +
  geom_point(size = 5) +
  geom_text(aes(label = Region), vjust = -1, hjust = 0.5, show.legend = FALSE, size = 3) +
  geom_smooth(aes(linetype = Index), method = "lm", se = FALSE, color = "black", alpha = 0.5) +
  scale_color_manual(values = custom_colors) +
  scale_shape_manual(values = c("Ho" = 16, "He" = 17, "Ar" = 15)) +
  scale_linetype_manual(values = c("Ho" = "solid", "He" = "dashed", "Ar" = "dotted")) +
  labs(title = "Regional Genetic Diversity vs Latitude",
       subtitle = paste("Multivariate slope norm =", round(slope_norm_obs, 4),
                        "(p =", round(p_values$P_value[4], 4), ")"),
       x = "Latitude", y = "Genetic Diversity Value",
       color = "Region", shape = "Index", linetype = "Index") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("regional_multivariate_plot.png", p1, width = 10, height = 6, dpi = 300)

# 2. Bootstrap distribution of multivariate test statistic (slope norm)
p2 <- ggplot(data.frame(slope_norm = boot_slope_norm), aes(x = slope_norm)) +
  geom_histogram(fill = "lightblue", color = "black", bins = 30, alpha = 0.7) +
  geom_vline(xintercept = slope_norm_obs, color = "red", linetype = "dashed", size = 1) +
  geom_vline(xintercept = quantile(boot_slope_norm, c(0.025, 0.975)), 
             color = "blue", linetype = "dotted", size = 0.8) +
  annotate("text", x = slope_norm_obs, y = max(hist(boot_slope_norm, plot = FALSE)$counts), 
           label = "Observed", color = "red", hjust = -0.2) +
  labs(title = "Bootstrap Distribution of Multivariate Test Statistic",
       subtitle = paste("Bias-corrected p-value =", round(p_values$P_value[4], 4),
                        "\n95% CI: [", round(p_values$CI_lower[4], 5), ",", round(p_values$CI_upper[4], 5), "]"),
       x = "Slope Norm", y = "Frequency") +
  theme_minimal()

ggsave("bootstrap_slope_norm.png", p2, width = 8, height = 5, dpi = 300)

# 3. Bootstrap distributions of individual slopes (bias-corrected)
boot_df <- as.data.frame(boot_coefs)
boot_long <- boot_df %>%
  pivot_longer(cols = everything(), names_to = "Index", values_to = "Slope")

# Calculate bias for each slope for annotation
bias_ho <- mean(boot_coefs[, "Ho"]) - slope_obs_ho
bias_he <- mean(boot_coefs[, "He"]) - slope_obs_he
bias_ar <- mean(boot_coefs[, "Ar"]) - slope_obs_ar

p3 <- ggplot(boot_long, aes(x = Slope, fill = Index)) +
  geom_histogram(alpha = 0.6, bins = 25, position = "identity") +
  geom_vline(data = data.frame(Index = names(slope_obs_vector), 
                                obs = slope_obs_vector),
             aes(xintercept = obs), linetype = "dashed", size = 1, color = "red") +
  geom_vline(data = data.frame(Index = names(slope_obs_vector),
                                mean_slope = c(mean(boot_coefs[, "Ho"]), 
                                               mean(boot_coefs[, "He"]), 
                                               mean(boot_coefs[, "Ar"]))),
             aes(xintercept = mean_slope), linetype = "dotted", size = 0.8, color = "blue") +
  facet_wrap(~Index, scales = "free") +
  scale_fill_manual(values = c("Ho" = "skyblue", "He" = "lightgreen", "Ar" = "lightcoral")) +
  labs(title = "Bootstrap Distributions of Regional Slopes",
       subtitle = "Red dashed = observed slope, Blue dotted = bootstrap mean",
       x = "Slope", y = "Frequency") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("bootstrap_slope_distributions.png", p3, width = 10, height = 6, dpi = 300)

# 4. Bias-corrected confidence intervals plot
ci_df <- data.frame(
  Index = c("Ho", "He", "Ar"),
  Observed = c(slope_obs_ho, slope_obs_he, slope_obs_ar),
  CI_lower = p_values$CI_lower[1:3],
  CI_upper = p_values$CI_upper[1:3]
)

p4 <- ggplot(ci_df, aes(x = Index, y = Observed)) +
  geom_point(size = 4, color = "red") +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper), width = 0.2, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(title = "Bias-Corrected 95% Confidence Intervals for Slopes",
       subtitle = "Red points = observed slopes, Error bars = bias-corrected 95% CI",
       x = "Genetic Diversity Index", y = "Slope (Latitude effect)") +
  theme_minimal()

ggsave("bias_corrected_CIs.png", p4, width = 6, height = 5, dpi = 300)

# Print plots
print(p1)
print(p2)
print(p3)
print(p4)

# ============================================
# PART 6: SUMMARY OUTPUT
# ============================================

cat("\n\n========================================\n")
cat("MULTIVARIATE REGIONAL ANALYSIS SUMMARY\n")
cat("========================================\n\n")

cat("Observed regional data:\n")
print(df_obs)

cat("\nUnivariate linear models:\n")
cat("  Ho: slope =", round(slope_obs_ho, 6), 
    "(p =", round(p_values$P_value[1], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[1], 5), ",", round(p_values$CI_upper[1], 5), "])\n")
cat("  He: slope =", round(slope_obs_he, 6), 
    "(p =", round(p_values$P_value[2], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[2], 5), ",", round(p_values$CI_upper[2], 5), "])\n")
cat("  Ar: slope =", round(slope_obs_ar, 6), 
    "(p =", round(p_values$P_value[3], 4), 
    ", bias-corrected CI: [", round(p_values$CI_lower[3], 5), ",", round(p_values$CI_upper[3], 5), "])\n")

cat("\nMultivariate test statistic (slope norm = Σβ²):\n")
cat("  Observed:", round(slope_norm_obs, 6), "\n")
cat("  Bootstrap p-value:", round(p_values$P_value[4], 4), "\n")
cat("  Bias-corrected 95% CI: [", round(p_values$CI_lower[4], 6), ",", round(p_values$CI_upper[4], 6), "]\n")

cat("\nCombined mean R²:\n")
cat("  Observed:", round(combined_r2, 4), "\n")
cat("  Bootstrap p-value:", round(p_values$P_value[5], 4), "\n")
cat("  95% CI: [", round(p_values$CI_lower[5], 4), ",", round(p_values$CI_upper[5], 4), "]\n")

cat("\nBootstrap bias information:\n")
cat("  Ho bias (bootstrap mean - observed):", round(mean(boot_coefs[, "Ho"]) - slope_obs_ho, 6), "\n")
cat("  He bias:", round(mean(boot_coefs[, "He"]) - slope_obs_he, 6), "\n")
cat("  Ar bias:", round(mean(boot_coefs[, "Ar"]) - slope_obs_ar, 6), "\n")
cat("  Slope norm bias:", round(mean(boot_slope_norm) - slope_norm_obs, 6), "\n")

cat("\nInterpretation:\n")
if (p_values$P_value[4] < 0.05) {
  cat("- SIGNIFICANT multivariate effect of latitude detected at regional level\n")
  cat("  (slope norm =", round(slope_norm_obs, 4), ", p =", round(p_values$P_value[4], 4), ")\n")
} else {
  cat("- NO significant multivariate effect of latitude detected at regional level\n")
  cat("  (slope norm =", round(slope_norm_obs, 4), ", p =", round(p_values$P_value[4], 4), ")\n")
}

if (any(p_values$P_value[1:3] < 0.05)) {
  cat("\nSignificant univariate regional effects detected for:\n")
  if (p_values$P_value[1] < 0.05) cat("  * Ho (observed heterozygosity): p =", round(p_values$P_value[1], 4), "\n")
  if (p_values$P_value[2] < 0.05) cat("  * He (expected heterozygosity): p =", round(p_values$P_value[2], 4), "\n")
  if (p_values$P_value[3] < 0.05) cat("  * Ar (allelic richness): p =", round(p_values$P_value[3], 4), "\n")
} else {
  cat("\nNo significant univariate regional effects detected\n")
}

cat("\nNote: Bias correction was applied to confidence intervals to account for\n")
cat("the systematic underestimation of slopes by the bootstrap procedure.\n")
cat("The p-values are based on bootstrap distributions centered at zero.\n")
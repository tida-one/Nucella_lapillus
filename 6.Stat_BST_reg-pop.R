# ============================================
# BST ANALYSIS WITH BIAS CORRECTION
# ============================================

library(hierfstat)
library(dplyr)
library(tidyr)
library(ggplot2)

# ============================================
# PART 1: REGIONAL LEVEL ANALYSIS (3 regions)
# ============================================

cat("\n========================================\n")
cat("BST REGIONAL ANALYSIS (with bias correction)\n")
cat("========================================\n\n")

# Regional data
lat_reg <- c(43.185539, 41.62792, 38.727714)
region_names <- c("NORTHERN", "CENTRAL", "SOUTHERN")
custom_colors_reg <- c("NORTHERN" = "dodgerblue", 
                       "CENTRAL" = "mediumorchid", 
                       "SOUTHERN" = "mediumseagreen")

# Read and calculate BST for regions
data_reg <- read.fstat("nucella_allsnps_MAF50_ordered_reg.DAT")
bet_reg <- betas(data_reg)
obs_bst_reg <- bet_reg$betaiovl

# Linear model
lm_reg <- lm(obs_bst_reg ~ lat_reg)
slope_obs_reg <- coef(lm_reg)[2]
r2_reg <- summary(lm_reg)$r.squared

cat("Observed BST values (regional):\n")
print(data.frame(Region = region_names, Latitude = lat_reg, BST = obs_bst_reg))
cat("\nLinear model:\n")
cat("  Slope:", round(slope_obs_reg, 6), "\n")
cat("  R²:", round(r2_reg, 4), "\n")

# Bootstrap for regional BST with STRATIFIED RESAMPLING
cat("\nRunning stratified bootstrap for regional BST...\n")

# Read raw data
raw_lines_reg <- readLines("nucella_allsnps_MAF50_ordered_reg.DAT")
header_end_reg <- which(grepl("^3114107:108:+", raw_lines_reg))[1]
start_line_reg <- header_end_reg + 1
dat_reg <- read.table("nucella_allsnps_MAF50_ordered_reg.DAT", 
                      skip = start_line_reg - 1, header = FALSE)
colnames(dat_reg) <- c("pop", paste0("locus", 1:(ncol(dat_reg) - 1)))

# Get population codes and sizes
pop_codes_reg <- unique(dat_reg$pop)
pop_sizes_reg <- table(dat_reg$pop)
cat("Population sizes (regional):\n")
print(pop_sizes_reg)

# Map population codes to region names (adjust based on your data)
# Assuming pop 1 = NORTHERN, pop 2 = CENTRAL, pop 3 = SOUTHERN
pop_to_region_reg <- c("1" = "NORTHERN", "2" = "CENTRAL", "3" = "SOUTHERN")

nboot <- 1000
set.seed(42)

# Storage for bootstrap results
boot_slopes_reg <- numeric(nboot)
boot_r2_reg <- numeric(nboot)
boot_bst_matrix <- matrix(NA, nrow = nboot, ncol = 3)
colnames(boot_bst_matrix) <- region_names

pb <- txtProgressBar(min = 0, max = nboot, style = 3)

for (i in 1:nboot) {
  setTxtProgressBar(pb, i)
  
  # STRATIFIED BOOTSTRAP: Resample WITH replacement WITHIN each population
  dat_boot_list <- list()
  for(pop in pop_codes_reg) {
    pop_indices <- which(dat_reg$pop == pop)
    pop_data <- dat_reg[pop_indices, ]
    boot_idx <- sample(1:nrow(pop_data), size = nrow(pop_data), replace = TRUE)
    dat_boot_list[[pop]] <- pop_data[boot_idx, ]
  }
  resampled <- do.call(rbind, dat_boot_list)
  
  # Convert to numeric format
  resampled[,-1] <- lapply(resampled[,-1, drop = FALSE], function(x) {
    x_char <- as.character(x)
    x_char[nchar(x_char) != 4] <- NA
    as.numeric(x_char)
  })
  
  # Calculate BST
  tryCatch({
    b <- betas(resampled)
    bst_boot <- b$betaiovl
    names(bst_boot) <- pop_to_region_reg[as.character(1:3)]
    boot_bst_matrix[i, ] <- bst_boot[region_names]
    
    # Fit linear model
    lm_boot <- lm(bst_boot[region_names] ~ lat_reg)
    boot_slopes_reg[i] <- coef(lm_boot)[2]
    boot_r2_reg[i] <- summary(lm_boot)$r.squared
  }, error = function(e) {
    # Leave as NA if error
  })
}

close(pb)

# Remove NAs
valid_reg <- !is.na(boot_slopes_reg)
boot_slopes_reg <- boot_slopes_reg[valid_reg]
boot_r2_reg <- boot_r2_reg[valid_reg]
boot_bst_matrix <- boot_bst_matrix[valid_reg, ]
n_eff_reg <- sum(valid_reg)
cat("\nEffective bootstrap samples (regional):", n_eff_reg, "\n")

# Calculate bias and bias-corrected confidence intervals
bias_slope_reg <- mean(boot_slopes_reg) - slope_obs_reg
boot_slopes_corrected <- boot_slopes_reg - bias_slope_reg
ci_slope_reg <- quantile(boot_slopes_corrected, c(0.025, 0.975))

# P-value from centered distribution (testing against zero)
boot_null_slope <- boot_slopes_reg - mean(boot_slopes_reg)
pval_slope_reg <- mean(abs(boot_null_slope) >= abs(slope_obs_reg))

# For R²
bias_r2_reg <- mean(boot_r2_reg) - r2_reg
boot_r2_corrected <- boot_r2_reg - bias_r2_reg
ci_r2_reg <- quantile(boot_r2_corrected, c(0.025, 0.975))
boot_null_r2 <- boot_r2_reg - mean(boot_r2_reg)
pval_r2_reg <- mean(boot_null_r2 >= r2_reg)

cat("\n=== REGIONAL RESULTS (bias-corrected) ===\n")
cat("Slope observed:", round(slope_obs_reg, 6), "\n")
cat("Slope bootstrap mean:", round(mean(boot_slopes_reg), 6), "\n")
cat("Slope bias:", round(bias_slope_reg, 6), "\n")
cat("Slope bias-corrected 95% CI: [", round(ci_slope_reg[1], 6), ",", round(ci_slope_reg[2], 6), "]\n")
cat("Slope p-value:", round(pval_slope_reg, 4), "\n")
cat("Observed inside CI:", slope_obs_reg >= ci_slope_reg[1] && slope_obs_reg <= ci_slope_reg[2], "\n")

cat("\nR² observed:", round(r2_reg, 4), "\n")
cat("R² bootstrap mean:", round(mean(boot_r2_reg), 4), "\n")
cat("R² bias:", round(bias_r2_reg, 4), "\n")
cat("R² bias-corrected 95% CI: [", round(ci_r2_reg[1], 4), ",", round(ci_r2_reg[2], 4), "]\n")
cat("R² p-value:", round(pval_r2_reg, 4), "\n")

# Save results
results_reg <- data.frame(
  Metric = c("Slope", "R²"),
  Observed = c(slope_obs_reg, r2_reg),
  Bootstrap_Mean = c(mean(boot_slopes_reg), mean(boot_r2_reg)),
  Bias = c(bias_slope_reg, bias_r2_reg),
  P_value = c(pval_slope_reg, pval_r2_reg),
  CI_lower = c(ci_slope_reg[1], ci_r2_reg[1]),
  CI_upper = c(ci_slope_reg[2], ci_r2_reg[2])
)
write.csv(results_reg, "bst_regional_bias_corrected_results.csv", row.names = FALSE)
write.csv(data.frame(boot_slopes_reg), "bst_regional_bootstrap_slopes.csv", row.names = FALSE)
write.csv(boot_bst_matrix, "bst_regional_bootstrap_values.csv", row.names = FALSE)

# Regional plot with bias-corrected CI info
df_reg <- data.frame(Region = region_names, Latitude = lat_reg, BST = obs_bst_reg)

eq_reg <- paste0("y = ", round(slope_obs_reg, 4), "x + ", round(coef(lm_reg)[1], 4))
r2_label_reg <- paste0("R² = ", round(r2_reg, 4))

p_reg <- ggplot(df_reg, aes(x = Latitude, y = BST, color = Region)) +
  geom_point(size = 5) +
  geom_text(aes(label = Region), vjust = -1, hjust = 0.5, show.legend = FALSE) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "solid", alpha = 0.2) +
  scale_color_manual(values = custom_colors_reg) +
  annotate("text", x = max(lat_reg), y = max(obs_bst_reg), 
           label = eq_reg, hjust = 1, vjust = 1.2, size = 4) +
  annotate("text", x = max(lat_reg), y = max(obs_bst_reg) - 0.02, 
           label = r2_label_reg, hjust = 1, vjust = 2.2, size = 4) +
  annotate("text", x = min(lat_reg), y = min(obs_bst_reg), 
           label = paste("p =", round(pval_slope_reg, 4), "\nCI: [", 
                        round(ci_slope_reg[1], 3), ",", round(ci_slope_reg[2], 3), "]"), 
           hjust = 0, vjust = -0.5, size = 3.5, color = "red") +
  labs(title = "BST (Population Differentiation) vs Latitude - Regional",
       subtitle = paste("Bias-corrected p-value:", round(pval_slope_reg, 4)),
       x = "Latitude", y = "BST (β)") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("bst_regional_plot.png", p_reg, width = 8, height = 6, dpi = 300)

# ============================================
# PART 2: POPULATION LEVEL ANALYSIS (9 populations)
# ============================================

cat("\n\n========================================\n")
cat("BST POPULATION ANALYSIS (with bias correction)\n")
cat("========================================\n\n")

# Population data
lat_pop <- c(43.364069, 43.185539, 42.926033, 41.823869, 41.62792, 
             41.496471, 39.175175, 38.727714, 38.6995)
pop_names <- c("SAD", "ARO", "GAL", "ANC", "CAR", "BEL", "SRI", "GUI", "DIT")
custom_colors_pop <- c("SAD" = "lightblue", "ARO" = "dodgerblue", "GAL" = "blue4", 
                       "ANC" = "lightgreen", "CAR" = "mediumseagreen", "BEL" = "darkgreen", 
                       "SRI" = "plum1", "GUI" = "mediumorchid", "DIT" = "purple4")

# Read and calculate BST for populations
data_pop <- read.fstat("nucella_allsnps_MAF50_ordered_pop.DAT")
bet_pop <- betas(data_pop)
obs_bst_pop <- bet_pop$betaiovl

# Linear model
lm_pop <- lm(obs_bst_pop ~ lat_pop)
slope_obs_pop <- coef(lm_pop)[2]
r2_pop <- summary(lm_pop)$r.squared

cat("Observed BST values (population):\n")
print(data.frame(Population = pop_names, Latitude = lat_pop, BST = obs_bst_pop))
cat("\nLinear model:\n")
cat("  Slope:", round(slope_obs_pop, 6), "\n")
cat("  R²:", round(r2_pop, 4), "\n")

# Bootstrap for population BST with STRATIFIED RESAMPLING
cat("\nRunning stratified bootstrap for population BST...\n")

# Read raw data
raw_lines_pop <- readLines("nucella_allsnps_MAF50_ordered_pop.DAT")
header_end_pop <- which(grepl("^3114107:108:+", raw_lines_pop))[1]
start_line_pop <- header_end_pop + 1
dat_pop <- read.table("nucella_allsnps_MAF50_ordered_pop.DAT", 
                      skip = start_line_pop - 1, header = FALSE)
colnames(dat_pop) <- c("pop", paste0("locus", 1:(ncol(dat_pop) - 1)))

# Get population codes and sizes
pop_codes_pop <- unique(dat_pop$pop)
pop_sizes_pop <- table(dat_pop$pop)
cat("Population sizes:\n")
print(pop_sizes_pop)

# Map population codes to names (1-9 correspond to SAD, ARO, etc.)
pop_code_to_name <- setNames(pop_names, as.character(1:length(pop_names)))

nboot <- 1000
set.seed(42)

# Storage for bootstrap results
boot_slopes_pop <- numeric(nboot)
boot_r2_pop <- numeric(nboot)
boot_bst_matrix_pop <- matrix(NA, nrow = nboot, ncol = 9)
colnames(boot_bst_matrix_pop) <- pop_names

pb <- txtProgressBar(min = 0, max = nboot, style = 3)

for (i in 1:nboot) {
  setTxtProgressBar(pb, i)
  
  # STRATIFIED BOOTSTRAP: Resample WITH replacement WITHIN each population
  dat_boot_list <- list()
  for(pop in pop_codes_pop) {
    pop_indices <- which(dat_pop$pop == pop)
    pop_data <- dat_pop[pop_indices, ]
    boot_idx <- sample(1:nrow(pop_data), size = nrow(pop_data), replace = TRUE)
    dat_boot_list[[pop]] <- pop_data[boot_idx, ]
  }
  resampled <- do.call(rbind, dat_boot_list)
  
  # Convert to numeric format
  resampled[,-1] <- lapply(resampled[,-1, drop = FALSE], function(x) {
    x_char <- as.character(x)
    x_char[nchar(x_char) != 4] <- NA
    as.numeric(x_char)
  })
  
  # Calculate BST
  tryCatch({
    b <- betas(resampled)
    bst_boot <- b$betaiovl
    names(bst_boot) <- pop_code_to_name[as.character(1:9)]
    boot_bst_matrix_pop[i, ] <- bst_boot[pop_names]
    
    # Fit linear model
    lm_boot <- lm(bst_boot[pop_names] ~ lat_pop)
    boot_slopes_pop[i] <- coef(lm_boot)[2]
    boot_r2_pop[i] <- summary(lm_boot)$r.squared
  }, error = function(e) {
    # Leave as NA if error
  })
}

close(pb)

# Remove NAs
valid_pop <- !is.na(boot_slopes_pop)
boot_slopes_pop <- boot_slopes_pop[valid_pop]
boot_r2_pop <- boot_r2_pop[valid_pop]
boot_bst_matrix_pop <- boot_bst_matrix_pop[valid_pop, ]
n_eff_pop <- sum(valid_pop)
cat("\nEffective bootstrap samples (population):", n_eff_pop, "\n")

# Calculate bias and bias-corrected confidence intervals
bias_slope_pop <- mean(boot_slopes_pop) - slope_obs_pop
boot_slopes_corrected_pop <- boot_slopes_pop - bias_slope_pop
ci_slope_pop <- quantile(boot_slopes_corrected_pop, c(0.025, 0.975))

# P-value from centered distribution (testing against zero)
boot_null_slope_pop <- boot_slopes_pop - mean(boot_slopes_pop)
pval_slope_pop <- mean(abs(boot_null_slope_pop) >= abs(slope_obs_pop))

# For R²
bias_r2_pop <- mean(boot_r2_pop) - r2_pop
boot_r2_corrected_pop <- boot_r2_pop - bias_r2_pop
ci_r2_pop <- quantile(boot_r2_corrected_pop, c(0.025, 0.975))
boot_null_r2_pop <- boot_r2_pop - mean(boot_r2_pop)
pval_r2_pop <- mean(boot_null_r2_pop >= r2_pop)

cat("\n=== POPULATION RESULTS (bias-corrected) ===\n")
cat("Slope observed:", round(slope_obs_pop, 6), "\n")
cat("Slope bootstrap mean:", round(mean(boot_slopes_pop), 6), "\n")
cat("Slope bias:", round(bias_slope_pop, 6), "\n")
cat("Slope bias-corrected 95% CI: [", round(ci_slope_pop[1], 6), ",", round(ci_slope_pop[2], 6), "]\n")
cat("Slope p-value:", round(pval_slope_pop, 4), "\n")
cat("Observed inside CI:", slope_obs_pop >= ci_slope_pop[1] && slope_obs_pop <= ci_slope_pop[2], "\n")

cat("\nR² observed:", round(r2_pop, 4), "\n")
cat("R² bootstrap mean:", round(mean(boot_r2_pop), 4), "\n")
cat("R² bias:", round(bias_r2_pop, 4), "\n")
cat("R² bias-corrected 95% CI: [", round(ci_r2_pop[1], 4), ",", round(ci_r2_pop[2], 4), "]\n")
cat("R² p-value:", round(pval_r2_pop, 4), "\n")

# Save results
results_pop <- data.frame(
  Metric = c("Slope", "R²"),
  Observed = c(slope_obs_pop, r2_pop),
  Bootstrap_Mean = c(mean(boot_slopes_pop), mean(boot_r2_pop)),
  Bias = c(bias_slope_pop, bias_r2_pop),
  P_value = c(pval_slope_pop, pval_r2_pop),
  CI_lower = c(ci_slope_pop[1], ci_r2_pop[1]),
  CI_upper = c(ci_slope_pop[2], ci_r2_pop[2])
)
write.csv(results_pop, "bst_population_bias_corrected_results.csv", row.names = FALSE)
write.csv(data.frame(boot_slopes_pop), "bst_population_bootstrap_slopes.csv", row.names = FALSE)
write.csv(boot_bst_matrix_pop, "bst_population_bootstrap_values.csv", row.names = FALSE)

# Population plot with bias-corrected CI info
df_pop <- data.frame(Population = pop_names, Latitude = lat_pop, BST = obs_bst_pop)

eq_pop <- paste0("y = ", round(slope_obs_pop, 4), "x + ", round(coef(lm_pop)[1], 4))
r2_label_pop <- paste0("R² = ", round(r2_pop, 4))

p_pop <- ggplot(df_pop, aes(x = Latitude, y = BST, color = Population)) +
  geom_point(size = 4) +
  geom_text(aes(label = Population), vjust = -1, hjust = 0.5, show.legend = FALSE, size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "solid", alpha = 0.2) +
  scale_color_manual(values = custom_colors_pop) +
  annotate("text", x = max(lat_pop), y = max(obs_bst_pop), 
           label = eq_pop, hjust = 1, vjust = 1.2, size = 3.5) +
  annotate("text", x = max(lat_pop), y = max(obs_bst_pop) - 0.02, 
           label = r2_label_pop, hjust = 1, vjust = 2.2, size = 3.5) +
  annotate("text", x = min(lat_pop), y = min(obs_bst_pop), 
           label = paste("p =", round(pval_slope_pop, 4), "\nCI: [", 
                        round(ci_slope_pop[1], 3), ",", round(ci_slope_pop[2], 3), "]"), 
           hjust = 0, vjust = -0.5, size = 3, color = "red") +
  labs(title = "BST (Population Differentiation) vs Latitude - Population Level",
       subtitle = paste("Bias-corrected p-value:", round(pval_slope_pop, 4)),
       x = "Latitude", y = "BST (β)") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave("bst_population_plot.png", p_pop, width = 10, height = 6, dpi = 300)

# ============================================
# PART 3: BOOTSTRAP DISTRIBUTION PLOTS (BIAS-CORRECTED)
# ============================================

# Regional bootstrap distribution (bias-corrected)
boot_df_reg <- data.frame(
  raw_slope = boot_slopes_reg,
  corrected_slope = boot_slopes_reg - bias_slope_reg
)

p_hist_reg <- ggplot(boot_df_reg, aes(x = corrected_slope)) +
  geom_histogram(fill = "skyblue", color = "black", bins = 30, alpha = 0.7) +
  geom_vline(xintercept = slope_obs_reg, color = "red", linetype = "dashed", size = 1) +
  geom_vline(xintercept = ci_slope_reg, color = "blue", linetype = "dotted", size = 0.8) +
  annotate("text", x = slope_obs_reg, y = max(hist(boot_df_reg$corrected_slope, plot = FALSE)$counts), 
           label = "Observed", color = "red", hjust = -0.2) +
  labs(title = "BST Regional - Bias-Corrected Bootstrap Distribution",
       subtitle = paste("p =", round(pval_slope_reg, 4), "| 95% CI: [", 
                        round(ci_slope_reg[1], 4), ",", round(ci_slope_reg[2], 4), "]"),
       x = "Slope (bias-corrected)", y = "Frequency") +
  theme_minimal()

ggsave("bst_regional_bootstrap_hist.png", p_hist_reg, width = 8, height = 5, dpi = 300)

# Population bootstrap distribution (bias-corrected)
boot_df_pop <- data.frame(
  raw_slope = boot_slopes_pop,
  corrected_slope = boot_slopes_pop - bias_slope_pop
)

p_hist_pop <- ggplot(boot_df_pop, aes(x = corrected_slope)) +
  geom_histogram(fill = "lightgreen", color = "black", bins = 30, alpha = 0.7) +
  geom_vline(xintercept = slope_obs_pop, color = "red", linetype = "dashed", size = 1) +
  geom_vline(xintercept = ci_slope_pop, color = "blue", linetype = "dotted", size = 0.8) +
  annotate("text", x = slope_obs_pop, y = max(hist(boot_df_pop$corrected_slope, plot = FALSE)$counts), 
           label = "Observed", color = "red", hjust = -0.2) +
  labs(title = "BST Population - Bias-Corrected Bootstrap Distribution",
       subtitle = paste("p =", round(pval_slope_pop, 4), "| 95% CI: [", 
                        round(ci_slope_pop[1], 4), ",", round(ci_slope_pop[2], 4), "]"),
       x = "Slope (bias-corrected)", y = "Frequency") +
  theme_minimal()

ggsave("bst_population_bootstrap_hist.png", p_hist_pop, width = 8, height = 5, dpi = 300)

# ============================================
# PART 4: SUMMARY TABLE
# ============================================

summary_table <- data.frame(
  Level = c("Regional", "Population"),
  N = c(3, 9),
  Slope_Obs = c(slope_obs_reg, slope_obs_pop),
  Slope_Bootstrap_Mean = c(mean(boot_slopes_reg), mean(boot_slopes_pop)),
  Slope_Bias = c(bias_slope_reg, bias_slope_pop),
  Slope_p = c(pval_slope_reg, pval_slope_pop),
  Slope_CI_lower = c(ci_slope_reg[1], ci_slope_pop[1]),
  Slope_CI_upper = c(ci_slope_reg[2], ci_slope_pop[2]),
  R2_Obs = c(r2_reg, r2_pop),
  R2_p = c(pval_r2_reg, pval_r2_pop)
)

cat("\n\n========================================\n")
cat("BST ANALYSIS SUMMARY (BIAS-CORRECTED)\n")
cat("========================================\n\n")
print(summary_table)

write.csv(summary_table, "bst_analysis_summary.csv", row.names = FALSE)

# Print plots
print(p_reg)
print(p_pop)
print(p_hist_reg)
print(p_hist_pop)
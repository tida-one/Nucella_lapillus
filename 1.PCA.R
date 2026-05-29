# Load necessary libraries
library(ggplot2)
library(dplyr)

# Load the PCA results
pca_data <- read.table("nucella_imput-20.eigenvec", header = FALSE)
colnames(pca_data) <- c("FID", "IID", paste0("PC", 1:20))  # Assuming 10 PCs, adjust if needed

# Optionally, load the population information from the .fam file
fam_data <- read.table("nucella.fam", header = FALSE)
colnames(fam_data) <- c("FID", "IID")

pca_data[, 1] <- fam_data[, 1]
# Merge PCA results with population information (assuming column FID corresponds to population)
#pca_data <- merge(pca_data, fam_data[, c("FID", "IID")], by = c("FID", "IID"))

# Visualize the first two principal components (PC1 vs. PC2) using ggplot2
pca_data[, 1] <- factor(pca_data[, 1], levels = c("SAD","ARO","GAL","ANC","CAR","BEL","SRI","GUI","DIT"))


ggplot(pca_data, aes(x = PC1, y = PC2, color = factor(FID))) +
  geom_point(alpha = 0.7) +
  labs(x = "PC1", y = "PC2", color = "Population") +
  theme_minimal() +
  theme(legend.position = "right") +
  scale_color_manual(values = c("lightblue", "dodgerblue", "blue4", "lightgreen", "mediumseagreen", "darkgreen", "plum1", "mediumorchid", "purple4"))

ggplot(pca_data, aes(x = PC1, y = PC3, color = factor(FID))) +
  geom_point(alpha = 0.7) +
  labs(x = "PC1", y = "PC3", color = "Population") +
  theme_minimal() +
  theme(legend.position = "right") +
  scale_color_manual(values = c("lightblue", "dodgerblue", "blue4", "lightgreen", "mediumseagreen", "darkgreen", "plum1", "mediumorchid", "purple4"))

ggplot(pca_data, aes(x = PC1, y = PC4, color = factor(FID))) +
  geom_point(alpha = 0.7) +
  labs(x = "PC1", y = "PC4", color = "Population") +
  theme_minimal() +
  theme(legend.position = "right") +
  scale_color_manual(values = c("lightblue", "dodgerblue", "blue4", "lightgreen", "mediumseagreen", "darkgreen", "plum1", "mediumorchid", "purple4"))

ggplot(pca_data, aes(x = PC2, y = PC3, color = factor(FID))) +
  geom_point(alpha = 0.7) +
  labs(x = "PC2", y = "PC3", color = "Population") +
  theme_minimal() +
  theme(legend.position = "right") +
  scale_color_manual(values = c("lightblue", "dodgerblue", "blue4", "lightgreen", "mediumseagreen", "darkgreen", "plum1", "mediumorchid", "purple4"))

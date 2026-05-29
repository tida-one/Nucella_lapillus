library(hierfstat)
library(dplyr)
library(ggplot2)

#REGIONAL LEVEL
##BST
lat <- c(43.185539, 41.62792, 38.727714)

data <- read.fstat("nucella_allsnps_MAF50_ordered_reg.DAT")
betreg <- betas(data) #,nboot=1000,lim=c(0.025,0.975),diploid=TRUE,betaijT=FALSE)
obs <- betreg$betaiovl
modellin <- lm(obs~lat)
slope_obs<- summary(modellin)[[4]][2,1]
plot((obs~lat))
##> slope_obs
##[1] -0.0942285
##Call:
##  lm(formula = obs ~ lat)

#Coefficients:
##  (Intercept)          lat  
##4.02830     -0.09423  

eq_ar <- paste0("y = ", round(coef(modellin)[2], 3), "x + ", round(coef(modellin)[1], 3))
r2_ar <- paste0("R² = ", round(summary(modellin)$r.squared, 3))

##> eq_ar
##[1] "y = -0.094x + 4.028"
##> r2_ar
##[1] "R² = 0.868"

custom_colors <- c("CENTRAL" = "mediumorchid", "SOUTHERN" = "mediumseagreen", "NORTHERN" = "dodgerblue")
df_obs <- data.frame(
  Region = c("NORTHERN", "CENTRAL", "SOUTHERN"),
  Latitude = c(43.185539,41.62792,38.727714),
  BST = obs)

ggplot(df_obs, aes(x = lat, y = obs, color = Region)) +
  geom_point(size = 4) +
  geom_text(aes(label = Region), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$obs), label = eq_ho, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$obs), label = r2_ho, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "BST vs Latitude",
    x = "Latitude",
    y = "BST",
    color = "Region"
  ) +
  theme_minimal()


                          ###############################################

##Ho, He, Ar
data <- read.fstat("nucella_indepsnps_ordered_reg.DAT")
lat <- c(43.185539,41.62792,38.727714)
ho <-Ho(data,diploid=TRUE,digits=4)
he <-Hs(data,diploid=TRUE,digits=4)
ar <-allelic.richness(data,min.n=NULL,diploid=TRUE)
dim(data)
colnames(ar[["Ar"]]) <- c("NORTHERN", "CENTRAL", "SOUTHERN")
arreg <- as.data.frame(ar[["Ar"]])
arreg <- arreg %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

means <- arreg %>%
  group_by(Variable) %>%
  summarise(Means_Value = mean(Value, na.rm=TRUE)) %>%
  mutate(x_numeric = as.numeric(as.factor(Variable)))



df_obs <- data.frame(
  Pop = c("NORTHERN", "CENTRAL", "SOUTHERN"),
  Latitude = c(43.185539,41.62792,38.727714),
  Ho = ho,
  He = he,
  Ar = c(means$Means_Value[2],means$Means_Value[1],means$Means_Value[3])
)




# Create a named color vector
custom_colors <- c("CENTRAL" = "mediumorchid", "SOUTHERN" = "mediumseagreen", "NORTHERN" = "dodgerblue")


# Linear model Ho
model_ho <- lm(Ho ~ Latitude, data = df_obs)
slope_obs_ho<- summary(model_ho)[[4]][2,1]
eq_ho <- paste0("y = ", round(coef(model_ho)[2], 3), "x + ", round(coef(model_ho)[1], 3))
r2_ho <- paste0("R² = ", round(summary(model_ho)$r.squared, 3))
plot(df_obs$Ho ~ df_obs$Latitude)
# Linear model He
model_he <- lm(He ~ Latitude, data = df_obs)
slope_obs_he<- summary(model_he)[[4]][2,1]
eq_he <- paste0("y = ", round(coef(model_he)[2], 3), "x + ", round(coef(model_he)[1], 3))
r2_he <- paste0("R² = ", round(summary(model_he)$r.squared, 3))
plot(df_obs$He ~ df_obs$Latitude)
df_long <- df_obs %>%
  pivot_longer(cols = c(Ho, He), names_to = "Metric", values_to = "Heterozygosity")

# Linear model Ar
model_ar <- lm(Ar ~ Latitude, data = df_obs)
slope_obs_ar<- summary(model_ar)[[4]][2,1]
eq_ar <- paste0("y = ", round(coef(model_ar)[2], 3), "x + ", round(coef(model_ar)[1], 3))
r2_ar <- paste0("R² = ", round(summary(model_ar)$r.squared, 3))


###TWO GRAPH OPTION
# Plot Ho

ggplot(df_obs, aes(x = Latitude, y = Ho, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$Ho), label = eq_ho, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$Ho), label = r2_ho, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Observed Heterozygosity vs Latitude",
    x = "Latitude",
    y = "Observed Heterozygosity (Ho)",
    color = "Site"
  ) +
  theme_minimal()


# Plot He

ggplot(df_obs, aes(x = Latitude, y = He, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$He), label = eq_he, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$He), label = r2_he, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Expected Heterozygosity vs Latitude",
    x = "Latitude",
    y = "Expected Heterozygosity (He)",
    color = "Pop"
  ) +
  theme_minimal()

# Plot Ar

ggplot(df_obs, aes(x = Latitude, y = Ar, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = 1.5, label = eq_ar, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = 1.4, label = r2_ar, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Allelic richness vs Latitude",
    x = "Latitude",
    y = "Allelic Richness (Ar)",
    color = "Pop"
  ) +
  theme_minimal()




#########################################################################

#POPULATION LEVEL
##BST
lat <- c(43.364069,43.185539,42.926033,41.823869,41.62792,41.496471,39.175175,38.727714,38.6995)

data <- read.fstat("nucella_allsnps_MAF50_ordered_pop.DAT")
betpop <- betas(data,nboot=1000,lim=c(0.025,0.975),diploid=TRUE,betaijT=FALSE)
obs <- betpop$betaiovl
modellinpop <- lm(obs~lat)
slope_obs<- summary(modellinpop)[[4]][2,1]
plot((obs~lat))

##Call:
##  lm(formula = obs ~ lat)
##Coefficients:
 ## (Intercept)          lat  
##3.60344     -0.08284  

eq_ar <- paste0("y = ", round(coef(modellinpop)[2], 3), "x + ", round(coef(modellinpop)[1], 3))
r2_ar <- paste0("R² = ", round(summary(modellinpop)$r.squared, 3))
#> eq_ar
#[1] "y = -0.083x + 3.603"
#> r2_ar
#[1] "R² = 0.497"

custom_colors <- c("SAD"="lightblue", "ARO"="dodgerblue", "GAL"="blue4", "ANC"="lightgreen", "CAR"="mediumseagreen", "BEL"="darkgreen", "SRI"="plum1", "GUI"="mediumorchid", "DIT"="purple4")

df_obs <- data.frame(
  Region = c("SAD","ARO","GAL","ANC","CAR","BEL","SRI","GUI","DIT"),
  Latitude = c(43.364069,43.185539,42.926033,41.823869,41.62792,41.496471,39.175175,38.727714,38.6995),
  BST = obs)

ggplot(df_obs, aes(x = lat, y = obs, color = Region)) +
  geom_point(size = 4) +
  geom_text(aes(label = Region), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "solid") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$obs), label = eq_ho, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$obs), label = r2_ho, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "BST vs Latitude",
    x = "Latitude",
    y = "BST",
    color = "Region"
  ) +
  theme_minimal()

                  ###############################################
##Ho, He, Ar
data <- read.fstat("nucella_indepsnps_ordered_pop.DAT")
lat <- c(43.364069,43.185539,42.926033,41.823869,41.62792,41.496471,39.175175,38.727714,38.6995)
ho <-Ho(data,diploid=TRUE,digits=4)
he <-Hs(data,diploid=TRUE,digits=4)
ar <-allelic.richness(data,min.n=NULL,diploid=TRUE)
dim(data)
colnames(ar[["Ar"]]) <- c("SAD","ARO","GAL","ANC","CAR","BEL","SRI","GUI","DIT")
arreg <- as.data.frame(ar[["Ar"]])
arreg <- arreg %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

means <- arreg %>%
  group_by(Variable) %>%
  summarise(Means_Value = mean(Value, na.rm=TRUE)) %>%
  mutate(x_numeric = as.numeric(as.factor(Variable)))



df_obs <- data.frame(
  Pop = c("SAD","ARO","GAL","ANC","CAR","BEL","SRI","GUI","DIT"),
  Latitude = c(43.364069,43.185539,42.926033,41.823869,41.62792,41.496471,39.175175,38.727714,38.6995),
  Ho = ho,
  He = he,
  Ar = c(means$Means_Value[8],means$Means_Value[2],means$Means_Value[6],means$Means_Value[1],means$Means_Value[4],means$Means_Value[3],means$Means_Value[9],means$Means_Value[7],means$Means_Value[5])
)




# Create a named color vector
custom_colors <- c("SAD"="lightblue", "ARO"="dodgerblue", "GAL"="blue4", "ANC"="lightgreen", "CAR"="mediumseagreen", "BEL"="darkgreen", "SRI"="plum1", "GUI"="mediumorchid", "DIT"="purple4")


# Linear model Ho
model_ho <- lm(Ho ~ Latitude, data = df_obs)
Call:
  lm(formula = Ho ~ Latitude, data = df_obs)

Coefficients:
  (Intercept)     Latitude  
-0.48206      0.01376 
slope_obs_ho<- summary(model_ho)[[4]][2,1]
eq_ho <- paste0("y = ", round(coef(model_ho)[2], 3), "x + ", round(coef(model_ho)[1], 3))
r2_ho <- paste0("R² = ", round(summary(model_ho)$r.squared, 3))
plot(df_obs$Ho ~ df_obs$Latitude)
# Linear model He
model_he <- lm(He ~ Latitude, data = df_obs)
Call:
  lm(formula = He ~ Latitude, data = df_obs)

Coefficients:
  (Intercept)     Latitude  
-0.48328      0.01409  

slope_obs_he<- summary(model_he)[[4]][2,1]
eq_he <- paste0("y = ", round(coef(model_he)[2], 3), "x + ", round(coef(model_he)[1], 3))
r2_he <- paste0("R² = ", round(summary(model_he)$r.squared, 3))



df_long <- df_obs %>%
  pivot_longer(cols = c(Ho, He), names_to = "Metric", values_to = "Heterozygosity")

# Linear model Ar
model_ar <- lm(Ar ~ Latitude, data = df_obs)
Call:
  lm(formula = Ar ~ Latitude, data = df_obs)

Coefficients:
  (Intercept)     Latitude  
0.12406      0.02559 
slope_obs_ar<- summary(model_ar)[[4]][2,1]



###TWO GRAPH OPTION
# Plot Ho

ggplot(df_obs, aes(x = Latitude, y = Ho, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$Ho), label = eq_ho, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$Ho), label = r2_ho, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Observed Heterozygosity vs Latitude",
    x = "Latitude",
    y = "Observed Heterozygosity (Ho)",
    color = "Site"
  ) +
  theme_minimal()


# Plot He

ggplot(df_obs, aes(x = Latitude, y = He, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$He), label = eq_he, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = max(df_obs$He), label = r2_he, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Expected Heterozygosity vs Latitude",
    x = "Latitude",
    y = "Expected Heterozygosity (He)",
    color = "Pop"
  ) +
  theme_minimal()

# Plot Ar

ggplot(df_obs, aes(x = Latitude, y = Ar, color = Pop)) +
  geom_point(size = 4) +
  geom_text(aes(label = Pop), vjust = -1, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  scale_color_manual(values = custom_colors) +
  #scale_x_reverse() +  
  annotate("text", x = max(df_obs$Latitude), y = 1.5, label = eq_ar, hjust = 0, vjust = 1.2, size = 4, color = "black") +
  annotate("text", x = max(df_obs$Latitude), y = 1.4, label = r2_ar, hjust = 0, vjust = 2.2, size = 4, color = "black") +
  labs(
    title = "Allelic richness vs Latitude",
    x = "Latitude",
    y = "Allelic Richness (Ar)",
    color = "Pop"
  ) +
  theme_minimal()

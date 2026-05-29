library(pegas)
library(ggplot2)
library(raster)
library(rgdal)
library(LEA)
library(rnaturalearth)
library(rnaturalearthdata)
library(RColorBrewer)
library(ggpubr)
library(vegan)
library(qvalue)
library(robust)
#library(WMDB)
library(ggVennDiagram)
library(cowplot)
library(corrplot)
library(rgeos)
library(psych)
library(vegan)
library(ade4)
library(factoextra)

./plink --bfile nucella --indiv-sort f new_order.txt --make-bed --out nucella_ord
./plink --bfile nucella_ord --recode A --out nucella_ord --allow-extra-chr

gen2 <- read.csv("nucella_ord.raw",sep=" ", row.names=1)
head(gen2)
dim(gen2)

##KEEP ONLY THE SNP COLUMNS:
gen2 <- gen2[,6:7240]
sum(is.na(gen2))
[1] 42253

##IMPLEMENTING MISSING DATA:
gen.imp <- apply(gen2, 2, function(x) replace(x, is.na(x), as.numeric(names(which.max(table(x))))))
sum(is.na(gen.imp))

## missing= 69*7235=499215.  --> 42253/499215*100. --> 8,46%
pca <- rda(gen.imp, scale=T)
screeplot(pca, type = "barplot", npcs=10, main="PCA Eigenvalues")
head(gen.imp)
PCs <- scores(pca, choices=c(1), display="sites", scaling=0)

##CHOOSE ENVIRONMENTAL VARIABLES
environment.cur.lap <- load_layers( layercodes = c("BO22_curvelltmax_bdmax","BO22_curvelltmax_bdmean","BO22_curvelltmax_bdmin","BO22_curvelltmax_ss","BO22_curvelltmin_bdmax","BO22_curvelltmin_bdmean","BO22_curvelltmin_bdmin","BO22_curvelltmin_ss","BO22_curvelmax_bdmax","BO22_curvelmax_bdmean","BO22_curvelmax_bdmin","BO22_curvelmax_ss","BO22_curvelmean_bdmax","BO22_curvelmean_bdmean","BO22_curvelmean_bdmin","BO22_curvelmean_ss","BO22_curvelmin_bdmax","BO22_curvelmin_bdmean","BO22_curvelmin_bdmin","BO22_curvelmin_ss","BO22_curvelrange_bdmax","BO22_curvelrange_bdmean","BO22_curvelrange_bdmin","BO22_curvelrange_ss"), equalarea=FALSE, rasterstack=TRUE)
dim(environment.temp.lap). ##24var
environment.temp.lap <- load_layers( layercodes = c("BO22_templtmax_bdmax","BO22_templtmax_bdmean","BO22_templtmax_bdmin","BO22_templtmax_ss","BO22_templtmin_bdmax","BO22_templtmin_bdmean","BO22_templtmin_bdmin","BO22_templtmin_ss","BO22_tempmax_bdmax","BO22_tempmax_bdmean","BO22_tempmax_bdmin","BO22_tempmax_ss","BO22_tempmean_bdmax","BO22_tempmean_bdmean","BO22_tempmean_bdmin","BO22_tempmean_ss","BO22_tempmin_bdmax","BO22_tempmin_bdmean","BO22_tempmin_bdmin","BO22_tempmin_ss","BO22_temprange_bdmax","BO22_temprange_bdmean","BO22_temprange_bdmin","BO22_temprange_ss"), equalarea=FALSE, rasterstack=TRUE)

environment.prod.lap <- load_layers( layercodes = c("BO22_carbonphytoltmax_bdmax","BO22_carbonphytoltmax_bdmean","BO22_carbonphytoltmax_bdmin","BO22_carbonphytoltmax_ss","BO22_carbonphytoltmin_bdmax","BO22_carbonphytoltmin_bdmean","BO22_carbonphytoltmin_bdmin","BO22_carbonphytoltmin_ss","BO22_carbonphytomax_bdmax","BO22_carbonphytomax_bdmean","BO22_carbonphytomax_bdmin","BO22_carbonphytomax_ss","BO22_carbonphytomean_bdmax","BO22_carbonphytomean_bdmean","BO22_carbonphytomean_bdmin","BO22_carbonphytomean_ss","BO22_carbonphytomin_bdmax","BO22_carbonphytomin_bdmean","BO22_carbonphytomin_bdmin","BO22_carbonphytomin_ss","BO22_carbonphytorange_bdmax","BO22_carbonphytorange_bdmean","BO22_carbonphytorange_bdmin","BO22_carbonphytorange_ss","BO22_chloltmax_bdmax","BO22_chloltmax_bdmean","BO22_chloltmax_bdmin","BO22_chloltmax_ss","BO22_chloltmin_bdmax","BO22_chloltmin_bdmean","BO22_chloltmin_bdmin","BO22_chloltmin_ss","BO22_chlomax_bdmax","BO22_chlomax_bdmean","BO22_chlomax_bdmin","BO22_chlomax_ss","BO22_chlomean_bdmax","BO22_chlomean_bdmean","BO22_chlomean_bdmin","BO22_chlomean_ss","BO22_chlomin_bdmax","BO22_chlomin_bdmean","BO22_chlomin_bdmin","BO22_chlomin_ss","BO22_chlorange_bdmax","BO22_chlorange_bdmean","BO22_chlorange_bdmin","BO22_chlorange_ss","BO22_ppltmax_bdmax","BO22_ppltmax_bdmean","BO22_ppltmax_bdmin","BO22_ppltmax_ss","BO22_ppltmin_bdmax","BO22_ppltmin_bdmean","BO22_ppltmin_bdmin","BO22_ppltmin_ss","BO22_ppmax_bdmax","BO22_ppmax_bdmean","BO22_ppmax_bdmin","BO22_ppmax_ss","BO22_ppmean_bdmax","BO22_ppmean_bdmean","BO22_ppmean_bdmin","BO22_ppmean_ss","BO22_ppmin_bdmax","BO22_ppmin_bdmean","BO22_ppmin_bdmin","BO22_ppmin_ss","BO22_pprange_bdmax","BO22_pprange_bdmean","BO22_pprange_bdmin","BO22_pprange_ss"), equalarea=FALSE, rasterstack=TRUE)
##37var
environment.ox.lap <- load_layers( layercodes = c("BO22_dissoxltmax_bdmax","BO22_dissoxltmax_bdmean","BO22_dissoxltmax_bdmin","BO22_dissoxltmax_ss","BO22_dissoxltmin_bdmax","BO22_dissoxltmin_bdmean","BO22_dissoxltmin_bdmin","BO22_dissoxltmin_ss","BO22_dissoxmax_bdmax","BO22_dissoxmax_bdmean","BO22_dissoxmax_bdmin","BO22_dissoxmax_ss","BO22_dissoxmean_bdmax","BO22_dissoxmean_bdmean","BO22_dissoxmean_bdmin","BO22_dissoxmean_ss","BO22_dissoxmin_bdmax","BO22_dissoxmin_bdmean","BO22_dissoxmin_bdmin","BO22_dissoxmin_ss","BO22_dissoxrange_bdmax","BO22_dissoxrange_bdmean","BO22_dissoxrange_bdmin","BO22_dissoxrange_ss"), equalarea=FALSE, rasterstack=TRUE)
##24var
environment.iron.lap <- load_layers( layercodes = c("BO22_ironltmax_bdmax","BO22_ironltmax_bdmean","BO22_ironltmax_bdmin","BO22_ironltmax_ss","BO22_ironltmin_bdmax","BO22_ironltmin_bdmean","BO22_ironltmin_bdmin","BO22_ironltmin_ss","BO22_ironmax_bdmax","BO22_ironmax_bdmean","BO22_ironmax_bdmin","BO22_ironmax_ss","BO22_ironmean_bdmax","BO22_ironmean_bdmean","BO22_ironmean_bdmin","BO22_ironmean_ss","BO22_ironmin_bdmax","BO22_ironmin_bdmean","BO22_ironmin_bdmin","BO22_ironmin_ss","BO22_ironrange_bdmax","BO22_ironrange_bdmean","BO22_ironrange_bdmin","BO22_ironrange_ss"), equalarea=FALSE, rasterstack=TRUE)
##24var
environment.nit.lap <- load_layers( layercodes = c("BO22_nitrateltmax_bdmax","BO22_nitrateltmax_bdmean","BO22_nitrateltmax_bdmin","BO22_nitrateltmax_ss","BO22_nitrateltmin_bdmax","BO22_nitrateltmin_bdmean","BO22_nitrateltmin_bdmin","BO22_nitrateltmin_ss","BO22_nitratemax_bdmax","BO22_nitratemax_bdmean","BO22_nitratemax_bdmin","BO22_nitratemax_ss","BO22_nitratemean_bdmax","BO22_nitratemean_bdmean","BO22_nitratemean_bdmin","BO22_nitratemean_ss","BO22_nitratemin_bdmax","BO22_nitratemin_bdmean","BO22_nitratemin_bdmin","BO22_nitratemin_ss","BO22_nitraterange_bdmax","BO22_nitraterange_bdmean","BO22_nitraterange_bdmin","BO22_nitraterange_ss"), equalarea=FALSE, rasterstack=TRUE)
##24var
environment.phost.lap <- load_layers( layercodes = c("BO22_phosphateltmax_bdmax","BO22_phosphateltmax_bdmean","BO22_phosphateltmax_bdmin","BO22_phosphateltmax_ss","BO22_phosphateltmin_bdmax","BO22_phosphateltmin_bdmean","BO22_phosphateltmin_bdmin","BO22_phosphateltmin_ss","BO22_phosphatemax_bdmax","BO22_phosphatemax_bdmean","BO22_phosphatemax_bdmin","BO22_phosphatemax_ss","BO22_phosphatemean_bdmax","BO22_phosphatemean_bdmean","BO22_phosphatemean_bdmin","BO22_phosphatemean_ss","BO22_phosphatemin_bdmax","BO22_phosphatemin_bdmean","BO22_phosphatemin_bdmin","BO22_phosphatemin_ss","BO22_phosphaterange_bdmax","BO22_phosphaterange_bdmean","BO22_phosphaterange_bdmin","BO22_phosphaterange_ss"), equalarea=FALSE, rasterstack=TRUE)
##24var
environment.sil.lap <- load_layers( layercodes = c("BO22_silicateltmax_bdmax","BO22_silicateltmax_bdmean","BO22_silicateltmax_bdmin","BO22_silicateltmax_ss","BO22_silicateltmin_bdmax","BO22_silicateltmin_bdmean","BO22_silicateltmin_bdmin","BO22_silicateltmin_ss","BO22_silicatemax_bdmax","BO22_silicatemax_bdmean","BO22_silicatemax_bdmin","BO22_silicatemax_ss","BO22_silicatemean_bdmax","BO22_silicatemean_bdmean","BO22_silicatemean_bdmin","BO22_silicatemean_ss","BO22_silicatemin_bdmax","BO22_silicatemin_bdmean","BO22_silicatemin_bdmin","BO22_silicatemin_ss","BO22_silicaterange_bdmax","BO22_silicaterange_bdmean","BO22_silicaterange_bdmin","BO22_silicaterange_ss"), equalarea=FALSE, rasterstack=TRUE)

my.sites.environment.lap <- data.frame(Name=my.sites.lap$Name, extract(environment.sil.lap,my.sites.lap[,2:3])) 
dim(my.sites.environment.lap)
write.table(my.sites.environment.lap,"env_sil")

env <- read.csv("env_sil", sep=" ")
dim(env)

res.pca <- dudi.pca(env[,2:25],scannf = TRUE)
res.pca$eig
PCS:
  #CUR  11.42538684  7.63791659  3.39087090  0.95530342  0.41473404  0.13612421  0.03966401
  #TEMP 13.12932712  7.81386828  2.08214522  0.79685981  0.14058383  0.03118561  0.00603013
  #PROD 36.8925584 27.6633346  4.3691466  1.3328722  1.0243903  0.5394226  0.1782753
  #OX 13.78657552  6.62587726  2.13164817  0.90116706  0.30488957  0.17280108  0.07704134
  #IRON 10.288924113  9.095613689  2.126246844  1.810847503  0.611726693  0.060389805  0.006251353
  #NIT  11.87034554  9.16117733  2.27435586  0.48104910  0.10996830  0.08572111  0.01738276
  #PHOST 12.01892537  8.67318523  1.96821308  0.80237256  0.27894805  0.15967763  0.09867807
  #SIL 10.89711486  8.79014048  2.59229140  1.39979491  0.19488474  0.09004152  0.03573208
  
  
  
fviz_pca_var(res.pca,
             col.var = "contrib", # Color by contributions to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)

fviz_pca_ind(res.pca,
             col.ind = "cos2", # Color by the quality of representation
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)

res.pca$li
res.pca$c1

#CUR:
Axis1      Axis2      Axis3
1 -4.0579062  3.8089403 -0.5243602
2 -4.0579062  3.8089403 -0.5243602
3 -1.3011082 -1.0838416  4.7312099
4  0.3174609 -2.1970896 -0.3479728
5 -1.5130685 -3.1705255 -0.5607098
6  0.3846436 -1.0301050 -1.1183903
7  3.2858417  0.2180707 -2.0597736
8 -0.4514491 -3.5312656 -0.6846380
9  7.3934920  3.1768761  1.0889949

#TEMP:
Axis1      Axis2
1 -4.803776  2.0807916
2 -4.803776  2.0807916
3 -4.845690 -0.7709996
4  1.061491 -0.3397956
5  3.250631  2.3625002
6  1.812666 -1.6729935
7  1.355618 -4.2205419
8  5.410431  4.4022696
9  1.562407 -3.9220224

#PROD:
Axis1     Axis2
1 -7.3492169  2.733328
2 -7.3492169  2.733328
3 -1.6498953 -2.007662
4 10.1897179  1.881600
5  7.0214370  7.607814
6  6.1494444 -3.132364
7  0.4222899 -9.706833
8 -4.8414749  5.625959
9 -2.5930851 -5.735169

#OX:
Axis1      Axis2
1 -6.10130314 -0.3888800
2 -6.10130314 -0.3888800
3 -2.16869212  2.6883232
4  3.38588800 -0.9151626
5  2.38623911 -5.9336485
6  4.22178129  2.0074393
7  2.36504103  1.9992417
8 -0.07182113 -1.4831859
9  2.08417009  2.4147527

#IRON:
Axis1      Axis2
1 -2.7208569 -0.6822782
2 -2.7208569 -0.6822782
3 -5.7316214  3.4090720
4 -0.6919082 -1.4890438
5  0.1785207 -1.5225473
6  0.6095387 -1.5329978
7  4.4478011  7.1718923
8  2.2415489 -2.1444999
9  4.3878340 -2.5273190

#NIT:
Axis1      Axis2
1 -4.5303813 -0.9619557
2 -4.5303813 -0.9619557
3 -3.1032394  1.6441810
4  4.5630048 -1.4470139
5  3.9535851 -4.6180335
6  3.7267313  1.5221510
7  1.3109746  4.3764216
8 -1.9459103 -3.8331830
9  0.5556166  4.2793881


#PHOST:
Axis1      Axis2
1  4.949740  1.1047938
2  4.949740  1.1047938
3  2.201418  2.8138114
4 -2.470641 -3.4246071
5 -0.789851 -5.2200622
6 -3.849415 -0.1740197
7 -3.713601  3.6092662
8  2.375571 -2.7041851
9 -3.652962  2.8902089

#SIL:
Axis1      Axis2
1 -3.8767496  2.3813739
2 -3.8767496  2.3813739
3 -4.3900032 -0.7471989
4  3.7052813  1.4816476
5  5.1790320  3.3360569
6  2.7911137 -3.0845092
7 -0.3102959 -4.3075924
8  0.4246663  2.7992616
9  0.3537050 -4.2404133

InfoInd2 <- read.table("IND_ENV_PCA_BIO-PHYS-CHIM_4", sep = "\t", header = T)
dim(InfoInd2)
pairs.panels(InfoInd2[,4:11], scale=T)

Variables <- data.frame(InfoInd2,PCs)
head(Variables)


pRDAclim <- rda(gen.imp ~ CUR+TEMP+PROD+OX+IRON+NIT+PHOS+SIL + Condition(LAT+PC1),  Variables)
RsquareAdj(pRDAclim)
$r.squared
[1] 0.1444048

$adj.r.squared
[1] 0.07423654


anova(pRDAclim)
vif.cca(pRDAclim)
LAT          PC1          CUR         TEMP         PROD           OX         IRON          NIT 
4.552090e+04 6.920241e+00 2.443907e+05 1.455413e+07 9.934024e+06 6.825912e+07 2.514060e+06 1.314689e+07 
PHOS          SIL 
5.201465e+07           NA 
##J'enleve OX
pRDAclim <- rda(gen.imp ~ CUR+TEMP+PROD+IRON+NIT+PHOS+SIL + Condition(LAT+PC1),  Variables)
vif.cca(pRDAclim)
LAT          PC1          CUR         TEMP         PROD         IRON          NIT         PHOS 
4.552090e+04 6.920241e+00 4.666133e+06 1.127997e+07 2.073813e+08 1.077226e+07 1.195564e+09 1.192987e+08 
SIL 
2.085210e+08 

##J'enleve NIT
pRDAclim <- rda(gen.imp ~ CUR+TEMP+PROD+IRON+PHOS+SIL + Condition(LAT+PC1),  Variables)
vif.cca(pRDAclim)
LAT        PC1        CUR       TEMP       PROD       IRON       PHOS        SIL 
74.729540   6.905744 122.568315  18.648757  96.094154  48.028549  45.203511 184.206134 

##J'enleve SIL
pRDAclim <- rda(gen.imp ~ CUR+TEMP+PROD+IRON+PHOS + Condition(LAT+PC1),  Variables)
vif.cca(pRDAclim)
LAT       PC1       CUR      TEMP      PROD      IRON      PHOS 
24.050463  6.777917 39.850604  8.833365 25.269053 19.183348 44.579038

##J'enleve PHOS
pRDAclim <- rda(gen.imp ~ CUR+TEMP+PROD+IRON + Condition(LAT+PC1),  Variables)
vif.cca(pRDAclim)
LAT       PC1       CUR      TEMP      PROD      IRON 
19.777925  6.361409 17.338132  8.137601  3.797583 13.825936 

##J'enleve CUR
pRDAclim <- rda(gen.imp ~ TEMP+PROD+IRON + Condition(LAT+PC1),  Variables)
vif.cca(pRDAclim)
LAT       PC1      TEMP      PROD      IRON 
6.410008  4.400080  5.976127  3.767397 11.166416 
####--->>>ALMOST OK IRON SLIGHLTY >10 BUT CORRELATION 0.73 AND 
Call: rda(formula = gen.imp ~ TEMP + PROD + IRON + Condition(LAT + PC1), data = Variables)

Inertia Proportion Rank
Total         998.04859    1.00000     
Conditional   245.29445    0.24577    2
Constrained    90.03609    0.09021    3
Unconstrained 662.71806    0.66401   63
Inertia is variance 

Eigenvalues for constrained axes:
  RDA1  RDA2  RDA3 
41.04 32.19 16.81 
45.5% 35.75% 18.66%

Eigenvalues for unconstrained axes:
  PC1    PC2    PC3    PC4    PC5    PC6    PC7    PC8 
22.674 21.529 19.400 16.554 16.221 15.818 14.880 14.565 
(Showing 8 of 63 unconstrained eigenvalues)


screeplot(pRDAclim)

##signif RDA axes
signif.full <- anova.cca(pRDAclim, by="axis")
  ##res singif.full
Permutation test for rda under reduced model
Forward tests for axes
Permutation: free
Number of permutations: 999

Model: rda(formula = gen.imp ~ TEMP + PROD + IRON + Condition(LAT + PC1), data = Variables)
Df Variance      F Pr(>F)    
RDA1      1    41.04 3.9019  0.001 ***
  RDA2      1    32.19 3.0597  0.001 ***
  RDA3      1    16.81 1.5976  0.001 ***
  Residual 63   662.72                  
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

##pRDAgeo:
pRDAgeo <- rda(gen.imp ~ LAT + Condition(TEMP+PROD+IRON+PC1),  Variables)

Call: rda(formula = gen.imp ~ LAT + Condition(TEMP + PROD + IRON + PC1), data = Variables)

Inertia Proportion Rank
Total         998.04859    1.00000     
Conditional   312.00408    0.31261    4
Constrained    23.32645    0.02337    1
Unconstrained 662.71806    0.66401   63
Inertia is variance 

Eigenvalues for constrained axes:
  RDA1 
23.326 

Eigenvalues for unconstrained axes:
  PC1    PC2    PC3    PC4    PC5    PC6    PC7    PC8 
22.674 21.529 19.400 16.554 16.221 15.818 14.880 14.565 
(Showing 8 of 63 unconstrained eigenvalues)

##pRDAgenet:
pRDAgenet <- rda(gen.imp ~ PC1 + Condition(TEMP+PROD+IRON+LAT),  Variables)

Call: rda(formula = gen.imp ~ PC1 + Condition(TEMP + PROD + IRON + LAT), data = Variables)

Inertia Proportion Rank
Total         998.04859    1.00000     
Conditional   285.81059    0.28637    4
Constrained    49.51995    0.04962    1
Unconstrained 662.71806    0.66401   63
Inertia is variance 

Eigenvalues for constrained axes:
  RDA1 
49.52 

Eigenvalues for unconstrained axes:
  PC1    PC2    PC3    PC4    PC5    PC6    PC7    PC8 
22.674 21.529 19.400 16.554 16.221 15.818 14.880 14.565 
(Showing 8 of 63 unconstrained eigenvalues)

##RDAfull:
RDAfull <- rda(gen.imp ~ LAT+TEMP+PROD+IRON+PC1,  Variables)

Call: rda(formula = gen.imp ~ LAT + TEMP + PROD + IRON + PC1, data = Variables)

Inertia Proportion Rank
Total         998.049      1.000     
Constrained   335.330      0.336    5
Unconstrained 662.718      0.664   63
Inertia is variance 

Eigenvalues for constrained axes:
  RDA1   RDA2   RDA3   RDA4   RDA5 
172.92  83.60  32.17  30.18  16.46 

Eigenvalues for unconstrained axes:
  PC1    PC2    PC3    PC4    PC5    PC6    PC7    PC8 
22.674 21.529 19.400 16.554 16.221 15.818 14.880 14.565 
(Showing 8 of 63 unconstrained eigenvalues)

##Rsquare
RsquareAdj(RDAfull)
$r.squared
[1] 0.3359862

$adj.r.squared
[1] 0.2832867

RsquareAdj(pRDAclim)
$r.squared
[1] 0.09021213

$adj.r.squared
[1] 0.06036795

RsquareAdj(pRDAgeo)
$r.squared
[1] 0.02337206

$adj.r.squared
[1] 0.01363417

RsquareAdj(pRDAgenet)
$r.squared
[1] 0.04961677

$adj.r.squared
[1] 0.04151917


##SIGNIF MODEL RDAfull
signif.full <- anova.cca(RDAfull)

Permutation test for rda under reduced model
Permutation: free
Number of permutations: 999

Model: rda(formula = gen.imp ~ LAT + TEMP + PROD + IRON + PC1, data = Variables)
Df Variance      F Pr(>F)    
Model     5   335.33 6.3755  0.001 ***
  Residual 63   662.72                  
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

##SIGNIF MODEL pRDAclim
signif.full <- anova.cca(pRDAclim)

Permutation test for rda under reduced model
Permutation: free
Number of permutations: 999

Model: rda(formula = gen.imp ~ TEMP + PROD + IRON + Condition(LAT + PC1), data = Variables)
Df Variance     F Pr(>F)    
Model     3    90.04 2.853  0.001 ***
  Residual 63   662.72                 
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

##SIGNIF MODEL pRDAgeo
signif.full <- anova.cca(pRDAgeo)
Permutation test for rda under reduced model
Permutation: free
Number of permutations: 999

Model: rda(formula = gen.imp ~ LAT + Condition(TEMP + PROD + IRON + PC1), data = Variables)
Df Variance      F Pr(>F)    
Model     1    23.33 2.2175  0.001 ***
  Residual 63   662.72                  
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

##SIGNIF MODEL pRDAgenet
signif.full <- anova.cca(pRDAgenet)

Permutation test for rda under reduced model
Permutation: free
Number of permutations: 999

Model: rda(formula = gen.imp ~ PC1 + Condition(TEMP + PROD + IRON + LAT), data = Variables)
Df Variance      F Pr(>F)    
Model     1    49.52 4.7075  0.001 ***
  Residual 63   662.72                  
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


## ANALYSE DU pRDA(clim)
load.rda <- scores(pRDAclim, choices=c(1:3), display="species")
hist(load.rda[,1], main="Loadings on RDA1")
hist(load.rda[,2], main="Loadings on RDA2")
hist(load.rda[,3], main="Loadings on RDA3") 


outliers <- function(x,z){
  lims <- mean(x) + c(-1, 1) * z * sd(x)     
  x[x < lims[1] | x > lims[2]]               
}

cand1 <- outliers(load.rda[,1],3)
cand2 <- outliers(load.rda[,2],3)
cand3 <- outliers(load.rda[,3],3)


ncand <- length(cand1) + length(cand2) + length(cand3)
ncand
440

cand1 <- cbind.data.frame(rep(1,times=length(cand1)), names(cand1), unname(cand1))
cand2 <- cbind.data.frame(rep(2,times=length(cand2)), names(cand2), unname(cand2))
cand3 <- cbind.data.frame(rep(3,times=length(cand3)), names(cand3), unname(cand3))

colnames(cand1) <- colnames(cand2) <- colnames(cand3)<- c("axis","snp","loading")

cand <- rbind(cand1, cand2 , cand3)
cand$snp <- as.character(cand$snp)
head(cand)
dim(Variables)

foo <- matrix(nrow=(ncand), ncol=3)  # numbers of predictors
colnames(foo) <- c("TEMP","PROD","IRON")
dim(foo)
dim(cand)
head(cand)
head(Variables)
dim(Variables)
str(pred2)

for (i in 1:length(cand$snp)) {
  nam <- cand[i,2]
  snp.gen <- gen.imp[,nam]
  foo[i,] <- apply(Variables[,c(5,6,8)],2,function(x) cor(x,snp.gen))
}

cand <- cbind.data.frame(cand,foo)  
head(cand)

length(cand$snp[duplicated(cand$snp)]) 
foo <- cbind(cand$axis, duplicated(cand$snp)) 
table(foo[foo[,1]==1,2])
table(foo[foo[,1]==2,2])
table(foo[foo[,1]==3,2])


cand <- cand[!duplicated(cand$snp),]
dim(cand)
for (i in 1:length(cand$snp)) {
  bar <- cand[i,]
  cand[i,7] <- names(which.max(abs(bar[4:6]))) # gives the variable adjust the number to include pred columns
  cand[i,8] <- max(abs(bar[4:6]))              # gives the correlation adjust the number to include pred columns
}
colnames(cand)[7] <- "predictor" ##numero should be number of columns of cand object plus 1
colnames(cand)[8] <- "correlation" ##numero should be number of columns of cand object plus 2

table(cand$predictor) ##table with the best predictors (i.e. highest number of SNPs)

##IRON PROD TEMP 
##201   71  146

sel <- cand$snp
env <- cand$predictor



env[env=="TEMP"] <- 'yellow'
env[env=="IRON"] <- '#e31a1c'
env[env=="PROD"] <- 'orange'


col.pred <- rownames(pRDAclim$CCA$v) # pull the SNP names

for (i in 1:length(sel)) {           # color code candidate SNPs
  foo <- match(sel[i],col.pred)
  col.pred[foo] <- env[i]
}

col.pred[grep("^X",col.pred)] <- '#f1eef6' # non-candidate SNPs
empty <- col.pred
empty[grep('#f1eef6',empty)] <- rgb(0,1,0, alpha=0) # transparent
empty.outline <- ifelse(empty=="#00FF0000","#00FF0000","gray32")
bg <- c('yellow','#e31a1c','orange')


plot(pRDAclim, type="n", scaling=3, xlim=c(-0.5,1.5), ylim=c(-0.8,0.5),choices=c(1,2))
points(pRDAclim, display="species", pch=21, cex=1, col='gray32', bg=col.pred, scaling=3)
points(pRDAclim, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3)
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1)
legend("bottomright", legend=c("TEMP","IRON","PROD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)

plot(pRDAclim, type="n", scaling=3, xlim=c(-1,1), ylim=c(-1,1),choices=c(1,2))
points(pRDAclim, display="species", pch=21, cex=1, col='gray32', bg=col.pred, scaling=3)
points(pRDAclim, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3)
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1)
legend("bottomright", legend=c("TEMP","IRON","PROD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)


plot(pRDAclim, type="n", scaling=3, xlim=c(-0.5,1.5), ylim=c(-1,1),choices=c(1,3))
points(pRDAclim, display="species", pch=21, cex=1, col='gray32', bg=col.pred, scaling=3, choices=c(1,3))
points(pRDAclim, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3, choices=c(1,3))
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(1,3))
legend("bottomright", legend=c("TEMP","IRON","PROD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)

plot(pRDAclim, type="n", scaling=3, xlim=c(-0.5,1.5), ylim=c(-1,1),choices=c(2,3))
points(pRDAclim, display="species", pch=21, cex=1, col='gray32', bg=col.pred, scaling=3, choices=c(2,3))
points(pRDAclim, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3, choices=c(2,3))
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(2,3))
legend("bottomright", legend=c("TEMP","IRON","PROD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)

#1-2
plot(pRDAclim, type="n", scaling=3,ylim=c(-3,3),xlim=c(-2,4), choices=c(1,2))
#points(pRDAclim, display="species", pch=21, cex=1, col='gray32', bg='gray32', scaling=3)
points(pRDAclim, display="sites", pch=21, cex=1, col='gray32', bg=colind, scaling=3, choices=c(1,2))
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(1,2))
legend("bottomright", legend=c("DIT","GUI","SRI","BEL","CAR","ANC","GAL","ARO","SAD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=colpop)

#2-3
plot(pRDAclim, type="n", scaling=3,ylim=c(-3,3), choices=c(2,3))
points(pRDAclim, display="sites", pch=21, cex=1, col='gray32', bg=colpop, scaling=3, choices=c(2,3))
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(2,3))
legend("bottomright", legend=c("DIT","GUI","SRI","BEL","CAR","ANC","GAL","ARO","SAD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=colpop)


#1-3
plot(pRDAclim, type="n", scaling=3,ylim=c(-3,3), choices=c(1,3))
points(pRDAclim, display="sites", pch=21, cex=1, col='gray32', bg=colpop, scaling=3, choices=c(1,3))
text(pRDAclim, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(1,3))
legend("bottomright", legend=c("DIT","GUI","SRI","BEL","CAR","ANC","GAL","ARO","SAD"), bty="n", col="gray32", pch=21, cex=1, pt.bg=colpop)

colind<-c("#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#551a8bb2","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d345","#b955d343","#ffbcffb2","#ffbcffb2","#ffbcffb2","#ffbcffb2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#006400b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#3cb371b2","#8fee8fb2","#8fee8fb2","#8fee8fb2","#8fee8fb2","#8fee8fb2","#8fee8fb2","#8fee8fb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#00008bb2","#1e8fffb2","#1e8fffb2","#1e8fffb2","#1e8fffb2","#1e8fffb2","#1e8fffb2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2","#add8e7b2")

colpop<-c("#551a8bb2","#b955d345","#ffbcffb2","#006400b2","#3cb371b2","#8fee8fb2","#00008bb2","#1e8fffb2","#add8e7b2")


write.table(cand, "cand_SNPs_indep.txt", quote=FALSE, row.names=FALSE)

##extract candSNPs and rename as in PLINK

awk '{print $2}' cand_SNPs_indep.txt | sed -E 's/^X([0-9]+)\.([0-9]+)\.\./\1:\2:+/' | sed -E 's/(\+).*/\1/' > SNP_list.txt
vim SNP_list.txt ##to delete SNP as column header

##redo the plink file for pop structure with selected SNPs:
./plink --bfile nucella_ord  --extract SNP_list.txt --make-bed --out nucella_selected --allow-extra-chr

##compare the two files:
sort SNP_list.txt > SNP_list.sorted
sort bim_selected.txt > bim_selected.sorted
comm -23 SNP_list.sorted bim_selected.sorted > only_in_SNP_list.txt

##change + by - in only_in_SNP_list.txt
sed -E 's/\+/-/g' only_in_SNP_list.txt > only_in_SNP_list_renamed.txt

##cat and sort bim_selected.sorted and only_in_SNP_list_renamed.txt to have the full list of candidate SNP with good names
cat bim_selected.sorted only_in_SNP_list_renamed.txt | sort > cand_SNP_list_def.txt

##redo the plink
./plink --bfile nucella_ord  --extract cand_SNP_list_def.txt --make-bed --out nucella_selected --allow-extra-chr
##then the PCA with the selected SNPs
./plink --bfile nucella_selected  --pca --make-bed --out nucella_selected --allow-extra-chr

##extract non-outliers SNPs:
./plink --bfile nucella_ord  --exclude cand_SNP_list_def.txt --make-bed --out nucella_non-outlier --allow-extra-chr
cut -f2 nucella_non-outlier.bim non-outliers.txt

#then go to 11C /mapping_nucella
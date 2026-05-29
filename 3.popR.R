install.packages("poppr")
library(poppr)

mlp <- import2genind("nucella_indepsnps_ordered_pop.DAT")

dissdistmat <- diss.dist(mlp, percent = FALSE, mat = TRUE)

dissdistmat <- diss.dist(mlp, percent = TRUE, mat = TRUE)


##Then go to to SPLITSTREE:
https://github.com/husonlab/splitstree6

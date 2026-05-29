library(genepop)

##convertFstat
datagp="nucella_allsnps_MAF50_ordered_pop.txt"
conversion(datagp, format='Fstat', 'nucella_allsnps_ordered_pop.DAT')
conversion("nucella_indepsnps_ordered_pop.txt", format='Fstat', 'nucella_indepsnps_ordered_pop.DAT')

conversion("nucella_allsnps_ordered_reg.txt", format='Fstat', 'nucella_allsnps_ordered_reg.DAT')
conversion("nucella_indepsnps_ordered_reg.txt", format='Fstat', 'nucella_indepsnps_ordered_reg.DAT')

basic_info("nucella_all-snps_pop.txt", outputFile = "div.txt", verbose = interactive())

genedivFis(
  datagp,
  sizes = FALSE,
  outputFile = "FIS_DIV.txt",
  dataType = "Diploid",
  verbose = interactive()
)

##globalFST
Fst(
  "nucella_indepsnps_ordered_pop.txt",
  sizes = FALSE,
  pairs = FALSE,
  outputFile = "",
  dataType = "Diploid",
  verbose = interactive()
)


##PAIRWISEFST
Fst(
  "nucella_indepsnps_ordered_pop.txt",
  sizes = FALSE,
  pairs = TRUE,
  outputFile = "",
  dataType = "Diploid",
  verbose = interactive()
)

##TEST DIFF
test_diff(
  "nucella_indepsnps_ordered_pop.txt",
  genic = TRUE,
  pairs = TRUE,
  outputFile = "",
  settingsFile = "",
  dememorization = 10000,
  batches = 100,
  iterations = 5000,
  verbose = interactive()
)
test_diff(
  "nucella_indepsnps_ordered_pop.txt",
  genic = TRUE,
  pairs = FALSE,
  outputFile = "",
  settingsFile = "",
  dememorization = 10000,
  batches = 100,
  iterations = 5000,
  verbose = interactive()
)

#TEST HW
test_HW(
  datagp,
  which = "excess",
  outputFile = "",
  settingsFile = "",
  enumeration = FALSE,
  dememorization = 10000,
  batches = 20,
  iterations = 5000,
  verbose = interactive()
)

test_HW(
  datagp,
  which = "global deficit",
  outputFile = "",
  settingsFile = "",
  enumeration = FALSE,
  dememorization = 10000,
  batches = 20,
  iterations = 5000,
  verbose = interactive()
)


data <- read.table("pairwise.txt", header=TRUE)
FST <- data$FST
dist <- data$dist

modellin <- lm(FST~dist)
plot(FST~dist)
abline(modellin)

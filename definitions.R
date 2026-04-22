###
### Variable and model definitions
###
library(tidyverse)


###
### Common definitions
###

### PGI set
pgis <- c(# Cognitive-behavioral
  "Cognitive performance" = "pgi_cog",
  "Educational attainment" = "pgi_ea",
  "Risk tolerance" = "pgi_risk",
  # Mental health
  "Anxiety disorder" = "pgi_panic",
  "Bipolar disorder" = "pgi_bipupd",
  "Depression (MDD)" = "pgi_mddclinic",
  "Schizophrenia" = "pgi_scz",
  # Physical health
  "Child asthma" = "pgi_child_asthma",
  "Child allergy" = "pgi_child_allergy",
  "Child BMI" = "pgi_child_bmi",
  "Migraine" = "pgi_migraine",
  "Type 1 diabetes" = "pgi_t1d",
  # Neurodevelopmental
  "ADHD" = "pgi_adhd",
  "Autism" = "pgi_autism",
  "Obsessive-compulsive syndrome" = "pgi_ocs",
  "Epilepsy" = "pgi_epilepsy",
  "Tourette's syndrome" = "pgi_tourette")
length(pgis)
pgi_info <- data.frame(PGI = names(pgis), pgi = pgis) %>% mutate(pgi_order = row_number()) %>% remove_rownames()
pgi_type <- c("prsice","sbayes")

### Outcome definitions
outcomes <- c("fertility","marriage","dissolution")

### Variable sets
mother_pcs <- "mother_PC1 + mother_PC2 + mother_PC3 + mother_PC4 + mother_PC5"
father_pcs <- "father_PC1 + father_PC2 + father_PC3 + father_PC4 + father_PC5"
parent_pcs <- "mother_PC1 + mother_PC2 + mother_PC3 + mother_PC4 + mother_PC5 + father_PC1 + father_PC2 + father_PC3 + father_PC4 + father_PC5"
child_pcs <- "child_PC1 + child_PC2 + child_PC3 + child_PC4 + child_PC5"
controls <- "child_female + child_cohort"

### Model specifications
model_defs <- list("trio","mother","father")
sample_sex <- list("all_families","boys_only","girls_only")
sample_ses <- list("all_families","high_SES","low_SES")
sample_age <- list("all_families","lowage","highage")
sample_neb <- list("all_families","firstborns","secondplus")
sample_pdv <- list("all_families","nopardiv","anypardiv")
followups <- list("outcome","outcome5","outcome10")
link_functions <- list("ols", "logit")

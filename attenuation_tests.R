###
### Attenuation analysis/tests
###
library(here)
library(tidyverse)
library(dplyr)
library(magrittr)
library(tidyr)
library(purrr)
library(stringr)
library(broom)
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

###
### Data presentation and visualization
###

### Read in definitions
source("/tsd/p1354/data/durable/users/eva/evocative/definitions.R")

### Obtain main results from analysis in complete_results
all_results <- fread("/tsd/p1354/data/durable/users/eva/evocative/data/complete_results.csv")

relevant_results <- all_results %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_pdv=="all_families") %>% 
  filter(sample_neb=="all_families")
  

# relevant_results now contains all lines from tidy() for all models that conform to above criteria
# pgi_type indicate what type of pgi software
# model_def = model
# sample_sex = sample split by sex or not. Choose "all_families" for no split.
# outcome_type = fertility vs dissolution vs marriage
# followup = name of outcome variable (i.e. length of followup)


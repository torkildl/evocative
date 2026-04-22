###
### Representativity tests of analytical sample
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


levels_to_eduyears <- function(lvl) {
  yrs <- case_when(lvl == 0 ~ 0,
                   lvl == 1 ~ 7,
                   lvl == 2 ~ 9,
                   lvl == 3 ~ 11,
                   lvl == 4 ~ 12,
                   lvl == 5 ~ 14,
                   lvl == 6 ~ 16,
                   lvl == 7 ~ 18,
                   lvl == 8 ~ 21,
                   lvl == 9 ~ NA,
                   TRUE ~ NA)
  return(yrs)
}

prefixit <- function(df,prefix, except = NULL) {
  orignames <- names(df)
  newnames <- str_c(prefix, orignames)
  newnames[orignames%in% except] <- orignames[orignames%in% except]
  
  setNames(df, nm=newnames)
}

myscale <- function(x) {
  return(as.vector(scale.default(x)))
}
num_to_cm <- function(x) {
  yrs = floor(x/100)
  mns = x-(100*yrs)
  cms = ((yrs-1900)*12)+mns
  return(cms)
}


# Analytical sample
our_analytical <- fread(here("data/final_df.csv"))
nrow(our_analytical)
our_sample <- our_analytical %>% select(child_w21_4035_lopenr_person, child_cohort) %>% rename(w21_4035_lopenr_person = child_w21_4035_lopenr_person) %>% mutate(in_sample = 1)

# Demographic information
faste <- fread("/tsd/p1354/data/durable/data/register/originals/W21_4035_FASTE_OPPL.csv")
# Education information
educ <- fread("/tsd/p1354/data/durable/data/register/originals/W21_4035_BU_UTD.csv")

###
### Compare sample with population data
###

# All kids born in MoBa years (1999-2008)
all_kids <- faste %>% filter(foedselsaar %in% 2001:2008) %>% filter(fodeland==0)
all_moba <- all_kids %>% left_join(our_sample) %>% replace_na(replace = list(in_sample = 0))  %>% 
  rename(mother_w21_4035_lopenr_person = mor_lnr, father_w21_4035_lopenr_person = far_lnr) %>% 
  select(contains("lopenr"),child_cohort = foedselsaar, in_sample)
parents <- all_moba %>% select(mother_w21_4035_lopenr_person, father_w21_4035_lopenr_person) %>% gather(role,w21_4035_lopenr_person) %>% select(-role) %>% distinct

myeduc <- parents %>% left_join(educ) %>% select(w21_4035_lopenr_person, num_range("bu_nivaa_",range = 2000:2007)) %>% 
  gather(eyear,edlevel,-w21_4035_lopenr_person) %>% 
  mutate(child_cohort= as.numeric(str_sub(eyear,start = -4))+1) %>% select(-eyear) %>% 
  mutate(edyrs = levels_to_eduyears(edlevel)) %>% 
  select(w21_4035_lopenr_person,child_cohort,edyrs)

mydemo <- parents %>% left_join(select(faste, w21_4035_lopenr_person, cohort = foedselsaar))

famsizes <- select(faste,w21_4035_lopenr_person, mor_lnr) %>% filter(mor_lnr!="") %>% group_by(mor_lnr) %>% mutate(famsize=n()) %>% ungroup %>% select(-mor_lnr) 
myfamsizes <- parents %>% left_join(famsizes)

urbanists <- select(faste, w21_4035_lopenr_person, foede_kommnr_land) %>% mutate(urban = if_else(foede_kommnr_land %in% c(301,1201,1103,1601,230),1,0)) %>% select(w21_4035_lopenr_person,urban)
myurbanists <- parents %>% left_join(urbanists)


fullpopcomp <- all_moba %>% 
  left_join(prefixit(mydemo, "mother_")) %>%
  left_join(prefixit(mydemo, "father_")) %>% 
  left_join(prefixit(myfamsizes, "mother_")) %>%
  left_join(prefixit(myfamsizes, "father_")) %>% 
  left_join(prefixit(myurbanists, "mother_")) %>%
  left_join(prefixit(myurbanists, "father_")) %>% 
  left_join(prefixit(myeduc, "mother_",except = "child_cohort"),by=c("mother_w21_4035_lopenr_person","child_cohort")) %>% 
  left_join(prefixit(myeduc, "father_",except = "child_cohort"),by=c("father_w21_4035_lopenr_person","child_cohort"))

statsvars <- c("Mother's Cohort" = "mother_cohort",
               "Father's Cohort" = "father_cohort",
               "Mother's Education" = "mother_edyrs",
               "Father's Education" = "father_edyrs",
               "Mother's Family size" = "mother_famsize",
               "Father's Family size" = "father_famsize",
               "Mother's Place of birth" = "mother_urban",
               "Father's Place of birth" = "father_urban"
               )

makestat <- function(df) {
  select(df, any_of(statsvars)) %>% drop_na %>% summarize_all(.funs=list("Mean"= mean, "SD" = sd)) %>% round(digits = 1)
}

everyone_stats <- fullpopcomp %>% makestat
sample_stats <- fullpopcomp %>% filter(in_sample==1) %>% makestat

table_Spop <- list("Population" = everyone_stats, "Analytical sample" = sample_stats) %>% bind_rows(.id="Group") %>% gather(Variable,Mean,-Group) %>% spread(Group,Mean) %>% 
  knitr::kable(format="markdown") %>% 
  paste(collapse="\n")

write_file("# Supplementary table SX\n\n", here("results/tableSpop.md"), append = FALSE)
write_file(table_Spop, here("results/tableSpop.md"), append = TRUE)



###
### Population base rates for marriage and partnership dissolution
###

samliv <- fread(here("../../../data/register/originals/W21_4035_FAMILIENR_SIVILSTAND.csv"))

all_moms <- faste %>% 
  filter(foedselsaar %in% 2001:2009) %>% 
  filter(fodeland==0) %>% 
  select(mor_lnr, child_cohort = foedselsaar) %>% 
  group_by(mor_lnr) %>% 
  slice(1) %>% 
  ungroup %>% 
  rename(w21_4035_lopenr_person = mor_lnr) %>% 
  sample_frac(size=0.05)

moms_samliv <- all_moms %>% left_join(samliv) %>% 
  mutate(rn = row_number()) %>% 
  gather(key,value, contains("familienr"),contains("sivilstand")) %>% 
  mutate(year = str_sub(key,start=-4)) %>% 
  mutate(var = str_sub(key,end=-6)) %>% 
  select(-key) %>% 
  group_by(rn) %>% 
  spread(var,value) %>% 
  filter(year>child_cohort)   # Must look at years after birth year for registation lag
rm("samliv")

dissolution_py <- all_years_moms_samliv %>% 
  arrange(rn,year) %>% 
  mutate(year = as.numeric(year)) %>% 
  group_by(rn) %>% 
  mutate(childs_age = year-foedselsaar) %>% 
  mutate(dissolution_year = case_when((lag(lopenr_familienr,1)!=lopenr_familienr) & (lopenr_familienr==mor_lnr) ~year,
                                      TRUE ~ 9999)) %>% 
  mutate(dissolution_year = min(dissolution_year)) %>% 
  filter(!(year>dissolution_year)) %>% 
  mutate(dissolution = if_else(year==dissolution_year,1,0))

dissolution_surv <- dissolution_py %>% group_by(rn) %>% 
  summarize(dissolution_outcome = max(dissolution)) %>% 
  ungroup %>% 
  summarize(dissolution_outcome = mean(dissolution_outcome))

# Follow mom every year post birth, does she marry? Censor at dissolution (indirect as we use the dissolution data)
# Throw out those already married at the birth of the child.
marriage_py <- dissolution_py %>% 
  arrange(rn,year) %>% 
  group_by(rn) %>% 
  mutate(marriedatbirth = if_else(row_number()==1 & sivilstand==2,1,0)) %>% 
  mutate(marriedatbirth_person = sum(marriedatbirth)) %>% 
  filter(marriedatbirth_person==0) %>% 
  mutate(marriage_year = case_when((lag(sivilstand,1)!=2) & (sivilstand==2) ~year,
                                   TRUE ~ 9999)) %>% 
  mutate(marriage_year = min(marriage_year)) %>% 
  filter(!(year>marriage_year)) %>% 
  mutate(marriage = if_else(year==marriage_year,1,0))

marriage_surv <- marriage_py %>% group_by(rn) %>% 
  summarize(marriage_outcome = max(marriage)) %>% 
  ungroup %>% 
  summarize(marriage_outcome = mean(marriage_outcome))

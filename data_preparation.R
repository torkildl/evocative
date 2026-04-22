library(here)
library(tidyverse)
library(dplyr)
library(magrittr)
library(tidyr)
library(purrr)
library(stringr)
library(broom)
library(data.table)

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

### STEPS in this script
STEP1 = FALSE      # Create general trio data set
STEP2 = TRUE      # Create final data set with outcome data

###
### Step 1. Create general trio data set
###

if (STEP1==TRUE) {
  ### Get MoBa IDs
  koblingsbro <- fread(here("../../../data/register/linkage/koblingsbro_21_4035.csv"))
  pregids <- fread(here("../../../data/moba/original/csv/PDB2796_kobling_SSB.csv")) %>% 
    left_join(koblingsbro)
  parents <- fread(here("../../../data/moba/original/csv/PDB2796_SV_INFO_V12_15062021.csv"))
  
  ### Get basic demography data
  fasteoppl <- fread(here("../../../data/register/originals/W21_4035_FASTE_OPPL.csv"))
  basic_info <- fasteoppl %>% 
    mutate(cohort = as.numeric(foedselsaar)) %>% 
    mutate(female = as.numeric(kjoenn)-1) %>% 
    select(w21_4035_lopenr_person, mor_lnr, far_lnr, cohort, female, fodeland, doeds_aar_mnd)

  ### Link ID numbers together
  kids <- filter(pregids, rolle=="SU2PT_CHILD") %>% 
    filter(barn_nr==1) %>% select(PREG_ID_2796, BARN_NR = barn_nr, child_w21_4035_lopenr_person = w21_4035_lopenr_person) %>% 
    filter(child_w21_4035_lopenr_person!="")
  fathers <- pregids %>% filter(rolle=="SU2PT_FATHER") %>% 
    select(PREG_ID_2796, F_ID_2796, father_w21_4035_lopenr_person = w21_4035_lopenr_person)
  mothers <- pregids %>% filter(rolle=="SU2PT_MOTHER") %>% 
    select(PREG_ID_2796, M_ID_2796, mother_w21_4035_lopenr_person = w21_4035_lopenr_person)

  # Add SES and age at first birth variables
  age1st <- select(mothers, mother_w21_4035_lopenr_person) %>% 
    distinct %>% 
    left_join(select(basic_info, mother_w21_4035_lopenr_person = mor_lnr, firstbirth = cohort)) %>% 
    group_by(mother_w21_4035_lopenr_person) %>% 
    arrange(firstbirth) %>% 
    slice(1) %>% 
    distinct
  
  # Combine modules into one trio dataset
  nrow(kids)
  child_sentrix <- fread(here("../../../data/moba/original/csv/2021_06_15_MoBaGenetics_Child_PDB2796.csv")) %>% 
    prefixit(.,prefix="child_",except=c("PREG_ID_2796","BARN_NR"))
  all_fams <- kids %>% left_join(fathers)   %>% left_join(mothers) %>% 
    left_join(prefixit(basic_info, prefix="child_"), by="child_w21_4035_lopenr_person") %>% 
    left_join(prefixit(basic_info, prefix="mother_"), by="mother_w21_4035_lopenr_person") %>% 
    left_join(prefixit(basic_info, prefix="father_"), by="father_w21_4035_lopenr_person") %>% 
    left_join(age1st, by="mother_w21_4035_lopenr_person") %>% 
    left_join(select(child_sentrix,PREG_ID_2796, BARN_NR, child_SENTRIX_ID), by=c("PREG_ID_2796","BARN_NR")) 
  nrow(all_fams)

  ### SES variables
  educ <- fread(here("../../../data/register/originals/W21_4035_BU_UTD.csv")) %>% select(w21_4035_lopenr_person, contains("bu_nivaa"))
  sesvars <- select(all_fams, child_w21_4035_lopenr_person, father_w21_4035_lopenr_person,mother_w21_4035_lopenr_person, child_cohort) %>% 
    gather(parent,w21_4035_lopenr_person, mother_w21_4035_lopenr_person,father_w21_4035_lopenr_person) %>% 
    left_join(educ) %>% 
    group_by(child_w21_4035_lopenr_person) %>% 
    gather(year,bu, contains("bu_nivaa")) %>% 
    mutate(year = as.numeric(str_sub(year,start=-4))) %>% 
    filter(year==(child_cohort-1)) %>% 
    group_by(child_w21_4035_lopenr_person,parent) %>% 
    slice(1) %>% 
    ungroup %>% 
    group_by(child_w21_4035_lopenr_person) %>% 
    mutate(eduyears = case_when(bu==0 ~0,
                                bu==1 ~7,
                                bu==2 ~10,
                                bu==3 ~11,
                                bu==4 ~13,
                                bu==5 ~14,
                                bu==6 ~16,
                                bu==7 ~18,
                                bu==8 ~21,
                                bu==9 ~ NA,
                                TRUE ~ NA)) %>% 
    filter(!is.na(eduyears)) %>% 
    summarize(mean_eduyears = mean(eduyears), n_eduyears = n())
  
  ### Parental divorce for the parents
  theparents <- select(all_fams, child_w21_4035_lopenr_person, father_w21_4035_lopenr_person,mother_w21_4035_lopenr_person, child_cohort) %>% 
    gather(parent,w21_4035_lopenr_person, mother_w21_4035_lopenr_person,father_w21_4035_lopenr_person) %>% 
    left_join(select(fasteoppl, w21_4035_lopenr_person, bestemor_w21_4035_lopenr_person = mor_lnr))
  marstat <- fread("../../../data/register/originals/W21_4035_SIVILSTAND_1975_2021.csv")
  nrow(theparents)
  parents_marstat <- theparents %>% left_join(prefixit(marstat,"bestemor_")) %>% 
    select(-num_range("bestemor_sivilstand_",range = 2008:2021)) %>% 
    group_by(w21_4035_lopenr_person) %>% 
    gather(vyear, bestemor_sivstand, contains("sivilstand")) %>% 
    mutate(bestemor_year = str_sub(vyear,start=-4)) %>% 
    filter(!(bestemor_year>child_cohort)) %>% 
    select(-vyear,) %>% 
    group_by(w21_4035_lopenr_person, child_w21_4035_lopenr_person, bestemor_w21_4035_lopenr_person) %>% 
    summarize(anypardiv = any(bestemor_sivstand %in% c(4,5)))  %>% 
    select(-bestemor_w21_4035_lopenr_person)

  pardiv <- select(all_fams, child_w21_4035_lopenr_person, father_w21_4035_lopenr_person,mother_w21_4035_lopenr_person) %>% 
    left_join(rename(parents_marstat, father_pardiv = anypardiv), 
              by=c(child_w21_4035_lopenr_person = "child_w21_4035_lopenr_person",
                   father_w21_4035_lopenr_person = "w21_4035_lopenr_person")) %>% 
    left_join(rename(parents_marstat, mother_pardiv = anypardiv), 
              by=c(child_w21_4035_lopenr_person = "child_w21_4035_lopenr_person",
                   mother_w21_4035_lopenr_person = "w21_4035_lopenr_person")) %>% 
    mutate(anypardiv = if_else(father_pardiv | mother_pardiv,1,0)) %>% 
    group_by(child_w21_4035_lopenr_person) %>% 
    distinct

  
  ### Add genetics variables
  # Contains both SENTRIXID and IID
  pcabatch <- fread(here("../../../data/genetics/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc-cov-noMoBaIDs.txt")) %>% 
    select(SENTRIXID, IID, FID, BATCH = genotyping_batch, num_range("PC",1:10))
  pcasonly <- select(pcabatch,IID, num_range("PC",1:10))
  # Contains trio IIDS
  famfile <- fread(here("../../../data/genetics/MoBaPsychGen_v1/MoBaPsychGen_v1-ec-eur-batch-basic-qc.fam")) %>% 
    setNames(nm=c("child_FID","child_IID","mother_IID","father_IID","SEX","PHENO")) %>% 
    select(contains("IID"))

  ### PGIs
  pgi_path <- here("/tsd/p1354/data/durable/data/genetics/evas_pgis")
  pgi_files <-list.files(pgi_path,pattern = "*.all_score")
  length(pgi_files)
  
  read_pgi <- function(fn) {
    nm <- str_c("prsice_pgi_",str_sub(fn,start=8,end=-11))
    print(nm)
    df <- fread(input = here(pgi_path,fn)) %>% 
      setNames(nm=c("FID","IID",nm))
  }

  pgi_dfs <-map(pgi_files, read_pgi)
  all_pgis <- pgi_dfs %>% 
    map(~select(.x,contains("pgi_"))) %>% 
    bind_cols %>% bind_cols(select(pgi_dfs[[1]], FID, IID)) %>% 
    select(FID, IID, everything())

  # sbayes PGIs
  sbayes_path <- here("/tsd/p1354/data/durable/data/genetics/evas_pgis")
  sbayes_files <-list.files(sbayes_path,pattern = "*.all_score")
  length(sbayes_files)
  
  read_sbayes <- function(fn) {
    nm <- str_c("sbayes_pgi_",str_sub(fn,start=8,end=-11))
    print(nm)
    df <- fread(input = here(sbayes_path,fn)) %>% 
      setNames(nm=c("FID","IID",nm))
  }
  
  sbayes_dfs <-map(sbayes_files, read_sbayes)
  all_sbayes <- sbayes_dfs %>% 
    map(~select(.x,contains("sbayes_pgi_"))) %>% 
    bind_cols %>% bind_cols(select(sbayes_dfs[[1]], FID, IID)) %>% 
    mutate(across(-c(FID, IID), ~as.numeric(scale(.)))) %>% 
    select(FID, IID, everything()) 
  
    
  nrow(famfile)  
  child_focal_genetics <- prefixit(pcabatch, prefix="child_") %>%
    left_join(select(child_sentrix, -child_BATCH), by=c(child_SENTRIXID = "child_SENTRIX_ID")) %>% 
    left_join(famfile,by="child_IID") %>% 
    left_join(prefixit(all_pgis,"child_"), by="child_IID") %>% 
    left_join(prefixit(all_pgis,"mother_"), by="mother_IID") %>% 
    left_join(prefixit(all_pgis,"father_"), by="father_IID") %>% 
    left_join(prefixit(all_sbayes,"child_"), by="child_IID") %>% 
    left_join(prefixit(all_sbayes,"mother_"), by="mother_IID") %>% 
    left_join(prefixit(all_sbayes,"father_"), by="father_IID") %>% 
    left_join(prefixit(pcasonly,"mother_"), by="mother_IID") %>% 
    left_join(prefixit(pcasonly,"father_"), by="father_IID") %>% 
    filter(!is.na(PREG_ID_2796), !is.na(BARN_NR))
  nrow(child_focal_genetics)  

  ### Complete sample
  nrow(all_fams)
  complete_trios <- all_fams %>% 
    left_join(sesvars) %>% 
    left_join(pardiv, c("child_w21_4035_lopenr_person","father_w21_4035_lopenr_person","mother_w21_4035_lopenr_person")) %>% 
    left_join(child_focal_genetics) %>%
    filter(!is.na(child_prsice_pgi_adhd)) %>% 
    filter(!is.na(mother_prsice_pgi_adhd)) %>% 
    filter(!is.na(father_prsice_pgi_adhd)) %>% 
    group_by(child_w21_4035_lopenr_person) %>% 
    slice(1) %>% 
    ungroup %>% 
    select(everything())
  nrow(complete_trios)
  
  fwrite(complete_trios, here("data/complete-trios.csv"))
  message("Step 1. General trio data set created.")
} else {
  complete_trios <- fread(here("data/complete-trios.csv"))
  message("Step 1. Read previously generated trio data set.")
}



###
### Step 2. Make outcome variables, and set up final data set.
###
if (STEP2) {
  ### Read in basic data
  trios <- fread(here("data/complete-trios.csv"))
  ids <- select(trios, contains("lopenr_person"), child_cohort, mother_cohort, father_cohort)
  moms <- select(ids, mor_lnr = mother_w21_4035_lopenr_person) %>% distinct
  
  fasteoppl <- fread(here("../../../data/register/originals/W21_4035_FASTE_OPPL.csv")) %>% 
    select(w21_4035_lopenr_person, foedselsaar, mor_lnr, far_lnr, kjoenn, foedsels_aar_mnd, doeds_aar_mnd)
  
  ### Fertility outcomes
  
  # All children to our moms
  
  moba_kids <- select(ids, w21_4035_lopenr_person = child_w21_4035_lopenr_person) %>% 
    mutate(mobakid=1)
  all_kids <- select(ids, mor_lnr = mother_w21_4035_lopenr_person) %>% 
    distinct %>% left_join(fasteoppl) %>% left_join(moba_kids)
  
  fertility_outcomes <- all_kids %>% group_by(mor_lnr) %>% arrange(mor_lnr,foedsels_aar_mnd) %>% 
    mutate(birth_order = row_number()) %>% 
    mutate(istwin = if_else(lead(foedsels_aar_mnd)==foedsels_aar_mnd,1,0)) %>%
    mutate(next_bdate = lead(foedsels_aar_mnd)) %>%
    mutate(next_bdate = if_else(istwin==1, lead(foedsels_aar_mnd,2), next_bdate)) %>% 
    mutate(next_bdate_cm = num_to_cm(next_bdate)) %>% 
    mutate(samedad = if_else(lead(far_lnr)==far_lnr,1,0)) %>% 
    mutate(foedsels_cm = num_to_cm(foedsels_aar_mnd)) %>% 
    mutate(subsequent_birth_cm = next_bdate_cm-foedsels_cm) %>%
    mutate(subsequent_birth_any = if_else(is.na(subsequent_birth_cm),0,1)) %>% 
    mutate(subsequent_birth = if_else(((subsequent_birth_any==1) & (samedad==0)),0,subsequent_birth_any)) %>% 
    mutate(fertility_outcome = subsequent_birth) %>% 
    mutate(fertility_duration = if_else(subsequent_birth==1,subsequent_birth_cm,(120*12)+1)) %>% 
    filter(mobakid==1) %>% 
    ungroup %>% 
    rename(child_w21_4035_lopenr_person = w21_4035_lopenr_person, 
           mother_w21_4035_lopenr_person = mor_lnr,
           father_w21_4035_lopenr_person = far_lnr)
  
  ###
  ### Getting married for our moms
  ###
  samliv <- fread(here("../../../data/register/originals/W21_4035_FAMILIENR_SIVILSTAND.csv"))
  
  moms_samliv <- all_kids %>% filter(mobakid==1) %>%  
    left_join(samliv, by=c(mor_lnr="w21_4035_lopenr_person"))
  #rm("samliv")
  
  all_years_moms_samliv <- moms_samliv %>% 
    filter(mobakid==1) %>% 
    mutate(rn = row_number()) %>% 
    gather(key,value, contains("familienr"),contains("sivilstand")) %>% 
    mutate(year = str_sub(key,start=-4)) %>% 
    mutate(var = str_sub(key,end=-6)) %>% 
    select(-key) %>% 
    group_by(rn) %>% 
    spread(var,value) %>% 
    filter(year>foedselsaar)   # Must look at years after birth year for registation lag
  
  dissolution_py <- all_years_moms_samliv %>% 
    filter(far_lnr!="") %>% 
    arrange(rn,year) %>% 
    mutate(year = as.numeric(year)) %>% 
    group_by(rn) %>% 
    mutate(childs_age = year-foedselsaar) %>% 
    mutate(dissolution_year = case_when((lag(lopenr_familienr,1)==far_lnr) & (lopenr_familienr==mor_lnr) ~year,
                                        TRUE ~ 9999)) %>% 
    mutate(dissolution_year = min(dissolution_year)) %>% 
    filter(!(year>dissolution_year)) %>% 
    mutate(dissolution = if_else(year==dissolution_year,1,0))
  
  dissolution_surv <- dissolution_py %>% group_by(rn) %>% 
    mutate(dissolution_outcome = max(dissolution), dissolution_duration = max(childs_age)) %>% 
    ungroup %>% 
    rename(child_w21_4035_lopenr_person = w21_4035_lopenr_person, 
           mother_w21_4035_lopenr_person = mor_lnr,
           father_w21_4035_lopenr_person = far_lnr) %>% 
    select(dissolution_outcome, dissolution_duration, contains("lopenr_person")) %>% 
    group_by(child_w21_4035_lopenr_person, mother_w21_4035_lopenr_person, father_w21_4035_lopenr_person) %>% 
    slice(1) %>% ungroup
  
  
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
    mutate(marriage_outcome = max(marriage), marriage_duration = max(childs_age)) %>% 
    ungroup %>% 
    rename(child_w21_4035_lopenr_person = w21_4035_lopenr_person, 
           mother_w21_4035_lopenr_person = mor_lnr,
           father_w21_4035_lopenr_person = far_lnr) %>% 
    select(marriage_outcome, marriage_duration, contains("lopenr_person")) %>% 
    group_by(child_w21_4035_lopenr_person, mother_w21_4035_lopenr_person, father_w21_4035_lopenr_person) %>% 
    slice(1) %>% ungroup
  
  ### Link together different outcomes
  final_df <- trios %>% 
    left_join(fertility_outcomes) %>% 
    left_join(marriage_surv) %>% 
    left_join(dissolution_surv) %>% 
    mutate(dissolution_outcome5 = if_else(dissolution_outcome==1 & dissolution_duration<6,1,0)) %>% 
    mutate(dissolution_outcome10 = if_else(dissolution_outcome==1 & dissolution_duration<11,1,0)) %>% 
    mutate(fertility_outcome5 = if_else(fertility_outcome==1 & fertility_duration<(6*12),1,0)) %>% 
    mutate(fertility_outcome10 = if_else(fertility_outcome==1 & fertility_duration<(11*12),1,0)) %>% 
    mutate(marriage_outcome5 = if_else(marriage_outcome==1 & marriage_duration<6,1,0)) %>% 
    mutate(marriage_outcome10 = if_else(marriage_outcome==1 & marriage_duration<11,1,0)) %>% 
    mutate(across(contains("pgi_"), myscale)) %>% 
    mutate(age1st = firstbirth-mother_cohort)
  
  fwrite(final_df, here("data/final_df.csv"))
  message("Step 2. Final data set created again.")
} else {
  final_df <- fread(here("data/final_df.csv"))
  message("Step 2. Read previously generated final data set.")
}

.libPaths("/tsd/p1354/home/p1354-torkildl/R/x86_64-redhat-linux-gnu-library/4.5")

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
library(future)
library(furrr)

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


STEP3 = TRUE        # Rerun analysis
STEP4 = FALSE       # Recreate figures and other output

if (!(STEP3 | STEP4)) stop("Nothing more to do!")

### Read common definitions
source("/tsd/p1354/data/durable/users/eva/evocative/definitions.R")

### Run all regression models
###
if (STEP3) {
  final_df <- fread("/tsd/p1354/data/durable/users/eva/evocative/data/final_df.csv")

  makemodel <- function(params) {
    split_params = str_split(params, pattern = ":")[[1]]
    message("Running model: ",params)
    model_no <- split_params[1]
    pgi <- split_params[2]
    model_def = split_params[3]
    sample_sex = split_params[4]
    sample_ses = split_params[5]
    sample_age = split_params[6]
    sample_neb = split_params[7]
    sample_pdv = split_params[8]
    followup <- split_params[9]
    outcome_type <- split_params[10]
    pgi_type <- split_params[11]
    
    xfactor <- case_when(model_def=="trio" ~ str_c("child_",pgi," + mother_",pgi," + father_",pgi,"+",parent_pcs),
                         model_def=="mother" ~ str_c("mother_",pgi," + ", mother_pcs),
                         model_def=="father" ~ str_c("father_",pgi," + ",father_pcs),
                         TRUE ~ "1")
  
    theformula <- as.formula(str_c(outcome_type,"_", followup," ~ ",xfactor))
    
    thesample_sex <- case_when(sample_sex=="all_families" ~ "TRUE",
                           sample_sex=="boys_only" ~ "child_female==0",
                           sample_sex=="girls_only" ~ "child_female==1",
                           TRUE~"TRUE")
    
    thesample_ses <- case_when(sample_ses=="all_families" ~ "TRUE",
                               sample_ses=="high_SES" ~ "mean_eduyears>14.5",
                               sample_ses=="low_SES" ~"mean_eduyears<15",
                               TRUE~"TRUE")

    thesample_age <- case_when(sample_age=="all_families" ~ "TRUE",
                               sample_age=="lowage" ~ "age1st<28",
                               sample_age=="highage" ~ "age1st>27",
                               TRUE~"TRUE")

    thesample_neb <- case_when(sample_neb=="all_families" ~ "TRUE",
                               sample_neb=="firstborn" ~ "birth_order==1",
                               sample_neb=="secondplus" ~ "birth_order>1",
                               TRUE~"TRUE")

    thesample_pdv <- case_when(sample_pdv=="all_families" ~ "TRUE",
                               sample_pdv=="nopardiv" ~ "anypardiv==0",
                               sample_pdv=="anypardiv" ~ "anypardiv==1",
                               TRUE~"TRUE")
    

    thesample <- str_c(thesample_sex,thesample_ses,thesample_age, thesample_neb, thesample_pdv,sep = " & ")
    df <- filter(final_df, eval(parse(text = thesample)))
    if (pgi_type=="prsice") {
      names(df) <- sub("_prsice_", "_", names(df))
    }
    if (pgi_type=="sbayes") {
      names(df) <- sub("_sbayes_", "_", names(df))
    }

    themodel<- glm(family="binomial", formula=theformula, data=df)
    thecoefs <- tidy(themodel, conf.int=TRUE)
  }
  
  # How many different model combinations?
  length(pgis)*length(model_defs)*length(sample_sex)*length(sample_ses)*length(sample_age)*length(sample_neb)*length(sample_pdv)*length(followups)*length(outcomes)*length(pgi_type)
  
  # Set up all different combinations
  all_model_specs <- expand.grid(pgis, model_defs, sample_sex,sample_ses,sample_age,sample_neb, sample_pdv, followups, outcomes, pgi_type) %>% 
    setNames(nm=c("pgi","model_def","sample_sex","sample_ses","sample_age","sample_neb","sample_pdv","followup","outcome_type","pgi_type")) %>% 
    mutate(model_no = row_number()) %>% 
    unite(col="params",model_no,pgi,model_def,sample_sex,sample_ses,sample_age,sample_neb,sample_pdv,followup,outcome_type,pgi_type, remove=FALSE, sep=":")

  plan(multicore,workers=55)
  all_model_results <- pull(all_model_specs,"params") %>% setNames(nm=.) %>%
   future_map(makemodel) %>% bind_rows(.id="params")

  my_labels <- bind_rows(data.frame(PGI = names(pgis), term = str_c("child_",pgis)),
                      data.frame(PGI = names(pgis), term = str_c("father_",pgis)),
                      data.frame(PGI = names(pgis), term = str_c("mother_",pgis)))
  
  complete_results <- all_model_specs %>% left_join(all_model_results) %>% 
    mutate(followup = unlist(followup)) %>% 
    mutate(model_def = unlist(model_def)) %>% 
    mutate(sample_sex = unlist(sample_sex)) %>% 
    mutate(sample_ses = unlist(sample_ses)) %>% 
    mutate(sample_age = unlist(sample_age)) %>% 
    mutate(sample_neb = unlist(sample_neb)) %>% 
    mutate(sample_pdv = unlist(sample_pdv)) %>% 
    mutate(outcome_type = unlist(outcome_type)) %>% 
    mutate(or = exp(estimate)) %>% 
    mutate(conf_or.high = exp(estimate+1.96*std.error)) %>% 
    mutate(conf_or.low = exp(estimate-1.96*std.error)) %>% 
    mutate(sig = if_else(p.value<0.05,"1","0")) %>% 
    mutate(bonsig = if_else(p.value<(0.05/length(pgis)),"1","0")) %>% 
    left_join(my_labels) %>% 
    mutate(Outcome = case_when(outcome_type=="dissolution" ~"Partnership\ndissolution",
                               outcome_type=="marriage" ~"Transition\nto marriage",
                               outcome_type=="fertility" ~"Another\nchildbirth"))
    
  
  fwrite(complete_results,"/tsd/p1354/data/durable/users/eva/evocative/data/complete_results.csv")
  message("Step 3. Models re-estimated.")
} else {
  message("Step 3. No models run.")
}

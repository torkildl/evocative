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


###
### Common definitions
###

### PGI set
pgis <- c(# Cognitive-behavioral
          "ADHD" = "pgi_adhd",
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
          # Deelopmental trajectories
          "Autism" = "pgi_autism",
          "Obsessive-compulsive syndrome" = "pgi_ocs",
          "Epilepsy" = "pgi_epilepsy",
          "Tourette's syndrome" = "pgi_tourette")
length(pgis)
pgi_info <- data.frame(PGI = names(pgis), pgi = pgis) %>% mutate(pgi_order = row_number()) %>% remove_rownames()

### Outcome definitions
outcomes <- c("fertility","marriage","dissolution")

### Variable sets
parent_pcs <- "mother_PC1 + mother_PC2 + mother_PC3 + mother_PC4 + mother_PC5 + father_PC1 + father_PC2 + father_PC3 + father_PC4 + father_PC5"
child_pcs <- "child_PC1 + child_PC2 + child_PC3 + child_PC4 + child_PC5"
controls <- "child_female + child_cohort"

### Model specifications
model_defs <- list("child","trio","trio_controls","trio_noPCs")
sample_sex <- list("all_families","boys_only","girls_only")
sample_ses <- list("all_families","high_SES","low_SES")
sample_age <- list("all_families","lowage","highage")
sample_neb <- list("all_families","firstborns","secondplus")
followups <- list("outcome","outcome5","outcome10")
link_functions <- list("ols", "logit")


STEP3 = FALSE      # Rerun analysis
STEP4 = TRUE       # Recreate figures and other output

if (!(STEP3 | STEP4)) stop("Nothing more to do!")

###
### Run all regression models
###
if (STEP3) {
  final_df <- fread(here("data/final_df.csv"))

  makemodel <- function(params) {
    #params <- all_model_specs$params %>% tail(2) %>% head(1)
    split_params = str_split(params, pattern = ":")[[1]]
    message("Running model: ",params)
    model_no <- split_params[1]
    pgi <- split_params[2]
    model_def = split_params[3]
    sample_sex = split_params[4]
    sample_ses = split_params[5]
    sample_age = split_params[6]
    sample_neb = split_params[7]
    link_function = split_params[8]
    followup <- split_params[9]
    outcome_type <- split_params[10]
  
    xfactor <- case_when(model_def=="trio" ~ str_c("child_",pgi," + mother_",pgi," + father_",pgi,"+",parent_pcs),
                         model_def=="trio_controls" ~ str_c("child_",pgi," + mother_",pgi," + father_",pgi, "+",controls,"+",parent_pcs),
                         model_def=="child" ~str_c("child_",pgi,"+", child_pcs),
                         model_def=="trio_noPCs" ~ str_c("child_",pgi," + mother_",pgi," + father_",pgi),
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
    
    thesample <- str_c(thesample_sex,thesample_ses,thesample_age, thesample_neb, sep = " & ")
    df <- filter(final_df, eval(parse(text = thesample)))
  
    if (link_function=="ols") {
      themodel <- lm(data=df, formula=theformula)
    } else if (link_function=="logit") {
      themodel<- glm(family="binomial", formula=theformula, data=df)
    } else {
      themodel <- NULL
    }
    thecoefs <- tidy(themodel, conf.int=TRUE)
  }
  
  # How many different model combinations?
  length(pgis)*length(model_defs)*length(sample_sex)*length(sample_ses)*length(sample_age)*length(sample_neb)*length(link_functions)*length(followups)*length(outcomes)
  
  # Set up all different combinations
  all_model_specs <- expand.grid(pgis, model_defs, sample_sex,sample_ses,sample_age,sample_neb, link_functions, followups, outcomes) %>% 
    setNames(nm=c("pgi","model_def","sample_sex","sample_ses","sample_age","sample_neb","link_function","followup","outcome_type")) %>% 
    mutate(model_no = row_number()) %>% 
    unite(col="params",model_no,pgi,model_def,sample_sex,sample_ses,sample_age,sample_neb,link_function,followup,outcome_type, remove=FALSE, sep=":")
    
  
  all_model_specs %>% sample_n(size=3) %>% pull("params") %>% map(makemodel)
  
  all_model_results <- pull(all_model_specs,"params") %>% setNames(nm=.) %>% 
    map(makemodel) %>% bind_rows(.id="params")
  
  my_labels <- bind_rows(data.frame(PGI = names(pgis), term = str_c("child_",pgis)),
                      data.frame(PGI = names(pgis), term = str_c("father_",pgis)),
                      data.frame(PGI = names(pgis), term = str_c("mother_",pgis)))
  
  complete_results <- all_model_specs %>% left_join(all_model_results) %>% 
    mutate(followup = unlist(followup)) %>% 
    mutate(model_def = unlist(model_def)) %>% 
    mutate(link_function = unlist(link_function)) %>% 
    mutate(sample_sex = unlist(sample_sex)) %>% 
    mutate(sample_ses = unlist(sample_ses)) %>% 
    mutate(sample_age = unlist(sample_age)) %>% 
    mutate(sample_neb = unlist(sample_neb)) %>% 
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
    
  
  fwrite(complete_results,here("data/complete_results.csv"))
  message("Step 3. Models re-estimated.")
} else {
  message("Step 3. No models run.")
}



###
### Data presentation and visualization
###
if (!STEP4) { 
  stop("Not remaking graphs.")
}
### Obtain main results from analysis in complete_results
complete_results <- fread("data/complete_results.csv") %>% 
  select(-PGI) %>% 
  mutate(bonsig = as.character(bonsig)) %>% 
  mutate(across(c(or,conf_or.high,conf_or.low), as.numeric)) %>% 
  filter(pgi %in% pgis) %>%
  left_join(pgi_info) %>%
  filter(str_detect(term, "child_pgi"))

### Write out plotted data to a shareable file
fwrite(complete_results, here("results/main_results.csv"))

### Preparatory definitions
cols_sig <- c("1"="black","0"="grey50")
cols_split_sig<- c("1"="black","0"="grey50")

### Annotation plot to add to plots
# Define bracket labels and positions, color
anno_color = "grey50"
group_df <- data.frame(
  label = c("Cognitive / behavioral", "Mental health", "Physical Health", "Developmental trajectories"),
  x_start = c(1.1, 4.9, 8.7, 14),
  x_end = c(3.8, 7.7, 13, 17),
  y = 1
)
group_df$x_start <- group_df$x_start - 0.3
group_df$x_end <- group_df$x_end + 0.3
annotation_plot <- ggplot(group_df) +
  # Horizontal bracket
  geom_segment(aes(x = x_start, xend = x_end, y = y, yend = y), color = anno_color) +
  # Vertical bars (like a bracket)
  geom_segment(aes(x = x_start, xend = x_start, y = y - 0.04, yend = y + 0.0), color=anno_color) +
  geom_segment(aes(x = x_end, xend = x_end, y = y - 0.04, yend = y + 0.0), color=anno_color) +
  # Label
  geom_text(aes(x = (x_start + x_end)/2, y = y + 0.05, label = label), size = 3, color=anno_color) +
  coord_cartesian(xlim = c(-0.5, 17), ylim = c(0.9, 1.15)) +
  theme_void()
annoplot <- function(theplot) {
  cowplot::plot_grid(annotation_plot, theplot,ncol=1,rel_heights = c(0.12,1))
}

### Preferred results
preferred_results <- complete_results %>% 
  filter(link_function=="logit",model_def=="trio",followup=="outcome")


### Main plot
plot1_main_df <- preferred_results  %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))
plot1_main <- plot1_main_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, color=bonsig)) +
    geom_pointrange(size=0.25) +
    scale_color_manual(values=cols_sig) +
    ylim(0.8,1.25) + 
    facet_wrap(~Outcome,ncol=1,strip.position="left")+
    geom_hline(yintercept = 1.0, linetype=2) +
    ylab("Odds ratio") + xlab("Polygenic index") +
    theme_bw(base_size = 8) +
    theme(
      # Some journals prefer no major grid lines or minimal styling
      panel.grid.major = element_line(linewidth = 0.2),
      panel.grid.minor = element_blank(),
      
      # Facet labels in 8 pt as well
      strip.text = element_text(size = 6),
    
      # Typically journals prefer black text for all text elements
      text = element_text(colour = "black"),
    
      # Make sure axis text is also at 8 pt
      axis.text = element_text(size = 8),

      # Rotate pgi labels 45*
      axis.text.x = element_text(angle=45,hjust=1),
      axis.text.y = element_text(size=6),
      # Possibly no legend if not needed
      legend.position = "none"
    )
plot1_main
annotated_plot1_main <- annoplot(plot1_main)
ggsave(plot=annotated_plot1_main, filename=here("results/plot1_main.pdf"),dpi="print", width = 180,height = 165,units = "mm")
ggsave(plot=annotated_plot1_main, filename=here("results/plot1_main.png"),dpi="print", width = 180,height = 165,units = "mm")

### Sex split plot
plot2_sex_df <- preferred_results %>% 
  filter(sample_sex!="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  mutate(Sex = if_else(sample_sex=="girls_only","Girl","Boy")) %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))
plot2_sex <- plot2_sex_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, linetype=Sex, shape=Sex, color=bonsig)) +
    geom_pointrange(position=position_dodge2(width = 0.2),size=0.3) +
    ylim(0.8,1.25) + 
    scale_color_manual(values=cols_sig) +
    geom_hline(yintercept = 1.0, linetype=2) +
    ylab("Odds ratio") + xlab("Polygenic index") +
    guides(color="none") + 
    facet_wrap(~Outcome, ncol=1, strip.position="left")+
    theme_bw(base_size = 8) +
    theme(
    # Some journals prefer no major grid lines or minimal styling
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    
    # Facet labels in 8 pt as well
    strip.text = element_text(size = 6),
    
    # Typically journals prefer black text for all text elements
    text = element_text(colour = "black"),
    
    # Make sure axis text is also at 8 pt
    axis.text = element_text(size = 8),
    # Rotate pgi labels 45*
    axis.text.x = element_text(angle=45,hjust=1),
    axis.text.y = element_text(size=6),
    
    # Possibly no legend if not needed
    legend.position = "bottom",
    legend.text=element_text(size=8)
  )
plot2_sex
annotated_plot2_sex <- annoplot(plot2_sex)
ggsave(plot=annotated_plot2_sex, filename=here("results/plot2_sex.pdf"),dpi="print", width = 180,height = 180,units = "mm")
ggsave(plot=annotated_plot2_sex, filename=here("results/plot2_sex.png"),dpi="print", width = 180,height = 180,units = "mm")

### SES split plot
plot3_ses_df <- preferred_results %>%  
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses!="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  mutate(SES = if_else(sample_ses=="high_SES","Above median","Below median")) %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))
plot3_ses <- plot3_ses_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, linetype=SES,  shape=SES,color=bonsig)) +
    geom_pointrange(position=position_dodge2(width = 0.2),size=0.3) +
    ylim(0.8,1.25) + 
    scale_color_manual(values=cols_sig) +
    geom_hline(yintercept = 1.0, linetype=2) +
    ylab("Odds ratio") + xlab("Polygenic index") +
    guides(color="none")+
    facet_wrap(~Outcome, ncol=1, strip.position="left")+
    theme_bw(base_size = 8) +
    theme(
      # Some journals prefer no major grid lines or minimal styling
      panel.grid.major = element_line(linewidth = 0.2),
      panel.grid.minor = element_blank(),
      
      # Facet labels in 8 pt as well
      strip.text = element_text(size = 6),
      
      # Typically journals prefer black text for all text elements
      text = element_text(colour = "black"),
      
      # Make sure axis text is also at 8 pt
      axis.text = element_text(size = 8),
      # Rotate pgi labels 45*
      axis.text.x = element_text(angle=45,hjust=1),
      axis.text.y = element_text(size=6),
      
      # Possibly no legend if not needed
      legend.position = "bottom",
      legend.text=element_text(size=8)
    )
plot3_ses
annotated_plot3_ses <- annoplot(plot3_ses)
ggsave(plot=annotated_plot3_ses, filename=here("results/plot3_ses.pdf"),dpi="print", width = 180,height = 180,units = "mm")
ggsave(plot=annotated_plot3_ses, filename=here("results/plot3_ses.png"),dpi="print", width = 180,height = 180,units = "mm")

### Age at first birth plot
plot4_age_df <- preferred_results %>% filter(str_detect(term,"child_pgi")) %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age!="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  mutate(Age = if_else(sample_age=="lowage","Below median","Above median")) %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))


plot4_age <- plot4_age_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, linetype=Age, shape=Age, color=bonsig)) +
    geom_pointrange(position=position_dodge2(width = 0.2),size=0.3) +
    ylim(0.8,1.25) + 
    scale_color_manual(values=cols_sig) +
    geom_hline(yintercept = 1.0, linetype=2) +
    ylab("Odds ratio") + xlab("Polygenic index") +
    guides(color="none") + 
    facet_wrap(~Outcome,ncol=1,strip.position="left")+
    # coord_flip() +
    theme_bw(base_size = 8) +
    theme(
      # Some journals prefer no major grid lines or minimal styling
      panel.grid.major = element_line(linewidth = 0.2),
      panel.grid.minor = element_blank(),
    
      # Facet labels in 8 pt as well
      strip.text = element_text(size = 6),
    
      # Typically journals prefer black text for all text elements
      text = element_text(colour = "black"),
    
      # Make sure axis text is also at 8 pt
      axis.text = element_text(size = 8),
      # Rotate pgi labels 45*
      axis.text.x = element_text(angle=45,hjust=1),
      axis.text.y = element_text(size=6),
      
      # Possibly no legend if not needed
      legend.position = "bottom",
      legend.text=element_text(size=8)
    )
plot4_age
annotated_plot4_age <- annoplot(plot4_age)
ggsave(plot=annotated_plot4_age, filename=here("results/plot4_age.pdf"),dpi="print", width = 180,height = 180,units = "mm")
ggsave(plot=annotated_plot4_age, filename=here("results/plot4_age.png"),dpi="print", width = 180,height = 180,units = "mm")

### Birth order split plot
plotS1_BO_df <- preferred_results %>% filter(str_detect(term,"child_pgi")) %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb!="all_families") %>% 
  mutate(BO = if_else(sample_neb=="firstborns","Firstborn","Not firstborn")) %>% 
  mutate(PGI = factor(PGI, levels = names(pgis))) 

plotS1_BO <- plotS1_BO_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, linetype=BO,  shape=BO,color=bonsig)) +
  geom_pointrange(position=position_dodge2(width = 0.2),size=0.3) +
  ylim(0.8,1.25) + 
  scale_color_manual(values=cols_sig) +
  geom_hline(yintercept = 1.0, linetype=2) +
  ylab("Odds ratio") + xlab("Polygenic index") +
  guides(color="none")+
  facet_wrap(~Outcome, ncol=1, strip.position="left")+
  #  coord_flip() +
  theme_bw(base_size = 8) +
  theme(
    # Some journals prefer no major grid lines or minimal styling
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank(),
    
    # Facet labels in 8 pt as well
    strip.text = element_text(size = 6),
    
    # Typically journals prefer black text for all text elements
    text = element_text(colour = "black"),
    
    # Make sure axis text is also at 8 pt
    axis.text = element_text(size = 8),
    # Rotate pgi labels 45*
    axis.text.x = element_text(angle=45,hjust=1),
    axis.text.y = element_text(size=6),
    
    # Possibly no legend if not needed
    legend.position = "bottom",
    legend.text=element_text(size=8)
  )
plotS1_BO
annotated_plotS1_BO <- annoplot(plotS1_BO)
ggsave(plot=annotated_plotS1_BO, filename=here("results/plotS1_BO.pdf"),dpi="print", width = 180,height = 180,units = "mm")
ggsave(plot=annotated_plotS1_BO, filename=here("results/plotS1_BO.png"),dpi="print", width = 180,height = 180,units = "mm")


###
### Multiverse analysis
###
multidf <- complete_results %>% 
  select(estimate, std.error, p.value, conf.low, conf.high, design_PGI = PGI, 
         design_sample_sex=sample_sex, design_sample_ses=sample_ses, design_sample_age=sample_age, design_sample_neb=sample_neb, 
         design_FollowUp = followup, design_Outcome=outcome_type, design_ModelSpec = model_def, design_StatProc = link_function) %>% 
  mutate(across(starts_with("design_"), as.factor)) %>% 
  arrange(estimate) %>% 
  mutate(spec_id = row_number())

# Which factors
metamod <- lm(select(multidf,estimate,starts_with("design_")), formula=estimate ~ .)
summary(metamod)
metamod %>% tidy %>% filter(p.value<0.05) %>% 
  filter(!str_detect(term,"_PGI")) %>% 
  filter(!str_detect(term,"_Outcome")) %>% 
  filter(term!="(Intercept)") %>% knitr::kable()


### Specification curve
# 3.1 Rank and CI
df2 <- multidf %>%
  arrange(estimate) %>%
  mutate(rank = row_number())

# 3.2 Long form for design‐heatmap
df_long <- df2 %>%
  pivot_longer(
    cols      = starts_with("design_"),
    names_to  = "design",
    values_to = "value"
  ) %>% 
  mutate(lbl = case_when(design=="design_sample_sex" ~ "Sex split",
                         design=="design_sample_ses" ~ "SES split",
                         design=="design_sample_age" ~ "Age split",
                         design=="design_sample_neb" ~ "BO split",
                         design=="design_ModelSpec" ~ "Model\nspec.",
                         design=="design_FollowUp" ~ "Follow-up\nlength",
                         design=="design_StatProc" ~ "OLS vs\nlogit",
                         TRUE ~ "Other")) %>% 
  mutate(collbl = case_when(lbl=="Sex split" & value=="all_families" ~ "No sex split",
                            lbl=="SES split" & value=="all_families" ~ "No SES split",
                            lbl=="Age split" & value=="all_families" ~ "No age split",
                            lbl=="BO split" & value=="all_families" ~ "No BO split",
                            value=="high_SES" ~ "High SES",
                            value=="low_SES" ~ "Low SES",
                            value=="boys_only" ~ "Boys",
                            value=="girls_only" ~ "Girls",
                            value=="lowage" ~ "Low age",
                            value=="highage" ~ "High age",
                            value=="firstborns" ~ "Firstborn",
                            value=="secondplus" ~ "Not firstborn",
                            value=="trio" ~ "Trio (main)",
                            value=="trio_noPCs" ~ "Trio w/o PCs",
                            value=="child" ~ "Child",
                            value=="trio_controls" ~ "Trio & ctrls",
                            value=="logit" ~ "Logit",
                            value=="ols" ~ "OLS",
                            value=="outcome" ~ "Max.",
                            value=="outcome5" ~ "5 years",
                            value=="outcome10" ~ "10 years",
                            TRUE~"Other"))


my_palette <- c(
  # OLS vs logit (nominal) – Blue (cool, analytic)
  "Logit"   = "#6FA8DC",   # sky blue
  "OLS"     = "#0B5394",   # deep blue
  
  # Follow-up length (ranked) – Orange (warm, intuitive)
  "Max."    = "#F9A03F",   # light orange
  "10 years"= "#F47C20",   # orange
  "5 years" = "#A3471C",   # dark rust
  
  # Model specification (nominal) – Pink/purple (neutral, technical)
  "Child"        = "#F6B4D8",   # light pink
  "Trio (main)"  = "#E26EA6",   # pink
  "Trio & ctrls" = "#B7387A",   # strong magenta
  "Trio w/o PCs" = "#7C1C4D",   # deep raspberry
  
  # BO split (ranked) – Cyan/teal
  "Firstborn"     = "#B8E2F2",   # soft cyan
  "No BO split"   = "#3BAFDA",   # medium cyan
  "Not firstborn" = "#005B82",   # dark teal
  
  # Age split (ranked) – Red
  "Low age"        = "#FFC4B2",   # light coral
  "No age split"   = "#E06666",   # red
  "High age"       = "#990000",   # deep red
  
  # SES split (ranked) – Green
  "Low SES"        = "#C2EABD",   # pastel green
  "No SES split"   = "#6AA84F",   # medium green
  "High SES"       = "#274E13",   # forest green
  
  # Sex split (ranked) – Purple
  "Boys"         = "#D5BAE8",   # lavender
  "No sex split" = "#A64D79",   # medium purple
  "Girls"        = "#5E2750"    # plum
)

# 3.3 Coefficient plot
p1 <- ggplot(df2, aes(x = rank, y = estimate)) +
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), linewidth = 0.2) +
  geom_point(size=0.10,color="white") + 
  scale_x_continuous(limits = c(0,99145), breaks = NULL, expand = c(0,0)) + 
  labs(y = "Estimate ± 95% CI", x = NULL) +
  theme_minimal()

# 3.4 Heatmap of design flags
p2df <- filter(df_long, !(design %in% c("design_PGI","design_Outcome"))) #%>% 
  #mutate(lbl = factor(lbl, levels = c("Sex split","SES split", "Age split","BO split", "Model\nspec.","Follow-up\nlength","OLS vs\nlogit")))
table(p2df$lbl)
table(p2df$collbl)

p2 <- ggplot(p2df, aes(x = rank, y = lbl, fill = factor(collbl))) +
  geom_tile(color = NA, height = 1) +                   # thicker tiles
  scale_fill_manual(values = my_palette) +
  scale_x_continuous(limits = c(0, 99145), expand = c(0, 0)) +
  guides(fill="none") + 
  theme_minimal(base_size = 8) +
  theme(
    axis.title = element_blank(),
    axis.text.y = element_text(size = 6),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_blank()
  )

# Legend
# Define labels and their x positions
p3labels <- c(
  "Child", "Trio (main)", "Trio & ctrls", "Trio w/o PCs",
  "OLS", "Logit"
)
p3_x_positions <- c(8000, 20000, 32000, 44000, 66000, 78000)
p3df <- data.frame(
  label = p3labels,
  x = p3_x_positions,
  tile_y = 1,         # where tiles go
  text_y = 0.3        # where labels go
)
# Add fill colors
p3df$fill <- my_palette[p3df$label]

p3 <- ggplot(p3df) +
  geom_tile(aes(x = x, y = tile_y, fill = label),
            width = 5000, height = 0.7, color = "white") +
  geom_text(aes(x = x, y = text_y, label = label),
            size = 2, color = "black") +
  scale_fill_manual(values = my_palette) +
  coord_cartesian(xlim = c(0, 99145), ylim = c(0, 1.8), expand = FALSE) +
  theme_void() +
  theme(legend.position = "none")

# 3.5 Stack them
plotS2_multiverse <- p1 / p2 / p3 + plot_layout(heights = c(4,2,0.5))
plotS2_multiverse

ggsave(plot = plotS2_multiverse, filename = here("results/plotS2_multiverse.png"), 
       width = 180, height=130, units="mm", dpi="retina")
ggsave(plot = plotS2_multiverse, filename = here("results/plotS2_multiverse.pdf"), 
       width = 180, height=130, units="mm", dpi="retina")



###
### SES effect variation
###
plotS3_effectsbyses <- complete_results %>% 
  mutate(Outcome = case_when(Outcome=="Another\nchildbirth" ~ "Another childbirth",
                             Outcome=="Partnership\ndissolution" ~ "Partnership dissolution",
                             TRUE ~ "Transition to marriage")) %>% 
  filter(sample_ses %in% c("high_SES","low_SES")) %>%
  mutate(sample_ses = if_else(sample_ses=="high_SES","High SES","Low SES")) %>% 
  ggplot(aes(fill=sample_ses, x=or)) + 
    geom_density(alpha=.6,) + 
    scale_y_continuous(trans = scales::pseudo_log_trans(base = 2)) + 
    facet_wrap(~Outcome, ncol=1, strip.position="right") +
    coord_cartesian(xlim = c(0.7,1.3)) + 
    ylab("") + xlab("Odds ratio") + 
    theme_minimal() + 
    theme(legend.position = "bottom", legend.title = element_blank(), 
          axis.text.y = element_text(size=8),
          axis.text.x = element_text(size=8),
          axis.title.y = element_blank(),
          axis.title.x = element_text(size=9)
    )
plotS3_effectsbyses
ggsave(plot=plotS3_effectsbyses,filename = here("results/plotS3_effectsbyses.pdf"), width=180, units="mm")
ggsave(plot=plotS3_effectsbyses,filename = here("results/plotS3_effectsbyses.png"), width=180, units="mm")

###
### Table 1 descriptive stats
###
table1 <- fread("data/final_df.csv") %>% 
  select(Sex = kjoenn, BO = birth_order, Cohort = foedselsaar, 
         Mother_Cohort = mother_cohort, Father_Cohort = father_cohort, 
         age1st,mean_eduyears, contains("outcome")) %>% 
  gather(var,val) %>% 
  group_by(var) %>% 
  filter(!is.na(val)) %>% 
  summarize(N_valid = n(), M = mean(val), SD = sd(val), Min = min(val), Max = max(val)) %>% 
  rename(Variable = var) %>% 
  knitr::kable(digits = 2, format="markdown") %>% paste(collapse="\n")
write_file(table1, file = here("results/table1.md"))

###
### Numerical results tables
###

group_names <- setNames(nm=c("Another childbirth","Partnership dissolution","Transition to marriage"))
maketable <- function(thedf,heading) {
  thedf %>% 
  select(PGI, Outcome, Beta = estimate, SE = std.error, P = p.value) %>% 
  mutate(Beta = as.character(round(Beta,3))) %>% 
  mutate(SE = as.character(round(SE,3))) %>% 
  mutate(P = as.character(round(P,3))) %>% 
  group_by(Outcome) %>% group_split %>% bind_cols() %>% 
  select(-2,-6,-7,-11,-12) %>% 
  setNames(nm=c("V1","V2","V3","V4","V5","V6","V7","V8","V9","V10")) %>% 
  add_row(V1="PGI",
          V2="Beta", V3="SE",V4="P",
          V5="Beta", V6="SE",V7="P",
          V8="Beta", V9="SE",V10="P",.before = TRUE) %>% 
  add_row(V1="", V2="Another childbirth", V3="",V4="",
        V5="Partnership dissolution",V6="",V7="",
        V8="Transition to marriage",V9="",V10="",.before = TRUE) %>% 
  knitr::kable(col.names = NULL, format="markdown") %>% paste(collapse="\n") %>% str_c(heading,"\n",.,"\n")
}

tableS2_1 <- maketable(plot1_main_df, "Numerical results for Figure 1")
tableS2_2 <- maketable(plot2_sex_df, "Numerical results for Figure 2")
tableS2_3 <- maketable(plot3_ses_df, "Numerical results for Figure 3")
tableS2_4 <- maketable(plot4_age_df, "Numerical results for Figure 4")
write_file("# Supplementary table S2\n\n", here("results/tableS2.md"), append = FALSE)
write_file(tableS2_1, here("results/tableS2.md"), append = TRUE)
write_file(tableS2_2, here("results/tableS2.md"), append = TRUE)
write_file(tableS2_3, here("results/tableS2.md"), append = TRUE)
write_file(tableS2_4, here("results/tableS2.md"), append = TRUE)


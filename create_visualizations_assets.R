###
### Creating visualizations, tables and other assets from results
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

complete_results <- all_results %>% 
  select(-PGI) %>% 
  mutate(bonsig = as.character(bonsig)) %>% 
  mutate(across(c(or,conf_or.high,conf_or.low), as.numeric)) %>% 
  filter(pgi %in% pgis) %>%
  left_join(pgi_info) %>%
  filter(str_detect(term, "child_pgi")) %>% 
  filter(pgi_type=="prsice")

### Write out plotted data to a shareable file
fwrite(complete_results, here("results/main_results.csv"))

### Preparatory definitions
cols_sig <- c("1"="black","0"="grey50")
cols_split_sig<- c("1"="black","0"="grey50")

### Annotation plot to add to plots
# Define bracket labels and positions, color
anno_color = "grey50"
group_df <- data.frame(
  label = c("Cognitive / behavioral", "Mental health", "Physical health", "Neurodevelopmental"),
  x_start = c(1.1, 4.9, 8.7, 13),
  x_end = c(3.8, 7.7, 12, 17),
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
  filter(model_def=="trio",pgi_type=="prsice",followup=="outcome")


### Main plot
plot1_main_df <- preferred_results  %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  filter(sample_pdv=="all_families") %>% 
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
  filter(sample_pdv=="all_families") %>% 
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
  filter(sample_pdv=="all_families") %>% 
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
  filter(sample_pdv=="all_families") %>% 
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


### Parental divorce plot
plotS4_pardiv_df <- preferred_results %>% filter(str_detect(term,"child_pgi")) %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  filter(sample_pdv!="all_families") %>% 
  mutate(Family = if_else(sample_pdv=="nopardiv","Intact","Divorced")) %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))


plotS4_pardiv <- plotS4_pardiv_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, linetype=Family, shape=Family, color=bonsig)) +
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
plotS4_pardiv
annotated_plotS4_pardiv <- annoplot(plotS4_pardiv)
ggsave(plot=annotated_plotS4_pardiv, filename=here("results/plotS4_pardiv.pdf"),dpi="print", width = 180,height = 180,units = "mm")
ggsave(plot=annotated_plotS4_pardiv, filename=here("results/plotS4_pardiv.png"),dpi="print", width = 180,height = 180,units = "mm")


### Birth order split plot
plotS1_BO_df <- preferred_results %>% filter(str_detect(term,"child_pgi")) %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb!="all_families") %>% 
  filter(sample_pdv=="all_families") %>% 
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
         design_sample_sex=sample_sex, design_sample_ses=sample_ses, design_sample_age=sample_age, design_sample_neb=sample_neb, design_sample_pdv = sample_pdv,
         design_FollowUp = followup, design_Outcome=outcome_type, PGIMethod = pgi_type) %>% 
  mutate(across(starts_with("design_"), as.factor)) %>% 
  arrange(estimate) %>% 
  mutate(spec_id = row_number())

# Which factors?
metamod_df <- select(multidf,estimate,starts_with("design_"))
metamod <- lm(data = metamod_df, formula=estimate ~ .)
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
                         design=="design_sample_pdv" ~ "PD split",
                         design=="design_ModelSpec" ~ "Model\nspec.",
                         design=="design_FollowUp" ~ "Follow-up\nlength",
                         design=="design_StatProc" ~ "OLS vs\nlogit",
                         TRUE ~ "Other")) %>% 
  mutate(collbl = case_when(lbl=="Sex split" & value=="all_families" ~ "No sex split",
                            lbl=="SES split" & value=="all_families" ~ "No SES split",
                            lbl=="Age split" & value=="all_families" ~ "No age split",
                            lbl=="BO split" & value=="all_families" ~ "No BO split",
                            lbl=="PD split" & value=="all_families" ~ "No divorce",
                            value=="high_SES" ~ "High SES",
                            value=="low_SES" ~ "Low SES",
                            value=="boys_only" ~ "Boys",
                            value=="girls_only" ~ "Girls",
                            value=="lowage" ~ "Low age",
                            value=="highage" ~ "High age",
                            value=="firstborns" ~ "Firstborn",
                            value=="secondplus" ~ "Not firstborn",
                            value=="nopardiv" ~ "Intact families",
                            value=="anypardiv" ~ "Parental divorce",
                            value=="trio" ~ "Trio (main)",
                            value=="mother" ~ "Maternal",
                            value=="father" ~ "Paternal",
                            value=="trio_controls" ~ "Trio & ctrls",
                            value=="PRSice" ~ "prsice",
                            value=="SBayes" ~ "sbayes",
                            value=="outcome" ~ "Max.",
                            value=="outcome5" ~ "5 years",
                            value=="outcome10" ~ "10 years",
                            TRUE~"Other"))


my_palette <- c(
  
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
  "Girls"        = "#5E2750",    # plum
  
  # Sex split (ranked) – Purple
  "No divorce"         = "#759Ac8",   # lavender
  "No PD split" = "#564D79",   # medium purple
  "Parental divorce"        = "#2E2750"    # plum
)

# 3.3 Coefficient plot
p1 <- ggplot(df2, aes(x = rank, y = estimate)) +
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), linewidth = 0.2) +
  geom_point(size=0.10,color="white") + 
  scale_x_continuous(limits = c(0,nrow(df2)), breaks = NULL, expand = c(0,0)) + 
  labs(y = "Estimate ± 95% CI", x = NULL) +
  theme_minimal()

# 3.4 Heatmap of design flags
p2df <- filter(df_long, !(design %in% c("design_PGI","design_Outcome"))) #%>% 
#mutate(lbl = factor(lbl, levels = c("Sex split","SES split", "Age split","BO split", "PD split", Model\nspec.","Follow-up\nlength","OLS vs\nlogit")))
table(p2df$lbl)
table(p2df$collbl)

p2 <- ggplot(p2df, aes(x = rank, y = lbl, fill = factor(collbl))) +
  geom_tile(color = NA, height = 1) +                   # thicker tiles
  scale_fill_manual(values = my_palette) +
  scale_x_continuous(limits = c(0, nrow(df2)), expand = c(0, 0)) +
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

# 3.5 Stack them
plotS2_multiverse <- p1 / p2 + plot_layout(heights = c(4,2))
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
  scale_y_continuous(trans = scales::pseudo_log_trans(base = 1.3)) + 
  facet_wrap(~Outcome, ncol=1, strip.position="right") +
  coord_cartesian(xlim = c(0.80,1.25)) + 
  ylab("") + xlab("Odds ratio") + 
  theme_minimal() + 
  theme(legend.position = "bottom", legend.title = element_blank(), 
        axis.text.y = element_text(size=8),
        axis.text.x = element_text(size=8),
        strip.text = element_text(size=8),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size=9)
  )
plotS3_effectsbyses
ggsave(plot=plotS3_effectsbyses,filename = here("results/plotS3_effectsbyses.pdf"), width=180, units="mm")
ggsave(plot=plotS3_effectsbyses,filename = here("results/plotS3_effectsbyses.png"), width=180, units="mm")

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


###
### Numerical results from SBayes scores for main plot
###
sbayes_df <- all_results  %>% 
  select(-PGI) %>% 
  mutate(bonsig = as.character(bonsig)) %>% 
  mutate(across(c(or,conf_or.high,conf_or.low), as.numeric)) %>% 
  filter(pgi %in% pgis) %>%
  left_join(pgi_info) %>%
  filter(str_detect(term, "child_pgi")) %>% 
  filter(pgi_type=="sbayes") %>% 
  filter(followup=="outcome") %>% 
  filter(model_def=="trio") %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  filter(sample_pdv=="all_families") %>% 
  mutate(PGI = factor(PGI, levels = names(pgis)))
tableSb <- maketable(sbayes_df, "Numeric results for Figure 1 with SBayes PGIs")
write_file("# Supplementary table Sb\n\n", here("results/tableSb.md"), append = FALSE)
write_file(tableSb, here("results/tableSb.md"), append = TRUE)


###
### Sample selection vs population table
###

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
### Comparison with full population
###

### See separate script representativity_tests.R


###
### Mother and Father PGI predictiveness
###
all_results %>% mutate(person = case_when(str_detect(term,"child_pgi") ~ "Child",
                                          str_detect(term,"mother_pgi") ~ "Mother", 
                                          str_detect(term,"father_pgi") ~ "Father", TRUE ~ "other")) %>% 
  filter(person!="other") %>% 
  select(person,bonsig, model_no) %>% 
  group_by(model_no) %>% 
  spread(person,bonsig) %>% 
  ungroup(model_no) %>% select(-model_no) %>% summary

### 
### Plot of mother and father predictiveness
###
plotS_parents_df <- all_results %>% 
  select(-PGI) %>% 
  mutate(bonsig = as.character(bonsig)) %>% 
  mutate(across(c(or,conf_or.high,conf_or.low), as.numeric)) %>% 
  filter(pgi %in% pgis) %>%
  left_join(pgi_info) %>%
  filter(str_detect(term, "father_pgi")|str_detect(term, "mother_pgi")) %>% 
  filter(model_def=="trio", pgi_type=="prsice", followup=="outcome") %>% 
  filter(sample_sex=="all_families") %>% 
  filter(sample_ses=="all_families") %>% 
  filter(sample_age=="all_families") %>% 
  filter(sample_neb=="all_families") %>% 
  filter(sample_pdv=="all_families") %>% 
  mutate(PGI = factor(PGI, levels = names(pgis))) %>% 
  mutate(parent = if_else(str_detect(term,"father"),"Father","Mother"))
plotS_parents <- plotS_parents_df %>% 
  ggplot(aes(x=PGI, y=or,ymin=conf_or.low, ymax=conf_or.high, color=bonsig, linetype=parent)) +
  geom_pointrange(size=0.25, position = position_dodge2(width = 0.3)) +
  scale_color_manual(values=cols_sig) +
  ylim(0.8,1.25) + 
  facet_wrap(~Outcome,ncol=1,strip.position="left")+
  geom_hline(yintercept = 1.0, linetype=2) +
  ylab("Odds ratio") + xlab("Polygenic index") +
  guides(color="none")+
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
plotS_parents
annotated_plotS_parents <- annoplot(plotS_parents)
ggsave(plot=annotated_plotS_parents, filename=here("results/plotS_parents.pdf"),dpi="print", width = 180,height = 165,units = "mm")
ggsave(plot=annotated_plotS_parents, filename=here("results/plotS_parents.png"),dpi="print", width = 180,height = 165,units = "mm")

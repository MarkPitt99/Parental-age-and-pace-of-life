
#####Script for creating a forest plot of standardised mean differences for every trait

#Libraries
library(ggplot2) 
library(dplyr) 
library(tidyverse)
library(tidyr)
library(brms) 
library(tidybayes)
library(lme4) 
library(bayesplot)
library(tidybayes)
library(projpred)


#----------Loading necessary SMD estimates----------------------
egglength_d0_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/egglength_SMD_d0_SMD")
egglength_d5_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/egglength_SMD_d5_SMD")
hatching_SMD <-readRDS("scripts/model_outputs/Offspring Trait Models/hatching_SMD")
fecundity_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/fecundity_SMD")
dev_time_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/dev_time_SMD")
growth_rate_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/growth_rate_SMD.rda")
juvsurv_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/juvsurv_SMD")
early_life_surv_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/early_life_surv_SMD")
Total_lifespan_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/Total_lifespan_SMD")
mass_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/mass_SMD")
adult_lifespan_SMD<-readRDS("scripts/model_outputs/Offspring Trait Models/adult_lifespan_SMD")



#--------Combining all traits into one---------------------------
all_SMD <- bind_rows(
  egglength_d0_SMD    %>%mutate(Trait = "Egg length: d0"),
  egglength_d5_SMD %>%mutate(Trait = "Egg length: d5"),
  early_life_surv_SMD %>% mutate(Trait = "Early life survival"),
  juvsurv_SMD         %>% mutate(Trait = "Juvenile survival"),
  Total_lifespan_SMD  %>% mutate(Trait = "Total lifespan"),
  dev_time_SMD        %>% mutate(Trait = "Development time"),
 growth_rate_SMD%>%mutate(Trait = "Growth rate"),
   mass_SMD            %>% mutate(Trait = "Adult mass"),
  fecundity_SMD       %>% mutate(Trait = "Fecundity"),
  hatching_SMD        %>% mutate(Trait = "Hatching success"),
  adult_lifespan_SMD  %>% mutate(Trait = "Adult lifespan")
)%>%
  mutate(
    Trait = factor(
      Trait,
      levels = c(
        "Egg length: d0",
        "Egg length: d5", 
        "Early life survival",
        "Juvenile survival",
        "Total lifespan",
        "Development time",
        "Adult mass",
        "Growth rate",
        "Fecundity",
        "Hatching success",
        "Adult lifespan"
      )
    )
  )


#Creating a ggplot with estimates

forestplot<-ggplot(data = all_SMD,
       aes(x = SMD, 
           y = Trait,
           colour = Trait)) +
  coord_flip()+
  # --- Shaded background for positive/negative SMD ---
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, 
           fill = "#FBBABA", alpha = 0.3) +   # light red for decrease
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf, 
           fill = "#BFFFC1", alpha = 0.3) +   # light green for increase
    geom_linerange(data = all_SMD,
                 aes(x=SMD,
                     xmin = SMD_lower,
                     xmax = SMD_upper,
                     colour=Trait),
                 linewidth = 4)+
  geom_point(data = all_SMD,
             aes(x = SMD,
                 y = Trait,
                 fill=Trait),
             shape=21, 
             stroke=1.8,
             size= 25,
             alpha=1,
             colour="white",
             show.legend = FALSE)+
  geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 1)+
  theme_minimal() + 
  theme(axis.title=element_text(size=50),
        axis.text.y =element_text(size=50),
        axis.text.x = element_text(size = 35, angle = 30, vjust = 0.60, hjust =0.5))+
  scale_color_manual(name = "Trait", values = c(  "#a1CACA",
                                                  "#ED8A8A",
                                                  "#E89BD0", 
                                                  "#D4712E",
                                                  "#4F4F4F", 
                                                  "#5FA3B3",
                                                  "#4F6D7A", 
                                                  "#2AB59A",
                                                  "#A8D5BA", 
                                                  "#3B7A57", 
                                                  "#F96161"))+
  scale_fill_manual(name = "Trait", values = c(  "#a1CACA",
                                                 "#ED8A8A",
                                                 "#E89BD0", 
                                                 "#D4712E",
                                                 "#4F4F4F", 
                                                 "#5FA3B3",
                                                 "#4F6D7A", 
                                                 "#2AB59A",
                                                 "#A8D5BA", 
                                                 "#3B7A57", 
                                                 "#F96161"))+
  scale_y_discrete(labels = c (
    "Egg length: d0\nn = 2285/77",
    "Egg length: d5\nn = 1931/77", 
    "Early life survival\nn = 1317/78",
    "Juvenile survival\nn = 987/78",
    "Total lifespan\nn = 987/78",
    "Development time\nn = 939/78",
    "Adult mass\nn = 937/78",
    "Growth rate\nn = 937/78",
    "Fecundity\nn = 83/45",
    "Hatching success\nn = 82/45",
    "Adult lifespan\nn = 938/77"))+
  theme(legend.position = "none") +
  labs(x = "Standardised mean difference (SMD)", y = "Life-history Trait")



 # to save plot
ggsave(filename = "./bayesian_plots/offspring trait plots/forest_plot.png",
       plot = forestplot, 
       bg="transparent",
       device = "png", 
       width = 900, 
       height = 385, 
       units = "mm")
 

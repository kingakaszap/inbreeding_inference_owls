# inbreeding analysis, May, clean

# libs and data ----
library(tidyverse)
library(lme4)
library(lmerTest)
library(sjPlot)
library(ggh4x)
library(MuMIn)
library(ggeffects)
library(readxl)

# owl info 

families_df <- read.csv("master_project/data/ANY_new_vcf_parents_and_sequenced_children_long_df.csv") # new vcf all families
# new vcf, all families where both parents and min 1 chick sequenced
# remove sass families
families_df <-families_df %>% filter (FamilyID != "889303_871636",
FamilyID != "M022904_M032181", FamilyID != "M027970_M027966") # the last one 2 chicks seemed normal, maybe try keeping just them


bird<- read.csv( "master_project/data/owl_data/BarnOwls_Legacy_20260323171334_Bird.csv")

bird$HatchDate <- dmy_hms(bird$HatchDate)   
bird$HatchDate <- as.Date(bird$HatchDate) # strip time
bird$DeathDate <- dmy_hms(bird$DeathDate)
bird$DeathDate <- as.Date(bird$DeathDate)
bird$PredictedDeathDate <- dmy_hms(bird$PredictedDeathDate)  
bird$PredictedDeathDate <- as.Date(bird$PredictedDeathDate)           
bird$LastObservedAlive  <- dmy_hms(bird$LastObservedAlive)
bird$LastObservedAlive <- as.Date(bird$LastObservedAlive)
bird$LatestBirdObservationDate  <- dmy_hms(bird$LatestBirdObservationDate)
bird$LatestBirdObservationDate  <- as.Date(bird$LatestBirdObservationDate)
bird$EarliestBirdObservationDate  <- dmy_hms(bird$EarliestBirdObservationDate)
bird$EarliestBirdObservationDate <- as.Date(bird$EarliestBirdObservationDate)

# add value for days recorded (dif levels of confidence)
bird <- bird %>% mutate(daysrecorded = case_when(!is.na(DeathDate)~ as.numeric(DeathDate-HatchDate),
    is.na(DeathDate) & !is.na(PredictedDeathDate)~ as.numeric(PredictedDeathDate-HatchDate),
    is.na(DeathDate) & is.na(PredictedDeathDate) & !is.na(LastObservedAlive)~ as.numeric(LastObservedAlive-HatchDate)))

# add info from kinship matrix
kinship_m <- readRDS("master_project/data/grm/Kinship_mat_AllSwiss.RDS")
diag_vals <- diag(kinship_m)
summary(diag_vals)
hist(diag_vals, breaks = 50) # centered around 0


# inbreeding values
inbreeding_per_individual <- data.frame(RingId = rownames(kinship_m),F = diag(kinship_m))
kin_rel <- kinship_m[upper.tri(kinship_m)]
summary(kin_rel) # fab so i need to add this i think
# View(inbreeding_per_individual)

# add parents relatedness
families_df$rel_parents <- mapply(function(mum, dad) kinship_m[as.character(mum), as.character(dad)],families_df$MumId,families_df$DadId)

# function to access inbreeding value based on ringid
F_lookup <- setNames(inbreeding_per_individual$F,inbreeding_per_individual$RingId)



# long df with last available stage -----
# make long df directly from original families_df
long_families_df <- families_df %>%
  pivot_longer(cols = starts_with("child_"),
    names_to = NULL,values_to = "RingId") %>%
  filter(!is.na(RingId))

# add individual inbreeding coefficient
long_families_df <- long_families_df %>% mutate(individual_F = F_lookup[as.character(RingId)])

# add clutch mean F
long_families_df <- long_families_df %>%
  group_by(FamilyID) %>%
  mutate(clutch_mean_F = mean(individual_F, na.rm = TRUE)) %>%
  ungroup()

# add daysrecorded from bird df
long_families_df <- long_families_df %>%
  left_join(bird %>%
      select(RingId, daysrecorded),by = "RingId")

# create last observed stage
long_families_df <- long_families_df %>%
  mutate(last_stage_observed = case_when(
      is.na(daysrecorded) ~ NA_character_,
      daysrecorded < 50 ~ "sequencing",
      daysrecorded < 365 ~ "50days",
      daysrecorded >= 365 ~ "1year"))

# add deviation
long_families_df <- long_families_df %>%
  mutate(deviation = individual_F - rel_parents,
    last_stage_observed = factor(last_stage_observed, levels = c("sequencing", "50days", "1year")))


# do mixed effects model using this df----
model_stages <- lmer( deviation ~ rel_parents * last_stage_observed + (1|FamilyID),
  data = long_families_df)

summary(model_stages)
confint(model_stages)

r.squaredGLMM(model_stages)


tab_model(model_stages,
          show.re.var = TRUE,digits = 3,
          pred.labels = c("Intercept for stage: sequencing", "Slope for stage: sequencing",
                          "Interecpt for stage: 50 days", "Interecpt for stage: 1 year", 
                          "Slope difference at 50 days",
                          "Slope difference for 1 year"),
          dv.labels = "Deviation from expected inbreeding")

preds <- ggpredict(model_stages,terms = c("rel_parents [all]", "last_stage_observed"))

as.data.frame(preds) %>%
  mutate(group = factor(group,levels = c("sequencing", "50days", "1year"),
                        labels = c("sequencing", "50 days", "1 year"))) %>%
  ggplot(aes(x = x, y = predicted,
             colour = group, fill = group)) +
  geom_ribbon(aes(ymin = conf.low,
                  ymax = conf.high),alpha = 0.3,colour = NA) +
  geom_line(lwd = 0.8) +
  geom_point(
    data = long_families_df %>%mutate(last_stage_observed = factor(last_stage_observed,
                            levels = c("sequencing", "50days", "1year"),
                            labels = c("sequencing", "50 days", "1 year"))),
    aes(x = rel_parents, y = deviation, colour = last_stage_observed),
    alpha = 0.7,size = 1.5,inherit.aes = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed",colour = "black",lwd = 0.7) +
  scale_colour_manual(values = c("sequencing" = "black","50 days" = "#00688B","1 year" = "#CD6600" )) +
  scale_fill_manual(values = c("sequencing" = "black","50 days" = "#00688B","1 year" = "#CD6600")) +
  labs(x = "\nExpected inbreeding (parents)",y = "Deviation from expected inbreeding\n",
  colour = "last_stage_observed",fill = "last_stage_observed") +
  theme_bw() +
  theme(axis.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12))
ggsave("master_project/plots/deviation_together_predictions.png", dpi = 300, width = 8, height = 6)


# separate models for each stage, with chicks present at that stage ----
inbreeding_df <- families_df
chick_columns <- grep("child_", names(inbreeding_df))
inbreeding_df[chick_columns] <- lapply(inbreeding_df[chick_columns], function(x) F_lookup[as.character(x)])
inbreeding_df$clutch_mean_F <- rowMeans(inbreeding_df[chick_columns], na.rm = TRUE)

# for every chick who survived to sequencing ----
(plot_exp_vs_real <- ggplot(inbreeding_df, aes(x = rel_parents, y = clutch_mean_F)) +
   geom_point(colour = "#757575") +
   scale_x_continuous(limits=c(-0.05, 0.27))+
   scale_y_continuous(limits = c(-0.08, 0.33))+
   geom_smooth(method = "lm", se= FALSE, colour = "#757575", lwd = 0.7, alpha = 0.2) +
   geom_abline(slope = 1, intercept = 0, linetype = "dashed", lwd = 0.7, colour = "black") +
   labs(x = "expected (parents)", y = "mean chick inbreeding") +
   theme_bw()+
   theme(axis.text = element_text(size = 12),
         axis.title = element_text(size = 12)))

nrow(inbreeding_df) # 511
length(unique(inbreeding_df$FamilyID)) # fab its the same


ggsave("master_project/plots/expected_vs_real_clutch_inbreeding.png",plot_exp_vs_real, 
       dpi =600, width = 8, height = 6)

# deviation and test  ----
model <- lm(clutch_mean_F ~ rel_parents, inbreeding_df) # unideal actually 
summary(model)
# plot(model)
confint(model)

# test if slope significantly dif from 1
test.slope <- 1

wald.statistic <- (0.939486    - test.slope)/0.017074  
wald.statistic

2*pnorm(-abs(wald.statistic))

# test on deviation 
inbreeding_df$deviation <- inbreeding_df$clutch_mean_F - inbreeding_df$rel_parents
model_dev <- lm(deviation ~ rel_parents, inbreeding_df)
summary(model_dev)
plot(model_dev)
confint(model_dev)
# intercept negative: overall deficit
# negative slope: stronger deficit at higher expected inbreeding ! 

# a plot to visualise what i am testing
(deviation_plot <- ggplot(inbreeding_df, aes(x= rel_parents, y = deviation))+
    geom_point(colour = "#757575")+
    geom_abline(slope = 0, intercept = 0, linetype = "dashed")+
    scale_y_continuous(limits=c(-0.1, 0.08))+
    scale_x_continuous(limits = c(-0.05, 0.26))+
    geom_smooth(method = "lm", se = FALSE, colour = "#757575", lwd = 0.7)+
    xlab ("\nF expected (parents)")+
    ylab("Difference (Mean chick F - Expected) \n ")+
    theme_bw()+
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14)))
ggsave("master_project/plots/deviation_plot_stage1.png", dpi = 300, width = 8, height = 6)

# do curvature ??? figure out later if needed

# PAIRED sample t test to test if the dif tends to be -
inbreeding_df$diff <- inbreeding_df$clutch_mean_F - inbreeding_df$rel_parents
hist(inbreeding_df$diff)

t.test(inbreeding_df$clutch_mean_F, inbreeding_df$rel_parents, paired = TRUE, alternative = "less")
# this is saying they are below but should CI be this wide


# for every chick recorded at 50 days----

fiftydays_df<- families_df
survivedfiftydays<- bird$RingId[bird$daysrecorded >= 50]
length(survivedfiftydays)

# all children cols
chick_columns <- grep("^child_", names(fiftydays_df), value = TRUE)

# keep only children surviving to 50 days
fiftydays_df[chick_columns] <- lapply(fiftydays_df[chick_columns], function(col) 
{ifelse(col %in% survivedfiftydays, col, NA)})

# remove parents without children
fiftydays_df <- fiftydays_df[rowSums(!is.na(fiftydays_df[chick_columns])) > 0, ]
nrow(fiftydays_df) # 472

# replace children by their inbreeding values
fiftydays_df[chick_columns] <- lapply(fiftydays_df[chick_columns], function(x) F_lookup[as.character(x)])
fiftydays_df$clutch_mean_F <- rowMeans(fiftydays_df[chick_columns], na.rm = TRUE)

# plot
(plot_exp_vs_real_fiftydays <- ggplot(fiftydays_df, aes(x = rel_parents, y = clutch_mean_F)) +
    geom_point(colour="#00688B") +
    scale_x_continuous(limits=c(-0.05, 0.27))+
    scale_y_continuous(limits = c(-0.08, 0.33))+
    geom_smooth(method = "lm", se= FALSE, colour = "#00688B", lwd = 0.7, alpha = 0.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", lwd = 0.7, colour = "black") +
    labs(x = "expected (parents)", y = "mean chick inbreeding") +
    theme_bw()+
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 12)))
ggsave("master_project/plots/50days_expected_vs_real_clutch_inbreeding.png",plot_exp_vs_real_fiftydays,
       dpi =300, height = 6, width = 8)
# deviation and tests ----

model <- lm(clutch_mean_F ~ rel_parents, fiftydays_df)
summary(model) # pretty much the same
plot(model)
confint(model)

test.slope <- 1

wald.statistic <- (0.9635128      - test.slope)/0.0168272    
wald.statistic

2*pnorm(-abs(wald.statistic)) # 0.03 

# test on deviation 
fiftydays_df$deviation <- fiftydays_df$clutch_mean_F - fiftydays_df$rel_parents
model_dev_fiftydays <- lm(deviation ~ rel_parents, fiftydays_df)
summary(model_dev_fiftydays)
# intercept negative: overall deficit
# negative slope: stronger deficit at higher expected inbreeding !
# but less negative than was at sequencing

# paired t test to test if the dif tends to be -
fiftydays_df$diff <- fiftydays_df$clutch_mean_F - fiftydays_df$rel_parents
# hist(fiftydays_df$diff)
t.test(fiftydays_df$clutch_mean_F,fiftydays_df$rel_parents,
       paired =TRUE, alternative = "less") # like before

# a plot to visualise what i am testing
(deviation_plot_50days <- ggplot(fiftydays_df, aes(x= rel_parents, y = deviation))+
    geom_point(colour = "#00688B")+
    geom_abline(slope = 0, intercept = 0, linetype = "dashed")+
    geom_smooth(method = "lm", se = FALSE, colour = "#00688B", lwd = 0.7)+
    scale_y_continuous(limits=c(-0.1, 0.08))+
    scale_x_continuous(limits = c(-0.05, 0.26))+
    xlab ("\nF expected (parents)")+
    ylab("Difference (Mean chick F - Expected) \n ")+
    theme_bw()+
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14)))
ggsave("master_project/plots/deviation_plot_50days.png", dpi = 300, width = 8, height = 6)

# all chicks recorded for 1 year ----

oneyear_df<- families_df
survivedoneyear<- bird$RingId[bird$daysrecorded >= 365]
length(survivedoneyear)

# all children cols
chick_columns <- grep("^child_", names(oneyear_df), value = TRUE)

# keep only children surviving to 1y
oneyear_df[chick_columns] <- lapply(oneyear_df[chick_columns], function(col) 
{ifelse(col %in% survivedoneyear, col, NA)})

# remove parents without children
oneyear_df <- oneyear_df[rowSums(!is.na(oneyear_df[chick_columns])) > 0, ]
nrow(oneyear_df)

# replace children by their inbreeding values
oneyear_df[chick_columns] <- lapply(oneyear_df[chick_columns], function(x) F_lookup[as.character(x)])
oneyear_df$clutch_mean_F <- rowMeans(oneyear_df[chick_columns], na.rm = TRUE)



(plot_exp_vs_real_oneyear <- ggplot(oneyear_df, aes(x = rel_parents, y = clutch_mean_F)) +
    geom_point(colour = "#CD6600") +
    scale_x_continuous(limits=c(-0.05, 0.27))+
    scale_y_continuous(limits = c(-0.08, 0.33))+
    geom_smooth(method = "lm", se= FALSE, colour = "#CD6600", lwd = 0.7, alpha = 0.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", lwd = 0.7, colour = "black") +
    labs(x = "expected (parents)", y = "mean chick inbreeding") +
    theme_bw()+
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 12)))

ggsave("master_project/plots/1year_expected_vs_real_clutch_inbreeding.png",plot_exp_vs_real_oneyear, dpi =300, width = 8, height = 6)


# deviation and tests ----
model <- lm(clutch_mean_F ~ rel_parents, oneyear_df) 
summary(model) # fabbb slope went below 1 now
plot(model)
confint(model)

test.slope <- 1

wald.statistic <- (0.827067- test.slope)/0.046782      
wald.statistic

2*pnorm(-abs(wald.statistic)) # basically zero 

# test on deviation 
oneyear_df$deviation <- oneyear_df$clutch_mean_F - oneyear_df$rel_parents
model_dev_oneyear <- lm(deviation ~ rel_parents, oneyear_df)
summary(model_dev_oneyear)
# intercept negative: overall deficit
# negative slope: stronger deficit at higher expected inbreeding ! 
# but again less negative than at stage 0

# a plot to visualise what i am testing
(deviation_plot_1year <- ggplot(oneyear_df, aes(x= rel_parents, y = deviation))+
    geom_point(colour = "#CD6600")+
    geom_abline(slope = 0, intercept = 0, linetype = "dashed")+
    geom_smooth(method = "lm", se = FALSE,  colour = "#CD6600", lwd = 0.7)+
    scale_y_continuous(limits=c(-0.1, 0.08))+
    scale_x_continuous(limits = c(-0.05, 0.26))+
    xlab ("\nF expected (parents)")+
    ylab("Difference (Mean chick F - Expected) \n ")+
    theme_bw()+
    theme(axis.text = element_text(size = 14),
          axis.title = element_text(size = 14)))
ggsave("master_project/plots/deviation_plot_1year.png", dpi = 300, width = 8, height = 6)

#  t test to test if the dif tends to be -
oneyear_df$diff <- oneyear_df$clutch_mean_F - oneyear_df$rel_parents
# hist(oneyear_df$diff)
t.test(oneyear_df$clutch_mean_F,oneyear_df$rel_parents,
       paired =TRUE, alternative = "less") # like before


# one plot -----
# survived to 50 days?

families_with_logical <- families_df

for(col in chick_columns){families_with_logical[[paste0(col, "_50days")]] <- families_with_logical[[col]] %in% survivedfiftydays}

# survived to 1 year?
for(col in chick_columns){families_with_logical[[paste0(col, "_1year")]] <- families_with_logical[[col]] %in% survivedoneyear}

# helper function to get inbreeding values if survived

mean_F_stage <- function(chick_columns, survival_cols, F_lookup){
  vals <- mapply(function(child, survived){
    ifelse(survived, F_lookup[as.character(child)], NA)}, chick_columns, survival_cols)
  rowMeans(vals, na.rm = TRUE)}


inbreeding_df$clutch_mean_F_50days <- mean_F_stage(
  chick_columns = families_with_logical[chick_columns],
  survival_cols = families_with_logical[paste0(chick_columns, "_50days")],
  F_lookup = F_lookup)

inbreeding_df$clutch_mean_F_1year <- mean_F_stage(
  chick_columns = families_with_logical[chick_columns],
  survival_cols = families_with_logical[paste0(chick_columns, "_1year")],
  F_lookup = F_lookup)


plot_df <- inbreeding_df %>%
  select(rel_parents, FamilyID, clutch_mean_F, clutch_mean_F_50days, clutch_mean_F_1year) %>%
  pivot_longer(cols = starts_with("clutch_mean_F"),
               names_to = "stage",
               values_to = "clutch_mean_F") %>%
  mutate(stage = factor(stage,
                        levels = c("clutch_mean_F", "clutch_mean_F_50days", "clutch_mean_F_1year"),
                        labels = c("Sequencing","50 days","1 year")))
plot_df <- plot_df[!is.na(plot_df$clutch_mean_F), ]
(plot <- ggplot(plot_df,aes(x = rel_parents,y = clutch_mean_F, colour = stage)) +
    # line to connect families
    geom_line(aes(group = FamilyID),colour = "darkgrey",alpha = 1) +
    geom_point(size = 2, alpha = 0.9) +
    # regression lines for each group
    geom_smooth(method = "lm",se = FALSE,lwd = 0.7 ) +
    # 1:1 line
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", lwd = 0.7, colour = "black") +
    scale_colour_manual(values = c("Sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600"),
                        labels = c("sequencing", "50 days", "1 year"))+    theme_bw() +
    theme(axis.text = element_text (size = 14),
          axis.title.x = element_text (size = 18),
          axis.title.y = element_text(size = 14),
          legend.title = element_text (size = 14),
          legend.text = element_text(size = 14))+
    labs(x = expression("\n"~F[expected]),
         y = "Mean offspring inbreeding\n", 
         colour = "Life stage"))
ggsave("master_project/plots/all_inbreeding.png", plot, dpi = 600, width = 10, height = 6)



# and a panel !! for thesis ----
# save predictions plot to object first
p_predictions <- as.data.frame(preds) %>%
  mutate(group = factor(group, levels = c("sequencing", "50days", "1year"),
                        labels = c("sequencing", "50 days", "1 year"))) %>%
  ggplot(aes(x = x, y = predicted, colour = group)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), 
              alpha = 0.3, colour = NA, show.legend = FALSE) +
  geom_line(lwd = 0.8) +
  geom_point(
    data = long_families_df %>% 
      filter(!is.na(last_stage_observed)) %>%
      mutate(last_stage_observed = factor(last_stage_observed,
                                          levels = c("sequencing", "50days", "1year"),
                                          labels = c("sequencing", "50 days", "1 year"))),
    aes(x = rel_parents, y = deviation, colour = last_stage_observed),
    alpha = 0.7, size = 1.5, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", lwd = 0.7) +
  scale_colour_manual(values = c("sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600")) +
  scale_fill_manual(values = c("sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600")) +
  labs(x = expression("\n"~F[expected]),
       y = expression("Individual deviation from "~F[expected]~"\n"),
       colour = "Life stage")+
  theme_bw() +
  theme(axis.text = element_text(size = 14), axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size =14),
        legend.title = element_text(size = 14), legend.text = element_text(size = 14))


# panel
p_all_inbreeding <- plot + theme(legend.position = "none")
library(patchwork)

panel_ibdep <- wrap_plots(p_all_inbreeding, p_predictions) +
  plot_layout(widths = c(1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 13, face = "bold"))

panel_ibdep[[1]] <- panel_ibdep[[1]] + theme(plot.margin = unit(c(5, 20, 5, 5), "mm"))
panel_ibdep
ggsave("master_project/plots/inbreeding_panel.png", panel_ibdep, dpi = 300, width = 13, height = 6)

# per-families deviation plots ----
# build wide df with per-chick columns + clutch means 

chick_columns <- grep("^child_\\d+$", names(families_df), value = TRUE)

wide_df_family_wise <- families_df %>%
  select(FamilyID, MumId, DadId, rel_parents, all_of(chick_columns)) %>%
  pivot_longer(cols = all_of(chick_columns),
    names_to = "chick_num",
    values_to = "ChickID") %>%
  mutate(chick_num = as.integer(str_extract(chick_num, "\\d+")),
    ChickID = as.character(ChickID),
    # if ChickID is NA, everything else should be NA too
    chick_F         = if_else(is.na(ChickID), NA_real_,    F_lookup[ChickID]),
    survived_50days = if_else(is.na(ChickID), NA,          ChickID %in% survivedfiftydays),
    survived_1year  = if_else(is.na(ChickID), NA,          ChickID %in% survivedoneyear)) %>%
  # clutch means before pivoting wide (easier in long form)
  group_by(FamilyID) %>%
  mutate(
    clutch_mean_F_sequencing = mean(chick_F, na.rm = TRUE),
    clutch_mean_F_50days     = mean(chick_F[survived_50days %in% TRUE], na.rm = TRUE),
    clutch_mean_F_1year      = mean(chick_F[survived_1year  %in% TRUE], na.rm = TRUE)) %>%
  ungroup() %>%
  pivot_wider(id_cols = c(FamilyID, MumId, DadId, rel_parents,
                          clutch_mean_F_sequencing, clutch_mean_F_50days, clutch_mean_F_1year),
              names_from  = chick_num,
              values_from = c(ChickID, chick_F, survived_50days, survived_1year),
              names_glue  = "child_{chick_num}_{.value}" ) %>%
  rename(expected_inbreeding = rel_parents)

# reorder: FamilyID, MumId, DadId, expected, clutch means, then child blocks
chick_nums <- sort(unique(as.integer(
  str_extract(grep("^child_.*_ChickID$", names(wide_df_family_wise), value = TRUE), "\\d+"))))

ordered_chick_cols <- unlist(lapply(chick_nums, function(n)
  grep(paste0("^child_", n, "_"), names(wide_df_family_wise), value = TRUE)))

wide_df_family_wise <- wide_df_family_wise %>%
  select(FamilyID, MumId, DadId, expected_inbreeding,
         clutch_mean_F_sequencing, clutch_mean_F_50days, clutch_mean_F_1year,
         all_of(ordered_chick_cols))

# clean up col names
wide_df_family_wise_family_wise <- wide_df_family_wise %>%
  rename_with(~ str_replace(., "_ChickID", "_ID"), starts_with("child_")) %>%
  rename_with(~ str_replace(., "_chick_F", "_F"), starts_with("child_"))

write.csv(wide_df_family_wise, "master_project/data/wide_chick_inbreeding_df.csv", row.names = FALSE)

# plots
# filter families with expected > 0.10
high_inbreeding_families <- wide_df_family_wise %>%
  filter(as.numeric(expected_inbreeding) > 0.10)

chick_long <- high_inbreeding_families %>%
  select(FamilyID, expected_inbreeding, starts_with("child_")) %>%
  pivot_longer(
    cols = starts_with("child_"),
    names_to = c("chick_num", ".value"),
    names_pattern = "child_(\\d+)_(.*)") %>%
  filter(!is.na(chick_F)) %>%
  mutate(expected_inbreeding = as.numeric(expected_inbreeding),
    F = as.numeric(chick_F),   # <-- this was important for some reason
    survived_50days = as.logical(survived_50days),
    survived_1year  = as.logical(survived_1year),
    last_stage = case_when(
      survived_1year                    ~ "1 year",
      survived_50days & !survived_1year ~ "50 days",
      TRUE                              ~ "Sequencing"),
    last_stage = factor(last_stage, levels = c("Sequencing", "50 days", "1 year")))

# separate df for the vline so it draws once per family not once per chick
family_expected <- chick_long %>%
  distinct(FamilyID, expected_inbreeding)

(plot_families <- ggplot(chick_long, aes(x = F, y = 0)) +
    geom_vline(data = family_expected,
               aes(xintercept = expected_inbreeding),
               colour = "grey60", linetype = "dashed") +
    geom_point(aes(shape = last_stage, colour = last_stage),
               size = 3, alpha = 0.9) +
    # geom_jitter(aes(shape = last_stage, colour = last_stage),
    #             height = 0.002, width = 0, size = 3, alpha = 0.9) +
    scale_shape_manual(values = c("Sequencing" = 16, "50 days" = 17, "1 year" = 15)) +
    scale_colour_manual(values = c("Sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600")) +
    facet_wrap2(~ FamilyID, scales = "fixed", axes = "all", remove_labels = "none")+
    labs(x = expression("\n"~F[expected]),
         y = NULL,
         shape = "Last recorded at",
         colour = "Last recorded at") +
    theme_bw() +
    theme(axis.text.y   = element_blank(),
          axis.ticks.y  = element_blank(),
          axis.line.y   = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          axis.text.x   = element_text(size = 10),
          axis.title.x  = element_text(size = 12),
          legend.title  = element_text(size = 11),
          legend.text   = element_text(size = 11),
          strip.text    = element_text(size = 9)))
plot_families

ggsave("master_project/plots/high_inbreeding_families_chick_F_newest.png",
       plot_families, dpi = 600, width = 7, height = 5)

# and 1 random / low IB families
# families with expected < 0.1 and more than 5 sequenced chicks
set.seed(1)

low_inbreeding_families <- wide_df_family_wise %>%
  filter(as.numeric(expected_inbreeding) < 0.1) %>%
  mutate(n_chicks = rowSums(!is.na(across(starts_with("child_"))))) %>%
  filter(n_chicks > 5) %>%
  slice_sample(n = 12)

chick_long_low <- low_inbreeding_families %>%
  select(FamilyID, expected_inbreeding, starts_with("child_")) %>%
  pivot_longer(
    cols = starts_with("child_"),
    names_to = c("chick_num", ".value"),
    names_pattern = "child_(\\d+)_(.*)") %>%
  filter(!is.na(chick_F)) %>%
  mutate(expected_inbreeding = as.numeric(expected_inbreeding),
    F = as.numeric(chick_F),   # IMPORTANT 
    survived_50days = as.logical(survived_50days),
    survived_1year  = as.logical(survived_1year),
    
    last_stage = case_when(survived_1year                    ~ "1 year",
      survived_50days & !survived_1year ~ "50 days",
      TRUE                              ~ "Sequencing"),
    last_stage = factor(last_stage, levels = c("Sequencing", "50 days", "1 year")))

family_expected_low <- chick_long_low %>%
  distinct(FamilyID, expected_inbreeding)

(plot_families_low <- ggplot(chick_long_low, aes(x = F, y = 0)) +
    geom_vline(data = family_expected_low,
               aes(xintercept = expected_inbreeding),
               colour = "grey60", linetype = "dashed") +
    geom_point(aes(shape = last_stage, colour = last_stage),
               size = 3, alpha = 0.9) +
    scale_shape_manual(values = c("Sequencing" = 16, "50 days" = 17, "1 year" = 15)) +
    scale_colour_manual(values = c("Sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600")) +
    facet_wrap2(~ FamilyID, scales = "fixed", axes = "all", remove_labels = "none")+
    labs(x = expression("\n"~F[expected]),
         y = NULL,
         shape = "Last recorded at",
         colour = "Last recorded at") +
    theme_bw() +
    theme(axis.text.y        = element_blank(),
          axis.ticks.y       = element_blank(),
          axis.line.y        = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          axis.text.x        = element_text(size = 10),
          axis.title.x       = element_text(size = 12),
          legend.title       = element_text(size = 11),
          legend.text        = element_text(size = 11),
          strip.text         = element_text(size = 9)))

ggsave("master_project/plots/v2_low_inbreeding_families_chick_F_newest.png",
       plot_families_low, dpi = 600, width = 7, height = 5)

# add inferred ----
# inferred families: i.e. families where at least 1 parent was inferred.
inferred_families_df <- read.csv("master_project/data/families_one_inferred_parent_and_sequenced_children.csv")

# checks
# double check that no overlap with sequenced dataset 
original_families_df <- read.csv("master_project/data/ANY_new_vcf_parents_and_sequenced_children_long_df.csv") # new vcf all families
intersect(inferred_families_df$FamilyID, original_families_df$FamilyID) # none - good.

# sex of inferred
inferred_with_sex <- read_xlsx("master_project/data/inferred_with_sex.xlsx")
inferred_with_sex <- inferred_with_sex %>%
  distinct(RingId, .keep_all = TRUE)

# kinship matrix with inferred 
kinship_m_inferred <- readRDS("master_project/data/grm/0511_kinship_mat_with_inferred_parents.RDS")
kinship_m_original <- readRDS("master_project/data/grm/Kinship_mat_AllSwiss.RDS")

ids_new <- rownames(kinship_m_inferred)
ids_orig <- rownames(kinship_m_original)
# find common IDs and subset both matrices
common_ids <- intersect(ids_new, ids_orig)
length(common_ids)

kinship_common <- kinship_m_inferred[common_ids, common_ids]
kinship_orig_common <- kinship_m_original[common_ids, common_ids]

#correlate — extract upper triangle to avoid duplicates
upper_new <- kinship_common[upper.tri(kinship_common, diag = TRUE)]
upper_orig <- kinship_orig_common[upper.tri(kinship_orig_common, diag = TRUE)]

cor(upper_new, upper_orig) # v high correlation so original ID-s are good

diag_vals <- diag(kinship_m_inferred)
summary(diag_vals)
hist(diag_vals, breaks = 50) # centered around 0, just some extremely high vals

# add parents relatedness
inferred_families_df$rel_parents <- mapply(function(mum, dad) kinship_m_inferred[as.character(mum), as.character(dad)],inferred_families_df$MumId,inferred_families_df$DadId)

# and do the f lookup 
# later maybe have to change so that the original values taken fully from original matrix
# and inferred from inferred matrix
# inbreeding values
inbreeding_per_individual_inferred <- data.frame(RingId = rownames(kinship_m_inferred),F = diag(kinship_m_inferred))
kin_rel_inferred <- kinship_m_inferred[upper.tri(kinship_m_inferred)]
summary(kin_rel_inferred) 

# add parents relatedness
families_df$rel_parents <- mapply(function(mum, dad) kinship_m[as.character(mum), as.character(dad)],families_df$MumId,families_df$DadId)

# function to access inbreeding value based on ringid
F_lookup_inferred <- setNames(inbreeding_per_individual_inferred$F,inbreeding_per_individual_inferred$RingId)

# try to integrate inferred into mixed model-----
families_df$source <- "original"
inferred_families_df$source <- "inferred"
str(families_df)
str(inferred_families_df)

combined_families_df <- bind_rows(families_df, inferred_families_df)
View(combined_families_df)

# make the long df needed for mixed model, this time including inferred
long_families_df_combined <- combined_families_df %>%
  pivot_longer(cols = starts_with("child_"),
               names_to = NULL,values_to = "RingId") %>%
  filter(!is.na(RingId))

# add individual inbreeding coefficient
long_families_df_combined <- long_families_df_combined %>% mutate(individual_F = F_lookup_inferred[as.character(RingId)])

# add clutch mean F
long_families_df_combined <- long_families_df_combined %>%
  group_by(FamilyID) %>%
  mutate(clutch_mean_F = mean(individual_F, na.rm = TRUE)) %>%
  ungroup()

# add daysrecorded from bird df
long_families_df_combined <- long_families_df_combined %>%
  left_join(bird %>%
              select(RingId, daysrecorded),by = "RingId")

# create last observed stage
long_families_df_combined <- long_families_df_combined %>%
  mutate(last_stage_observed = case_when(
    is.na(daysrecorded) ~ NA_character_,
    daysrecorded < 50 ~ "sequencing",
    daysrecorded < 365 ~ "50days",
    daysrecorded >= 365 ~ "1year"))

# add deviation
long_families_df_combined <- long_families_df_combined %>%
  mutate(deviation = individual_F - rel_parents,
         last_stage_observed = factor(last_stage_observed, levels = c("sequencing", "50days", "1year")))


# do mixed effects model and plot using this df
model_stages_inferred <- lmer( deviation ~ rel_parents * last_stage_observed + (1|FamilyID) + (1|source), 
                      data = long_families_df_combined)

summary(model_stages_inferred)
confint(model_stages_inferred)

r.squaredGLMM(model_stages_inferred)


tab_model(model_stages_inferred,
          show.re.var = TRUE,digits = 3,
         # pred.labels = c("Intercept", "Slope for stage: sequencing",
        #                 "Stage: 50 days", "Stage: 1 year", 
          #                "Expected inbreeding × 50 days",
           #               "Expected inbreeding × 1 year"),
          dv.labels = "Deviation from expected inbreeding")

preds <- ggpredict(model_stages_inferred,terms = c("rel_parents [all]", "last_stage_observed"))


as.data.frame(preds) %>%
  mutate(group = factor(group, levels = c("sequencing","50days","1year"),
                        labels = c("sequencing","50 days","1 year"))) %>%
  ggplot(aes(x = x, y = predicted, colour = group, fill = group)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.3, colour = NA) +
  geom_line(lwd = 0.8) +
  
  geom_point(
    data = long_families_df_combined %>% mutate(last_stage_observed = factor(last_stage_observed,
                                                                             levels = c("sequencing","50days","1year"),
                                                                             labels = c("sequencing","50 days","1 year"))),
    aes(x = rel_parents, y = deviation, colour = last_stage_observed, shape = source),
    alpha = 0.7, size = 2, inherit.aes = FALSE
  ) +
  
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", lwd = 0.7) +
  
  scale_colour_manual(values = c("sequencing" = "black","50 days" = "#00688B","1 year" = "#CD6600")) +
  scale_fill_manual(values = c("sequencing" = "black","50 days" = "#00688B","1 year" = "#CD6600")) +
  scale_shape_manual(values = c("original" = 16, "inferred" = 17)) +
  
  labs(x = "\nExpected inbreeding (parents)",
       y = "Deviation from expected inbreeding\n",
       colour = "last_stage_observed",
       fill = "last_stage_observed",
       shape = "data source") +
  
  theme_bw() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12))
ggsave("master_project/plots/deviation_with_inbred.png", dpi= 300, height = 6, width = 9)

# one plot with straight lines separately for stages -----
inbreeding_df_inferred <- combined_families_df
chick_columns <- grep("child_", names(inbreeding_df_inferred))
chick_col_names <- names(combined_families_df)[chick_columns]

# replace child IDs with F values
inbreeding_df_inferred[chick_columns] <- lapply(inbreeding_df_inferred[chick_columns], function(x) F_lookup_inferred[as.character(x)])
inbreeding_df_inferred$clutch_mean_F <- rowMeans(inbreeding_df_inferred[chick_columns], na.rm = TRUE)

# add logical survival columns using names
combined_families_with_logical <- combined_families_df
for(col in chick_col_names){
  combined_families_with_logical[[paste0(col, "_50days")]] <- combined_families_with_logical[[col]] %in% survivedfiftydays
}
for(col in chick_col_names){
  combined_families_with_logical[[paste0(col, "_1year")]] <- combined_families_with_logical[[col]] %in% survivedoneyear
}

# helper function to get inbreeding values if survived
mean_F_stage <- function(chick_columns, survival_cols, F_lookup_inferred){
  vals <- mapply(function(child, survived){
    ifelse(survived, F_lookup_inferred[as.character(child)], NA)}, chick_columns, survival_cols)
  rowMeans(vals, na.rm = TRUE)}

inbreeding_df_inferred$clutch_mean_F_50days <- mean_F_stage(
  chick_columns = combined_families_df[chick_col_names],  # ring IDs, not F values
  survival_cols = combined_families_with_logical[paste0(chick_col_names, "_50days")],
  F_lookup_inferred = F_lookup_inferred)

inbreeding_df_inferred$clutch_mean_F_1year <- mean_F_stage(
  chick_columns = combined_families_df[chick_col_names],  # ring IDs, not F values
  survival_cols = combined_families_with_logical[paste0(chick_col_names, "_1year")],
  F_lookup_inferred = F_lookup_inferred)

plot_df <- inbreeding_df_inferred %>%
  select(rel_parents, FamilyID, source, clutch_mean_F, clutch_mean_F_50days, clutch_mean_F_1year) %>%
  pivot_longer(cols = starts_with("clutch_mean_F"),
               names_to = "stage",
               values_to = "clutch_mean_F") %>%
  mutate(stage = factor(stage,
                        levels = c("clutch_mean_F", "clutch_mean_F_50days", "clutch_mean_F_1year"),
                        labels = c("Sequencing", "50 days", "1 year")))

plot_df <- plot_df[!is.na(plot_df$clutch_mean_F), ]

(plot <- ggplot(plot_df, aes(x = rel_parents, y = clutch_mean_F, colour = stage)) +
    geom_line(data = plot_df %>% group_by(FamilyID) %>% filter(n() > 1),
              aes(group = FamilyID), colour = "darkgrey", alpha = 1) +
    geom_point(aes(shape = source), size = 2, alpha = 0.9) +  # shape only in geom_point
    geom_smooth(method = "lm", se = FALSE, lwd = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", lwd = 0.7, colour = "black") +
    scale_colour_manual(values = c("Sequencing" = "black", "50 days" = "#00688B", "1 year" = "#CD6600")) +
    scale_shape_manual(values = c("original" = 16, "inferred" = 17)) +
    theme_bw() +
    theme(axis.text = element_text(size = 14),
          axis.title.y = element_text(size = 14),
          axis.title.x = element_text(size = 18),
          legend.title = element_text(size = 13),
          legend.text = element_text(size = 13)) +
    labs(x = expression("\n"~F[expected]),
         y = "Mean offspring inbreeding\n",
         colour = "Lifestage", shape = "Source"))

ggsave("master_project/plots/1to1_with_inferred.png", dpi = 300, width = 9, height = 6)


#######################################
#### VITAMIN C SYSTEMATIC REVIEW ######
#######################################

# Libraries  --------------------------------------------------------------

# Functions
library(tidyverse)
library(ggplot2)
library(readxl)

# Meta-analysis
library(meta)
library(metafor)
library(dmetar)

# Bias assessment
library(robvis)

# RR/CI/Test for binary outcomes
library(epiR)

# Loading in the data -----------------------------------------------------

# Spreadsheet contains study outcomes and risk of bias assessments
outcomes <- read_xlsx("vitaminC_outcomes.xlsx") %>%
  mutate(study_lab = paste(author, year, sep = " "))

# Misc objects ------------------------------------------------------------

# Vector for columns in forest plots
left.cols <- c("studlab", "comparison", "event.e", "n.e", "event.c", "n.c")
left.cols.labs <- c("Study", "Comparison", "Cure", "Total", "Cure", "Total")

# CURE: Vitamin C vs. Placebo or No treatment -----------------------------

data_cure_vc <- outcomes %>% filter(outcome == "cure", comparison_type == 1)

rob_cure_vc <- rob(data = data_cure_vc,
                item1 = rob1,
                item2 = rob2,
                item3 = rob3,
                item4 = rob4,
                item5 = rob5,
                overall = rob_all,
                studlab = study_lab,
                tool = "Rob2")

m.cure.vc <- metabin(event.e = vc_cure,
                     n.e = n_vc,
                     event.c = con_cure,
                     n.c = n_con,
                     data = data_cure_vc,
                     studlab = study_lab,
                     sm = "RR",
                     method = "Inverse", 
                     method.random.ci = "HK", # Tau2 >0, k > 2 --> HKSJ
                     method.I2 = "tau2",
                     prediction = TRUE,
                     title = "Cure: Vitamin C vs. Placebo")

summary(m.cure.vc)

# Forest plot
pdf(file = "Results/forest_cure_vc.pdf", width = 12, height = 3, onefile = FALSE)

forest(x = m.cure.vc,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Control",
       label.left = "Favours control",
       label.right = "Favours vitamin C",
       col.square = "darkorange",
       col.square.lines = "darkorange",
       col.diamond = "darkorange",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_cure_vc,
       xlim = c(0.5, 4),
       layout = "RevMan5",
       rob.legend = FALSE,
       digits.pval.Q = 3,
       digits.tau2 = 2,
       digits.pval = 3
       )

dev.off()

# Subgroup: vitamin C alone vs. VC + metronidazole

update(m.cure.vc,
       subgroup = rob_all,
       common = TRUE,
       tau.common = TRUE,
       random = FALSE)

# Sensitivity analysis
m.cure.vc.inf <- InfluenceAnalysis(m.cure.vc, random = TRUE)
plot(m.cure.vc.inf, "es")
plot(m.cure.vc.inf, "i2")
plot(m.cure.vc.inf, "influence")

# Removing trials with high risk of bias
m.cure.vc.someconcern <- metabin(event.e = vc_cure,
                     n.e = n_vc,
                     event.c = con_cure,
                     n.c = n_con,
                     data = data_cure_vc %>% filter(rob_all != "High risk of bias"),
                     studlab = study_lab,
                     sm = "RR",
                     method = "Inverse", 
                     method.random.ci = "classic", # Tau2 >0, k = 2 --> Wald type
                     method.I2 = "tau2",
                     prediction = TRUE,
                     title = "Cure: Vitamin C vs. Placebo")

summary(m.cure.vc.someconcern)

# Funnel plot (for fun, not included because n < 10)
funnel(m.cure.vc,
       col = "darkorange",
       bg = "darkorange")

# CURE: Vitamin C vs. Metronidazole ---------------------------------------

data_cure_met <- outcomes %>% filter(outcome == "cure", comparison_type == 2)

rob_cure_met <- rob(data = data_cure_met,
                   item1 = rob1,
                   item2 = rob2,
                   item3 = rob3,
                   item4 = rob4,
                   item5 = rob5,
                   overall = rob_all,
                   studlab = study_lab,
                   tool = "Rob2")

m.cure.met <- metabin(event.e = vc_cure,
                     n.e = n_vc,
                     event.c = con_cure,
                     n.c = n_con,
                     data = data_cure_met,
                     studlab = study_lab,
                     sm = "RR",
                     method = "Inverse", 
                     method.random.ci = "classic", # Tau2 = 0 --> Standard normal quantiles
                     method.I2 = "tau2",
                     prediction = TRUE,
                     title = "Cure: Vitamin C vs. Metronidazole")

summary(m.cure.met)

pdf(file = "Results/forest_cure_met.pdf", width = 12, height = 5, onefile = FALSE)

forest(x = m.cure.met,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Met.",
       label.left = "Favours Metronidazole",
       label.right = "Favours vitamin C",
       col.square = "#BE93D4",
       col.square.lines = "#BE93D4",
       col.diamond = "#BE93D4",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_cure_met,
       xlim = c(0.5, 2),
       layout = "RevMan5",
       rob.legend = TRUE,
       digits.pval.Q = 2,
       digits.pval = 3
       )

dev.off()

# Sensitivity analysis
m.cure.met.inf <- InfluenceAnalysis(m.cure.met, random = TRUE)
plot(m.cure.met.inf, "es")
plot(m.cure.met.inf, "i2")
plot(m.cure.met.inf, "influence")

# Funnel plot (for fun, not included because n < 10)
funnel(m.cure.met,
       col = "#BE93D4",
       bg = "#BE93D4")

# pH: Vitamin C vs. Placebo or No treatment -------------------------------

data_pH_vc <- outcomes %>% filter(outcome == "pH", comparison_type == 1)

rob_pH_vc <- rob(data = data_pH_vc,
                    item1 = rob1,
                    item2 = rob2,
                    item3 = rob3,
                    item4 = rob4,
                    item5 = rob5,
                    studlab = study_lab,
                    tool = "Rob2")

m.pH.vc <- metabin(event.e = vc_cure,
                   n.e = n_vc,
                   event.c = con_cure,
                   n.c = n_con,
                   data = data_pH_vc,
                   studlab = study_lab,
                   sm = "RR",
                   method = "Inverse", 
                   method.random.ci = "HK", # Tau2 >0, k > 2 --> HKSJ
                   method.I2 = "tau2",
                   prediction = TRUE,
                   title = "pH: Vitamin C vs. Placebo")

summary(m.pH.vc)

pdf(file = "Results/forest_pH_vc.pdf", width = 12, height = 5, onefile = FALSE)

forest(x = m.pH.vc,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Control",
       label.left = "Favours control",
       label.right = "Favours vitamin C",
       col.square = "darkorange",
       col.square.lines = "darkorange",
       col.diamond = "darkorange",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_pH_vc,
       xlim = c(0.5, 5),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# pH: Vitamin C vs. Metronidazole -----------------------------------------

data_pH_met <- outcomes %>% filter(outcome == "pH", comparison_type == 2)

rob_pH_met <- rob(data = data_pH_met,
                    item1 = rob1,
                    item2 = rob2,
                    item3 = rob3,
                    item4 = rob4,
                    item5 = rob5,
                    studlab = study_lab,
                    tool = "Rob2")

m.pH.met <- metabin(event.e = vc_cure,
                    n.e = n_vc,
                    event.c = con_cure,
                    n.c = n_con,
                    data = data_pH_met,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "classic", # Tau2 = 0 --> Standard normal quantiles
                    method.I2 = "tau2",
                    prediction = TRUE,
                    title = "pH: Vitamin C vs. Metronidazole")

summary(m.pH.met)

pdf(file = "Results/forest_pH_met.pdf", width = 10.5, height = 3, onefile = FALSE)

forest(x = m.pH.met,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Met.",
       label.left = "Favours Metronidazole",
       label.right = "Favours vitamin C",
       col.square = "#BE93D4",
       col.square.lines = "#BE93D4",
       col.diamond = "#BE93D4",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_pH_met,
       xlim = c(0.5, 3),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# Clue cells: Vitamin C vs. Placebo or No treatment -----------------------

data_clue_vc <- outcomes %>% filter(outcome == "clue", comparison_type == 1)

rob_clue_vc <- rob(data = data_clue_vc,
                 item1 = rob1,
                 item2 = rob2,
                 item3 = rob3,
                 item4 = rob4,
                 item5 = rob5,
                 studlab = study_lab,
                 tool = "Rob2")

m.clue.vc <- metabin(event.e = vc_cure,
                   n.e = n_vc,
                   event.c = con_cure,
                   n.c = n_con,
                   data = data_clue_vc,
                   studlab = study_lab,
                   sm = "RR",
                   method = "Inverse", 
                   method.random.ci = "HK", # Tau2 >0, k > 2 --> HKSJ
                   method.I2 = "tau2",
                   prediction = TRUE,
                   title = "Clue: Vitamin C vs. Placebo")

summary(m.clue.vc)

pdf(file = "Results/forest_clue_vc.pdf", width = 12, height = 5, onefile = FALSE)

forest(x = m.clue.vc,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Control",
       label.left = "Favours control",
       label.right = "Favours vitamin C",
       col.square = "darkorange",
       col.square.lines = "darkorange",
       col.diamond = "darkorange",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_clue_vc,
       xlim = c(0.5, 5),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# Clue cells: Vitamin C vs. Metronidazole ---------------------------------

data_clue_met <- outcomes %>% filter(outcome == "clue", comparison_type == 2)

rob_clue_met <- rob(data = data_clue_met,
                  item1 = rob1,
                  item2 = rob2,
                  item3 = rob3,
                  item4 = rob4,
                  item5 = rob5,
                  studlab = study_lab,
                  tool = "Rob2")

m.clue.met <- metabin(event.e = vc_cure,
                    n.e = n_vc,
                    event.c = con_cure,
                    n.c = n_con,
                    data = data_clue_met,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "classic", # Tau2 = 0 --> Standard normal quantiles
                    method.I2 = "tau2",
                    prediction = TRUE,
                    title = "Clue cells: Vitamin C vs. Metronidazole")

summary(m.clue.met)

pdf(file = "Results/forest_clue_met.pdf", width = 10.5, height = 3, onefile = FALSE)

forest(x = m.clue.met,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Met.",
       label.left = "Favours Metronidazole",
       label.right = "Favours vitamin C",
       col.square = "#BE93D4",
       col.square.lines = "#BE93D4",
       col.diamond = "#BE93D4",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_clue_met,
       xlim = c(0.5, 2),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# KOH: Vitamin C vs. Placebo or No treatment ------------------------------

data_koh_vc <- outcomes %>% filter(outcome == "koh", comparison_type == 1)

rob_koh_vc <- rob(data = data_koh_vc,
                   item1 = rob1,
                   item2 = rob2,
                   item3 = rob3,
                   item4 = rob4,
                   item5 = rob5,
                   studlab = study_lab,
                   tool = "Rob2")

m.koh.vc <- metabin(event.e = vc_cure,
                    n.e = n_vc,
                    event.c = con_cure,
                    n.c = n_con,
                    data = data_koh_vc,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "classic", # Tau2 >0, k = 2 --> Wald-type
                    method.I2 = "tau2",
                    prediction = TRUE,
                    title = "Whiff test: Vitamin C vs. Placebo")

summary(m.koh.vc)

pdf(file = "Results/forest_koh_vc.pdf", width = 12, height = 5, onefile = FALSE)

forest(x = m.koh.vc,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Control",
       label.left = "Favours control",
       label.right = "Favours vitamin C",
       col.square = "darkorange",
       col.square.lines = "darkorange",
       col.diamond = "darkorange",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_koh_vc,
       xlim = c(0.5, 5),
       layout = "RevMan5"
)

dev.off()

# KOH: Vitamin C vs. Metronidazole ----------------------------------------

data_koh_met <- outcomes %>% filter(outcome == "koh", comparison_type == 2)

rob_koh_met <- rob(data = data_koh_met,
                  item1 = rob1,
                  item2 = rob2,
                  item3 = rob3,
                  item4 = rob4,
                  item5 = rob5,
                  studlab = study_lab,
                  tool = "Rob2")

m.koh.met <- metabin(event.e = vc_cure,
                    n.e = n_vc,
                    event.c = con_cure,
                    n.c = n_con,
                    data = data_koh_met,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "HK", # Tau2 = 0 --> Standard normal quantiles
                    method.I2 = "tau2",
                    prediction = TRUE,
                    title = "Whiff Test: Vitamin C vs. Metronidazole")

summary(m.koh.met)

pdf(file = "Results/forest_koh_met.pdf", width = 10.5, height = 3, onefile = FALSE)

forest(x = m.koh.met,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Met.",
       label.left = "Favours Metronidazole",
       label.right = "Favours vitamin C",
       col.square = "#BE93D4",
       col.square.lines = "#BE93D4",
       col.diamond = "#BE93D4",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_koh_met,
       xlim = c(0.5, 2),
       layout = "RevMan5",
       rob.legend = FALSE,
       digits.pval.Q = 2
)

dev.off()

# Discharge: Vitamin C vs. Placebo or No treatment ------------------------

data_dc_vc <- outcomes %>% filter(outcome == "discharge", comparison_type == 1)

rob_dc_vc <- rob(data = data_dc_vc,
                   item1 = rob1,
                   item2 = rob2,
                   item3 = rob3,
                   item4 = rob4,
                   item5 = rob5,
                   studlab = study_lab,
                   tool = "Rob2")

m.dc.vc <- metabin(event.e = vc_cure,
                   n.e = n_vc,
                   event.c = con_cure,
                   n.c = n_con,
                   data = data_dc_vc,
                   studlab = study_lab,
                   sm = "RR",
                   method = "Inverse", 
                   method.random.ci = "HK", # Tau2 > 0, k > 2 --> HKSJ
                   method.I2 = "tau2",
                   prediction = TRUE,
                   title = "Discharge: Vitamin C vs. Placebo")

summary(m.dc.vc)

pdf(file = "Results/forest_dc_vc.pdf", width = 12, height = 5, onefile = FALSE)

forest(x = m.dc.vc,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Control",
       label.left = "Favours control",
       label.right = "Favours vitamin C",
       col.square = "darkorange",
       col.square.lines = "darkorange",
       col.diamond = "darkorange",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_dc_vc,
       xlim = c(0.5, 5),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# Discharge: Vitamin C vs. Metronidazole ----------------------------------

data_dc_met <- outcomes %>% filter(outcome == "discharge", comparison_type == 2)

rob_dc_met <- rob(data = data_dc_met,
                  item1 = rob1,
                  item2 = rob2,
                  item3 = rob3,
                  item4 = rob4,
                  item5 = rob5,
                  studlab = study_lab,
                  tool = "Rob2")

m.dc.met <- metabin(event.e = vc_cure,
                    n.e = n_vc,
                    event.c = con_cure,
                    n.c = n_con,
                    data = data_dc_met,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "classic", # Tau2 = 0 --> Standard normal quantiles
                    method.I2 = "tau2",
                    prediction = TRUE,
                    title = "Discharge: Vitamin C vs. Metronidazole")

summary(m.dc.met)

pdf(file = "Results/forest_dc_met.pdf", width = 10.5, height = 3, onefile = FALSE)

forest(x = m.dc.met,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Met.",
       label.left = "Favours Metronidazole",
       label.right = "Favours vitamin C",
       col.square = "#BE93D4",
       col.square.lines = "#BE93D4",
       col.diamond = "#BE93D4",
       col.predict = "black",
       common = FALSE,
       pooled.events = TRUE,
       leftcols = left.cols,
       leftlabs = left.cols.labs,
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_dc_met,
       xlim = c(0.5, 2),
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# Recurrence outcome ------------------------------------------------------

# Only one study available: Krasnopolsky 2013

# 3 months
data_rec_kras_3 <- outcomes %>%
  filter(comparison_type == 3 & followup == "3 months")

# RR/Test of binary outcome
(kras_3mo <- matrix(c(5, 69, 10, 58), 
                   nrow = 2,
                   byrow = TRUE,
                   dimnames = list(c("Recurred", "Not recurred"), 
                                   c("Vitamin C", "Placebo"))))

rr_3mo <- epiR::epi.2by2(kras_3mo, method = "cohort.count")
rr_3mo
chisq.test(kras_3mo, correct = TRUE)

# Meta-analysis
rob_rec_kras_3 <- rob(data = data_rec_kras_3,
                   item1 = rob1,
                   item2 = rob2,
                   item3 = rob3,
                   item4 = rob4,
                   item5 = rob5,
                   studlab = study_lab,
                   tool = "Rob2")

# Recurrence is the "outcome"
m.kras.3 <- metabin(event.e = vc_notcure,
                    n.e = n_vc,
                    event.c = con_notcure,
                    n.c = n_con,
                    data = data_rec_kras_3,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "HK", 
                    method.I2 = "tau2",
                    title = "Recurrence at 3 months")

summary(m.kras.3)

# Forest plot
pdf(file = "Results/forest_kras_3.pdf", width = 11, height = 2, onefile = FALSE)

forest(x = m.kras.3,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Placebo",
       label.left = "Favours vitamin C",
       label.right = "Favours Placebo",
       col.square = "forestgreen",
       col.square.lines = "forestgreen",
       col.diamond = "forestgreen",
       col.predict = "black",
       leftcols = left.cols,
       leftlabs = c("Study", "Comparison", "Recurrence", "Total", "Recurrence", "Total"),
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_rec_kras_3,
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# 6 months

data_rec_kras_6 <- outcomes %>%
  filter(comparison_type == 3 & followup == "6 months")

# RR/Test of binary outcome
(kras_6mo <- matrix(c(12, 62, 22, 46), 
                    nrow = 2,
                    byrow = TRUE,
                    dimnames = list(c("Recurred", "Not recurred"), 
                                    c("Vitamin C", "Placebo"))))

rr_6mo <- epiR::epi.2by2(kras_6mo, method = "cohort.count")
rr_6mo
chisq.test(kras_6mo, correct = TRUE)

rob_rec_kras_6 <- rob(data = data_rec_kras_6,
                    item1 = rob1,
                    item2 = rob2,
                    item3 = rob3,
                    item4 = rob4,
                    item5 = rob5,
                    studlab = study_lab,
                    tool = "Rob2")

# Recurrence is the "outcome"
m.kras.6 <- metabin(event.e = vc_notcure,
                    n.e = n_vc,
                    event.c = con_notcure,
                    n.c = n_con,
                    data = data_rec_kras_6,
                    studlab = study_lab,
                    sm = "RR",
                    method = "Inverse", 
                    method.random.ci = "HK", 
                    method.I2 = "tau2",
                    title = "Recurrence at 6 months")

summary(m.kras.6)

# Forest plot
pdf(file = "Results/forest_kras_6.pdf", width = 11, height = 2, onefile = FALSE)

forest(x = m.kras.6,
       prediction = TRUE,
       label.e = "Vitamin C",
       label.c = "Placebo",
       label.left = "Favours vitamin C",
       label.right = "Favours Placebo",
       col.square = "forestgreen",
       col.square.lines = "forestgreen",
       col.diamond = "forestgreen",
       col.predict = "black",
       leftcols = left.cols,
       leftlabs = c("Study", "Comparison", "Recurrence", "Total", "Recurrence", "Total"),
       just.addcols = "left",
       test.overall = TRUE,
       rob = rob_rec_kras_6,
       layout = "RevMan5",
       rob.legend = FALSE
)

dev.off()

# Risk of Bias Plots ------------------------------------------------------

# Extract cure outcome only
data_cure <- outcomes %>% filter(outcome == "cure", comparison_type != 3)

# Create dataset suitable for robvis package
rob_cure <- data.frame(
  Study = data_cure$study_lab,
  D1 = data_cure$rob1,
  D2 = data_cure$rob2,
  D3 = data_cure$rob3,
  D4 = data_cure$rob4,
  D5 = data_cure$rob5,
  Overall = data_cure$rob_all,
  weights = 1)

# Summary plot
rob_summary_plot <- rob_summary(rob_cure, "ROB2", overall = TRUE)
rob_summary_plot
ggsave("Results/rob_summary.pdf", plot = rob_summary_plot, width = 12, height = 5)

# Traffic plot (not used)
rob_traffic_plot <- rob_traffic_light(rob_cure, "ROB2")
rob_traffic_plot
ggsave("Results/rob_traffic.pdf", plot = rob_traffic_plot, height = 13)

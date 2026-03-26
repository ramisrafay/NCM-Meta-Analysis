# Paper figures V2
source("NCM_functions_simulation_paper.R") # adds ~500mb of RAM overhead - should consider making less memory intense  

library(forcats)
library(ggExtra)
library(ggsignif)

# Load data 
allres <- readRDS("allres_may_9_2025.RDS")
ncm_profiles_all <- readRDS("ncm_profiles_all_may_9_2025.RDS")

# Part 1: Summarizing NTm across plants #####
# Profiles from individual study fits,Supplementary figs S1-S3# 
plant_plot_list <- setNames(lapply(sort(unique(ncm_profiles_all$plant)), function(g) {
  plot_ncm_profile(ncm_profiles_all[ncm_profiles_all$plant == g, ], Rlim = c(1E2, 3E5)) + ggtitle(g)
}), 
unique(ncm_profiles_all$plant)
)

s1 <- wrap_plots(plant_plot_list[1:25], ncol = 5, nrow = 5)
s1

s2 <- wrap_plots(plant_plot_list[26:50], ncol = 5, nrow = 5)
s2

s3 <- wrap_plots(plant_plot_list[51:74], ncol = 5, nrow = 5)
s3

ambig <- c("Aalborg W","Brande", "Esbjerg E", "Egebjerg E", "Kolding", "Hirtshals", "Ikast", "Them", "Fredericia",
           "Mariagerfjord", "Sæby", "Sigsgård", "Skagen", "Hummelvig", "Væggerløse", "Viby", "Vojens") # datasets with big differences between variance and other inferred NTms

allres_viable <- allres[!(allres$rd_max==0|allres$plant_list %in% ambig|allres$sd_var > 1e6), ]
allres_viable <- allres_viable[!is.na(allres_viable$plant_list), ] # not sure why the subset returned NA, but this deals with those 

allres_viable$biomass_type <- ifelse(allres_viable$design %in% c("BioP", "ChemP", "Unknown"), yes = "CAS", no = "MBR/AGS")
#allres_viable$biomass_type[allres_viable$design == "Unknown"] <- NA 

allres_viable_CASonly <- allres_viable[allres_viable$biomass_type == "CAS", ]  

# Figure 1 ##### 
Fig1_1 <- allres_viable %>%
  mutate(plant_list = fct_reorder(plant_list, desc(mean_NTm))) %>%
  ggplot(aes(x = plant_list, y = mean_NTm, color = design, fill = design)) +
  # geom_pointrange(aes(y = mean_NTm, ymin = NTm_min, ymax = NTm_max), shape = 21) + 
  geom_point(aes(), shape = 21, size = 3) +
  scale_color_manual(values = c("BioP" = "#CE4ABE", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#CE4ABE")) +
  scale_fill_manual(values = c("BioP" = "#CE4ABE80", "ChemP" = "#CE4ABE80", "AGS" = "#B0000080", "A/A/O MBR" = "#15608280", "Unknown" = "#CE4ABE80")) +
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "plant") +
  guides(fill = "none",
         color = "none") +
  sm_hvgrid() +  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 9))

Fig1_1
Fig1_1x <- ggMarginal(Fig1_1, type = "density", margins = "y", size = 10, fill = "#AAAAAA70")
Fig1_1x


Fig1_2_biomasstype <- ggplot(allres_viable[!is.na(allres_viable$biomass_type), ], aes(x = biomass_type, y = mean_NTm)) +
  geom_boxplot(outliers = F) + 
  #geom_violin() +
  geom_jitter(aes(color = design, fill = design), width = 0.05, size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#CE4ABE", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#CE4ABE")) +
  scale_fill_manual(values = c("BioP" = "#CE4ABE70", "ChemP" = "#CE4ABE70", "AGS" = "#B0000070", "A/A/O MBR" = "#15608270", "Unknown" = "#CE4ABE70")) +
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "l",
                      short = unit(0.1, "cm"), mid = unit(0.1, "cm"), 
                      long = unit(0.2, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "Reactor design") +
  guides(fill = "none",
         color = "none") +
  sm_hvgrid() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 9))

Fig1_2_biomasstype + geom_signif(comparisons = list(c("CAS", "MBR/AGS")),
                                 y_position = c(log10(9E4)),
                                 annotations = c("*"), 
                                 tip_length = 0.01, 
                                 textsize = 3) 
anova_fig1_2 <- aov(mean_NTm ~ biomass_type, data = allres_viable)
welch_t_fig1_2 <- t.test(mean_NTm ~ biomass_type, data = allres_viable, var.equal = F)
#t.test(mean_NTm ~ biomass_type, data = allres_viable)

TukeyHSD(anova_fig1_2)
summary(anova_fig1_2)


Fig1_2

Fig_1 <- (Fig1_2_biomasstype | Fig1_1x) + plot_layout(widths = c(1, 3))
Fig_1

# Figures 2 and S4 #####
# Main figure (only CAS) #
# SRT
cor.test(x = allres_viable[allres_viable$biomass_type == "CAS", ]$SRT, 
         y = allres_viable[allres_viable$biomass_type == "CAS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

# cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$SRT, 
#          y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
#          method = "spearman", alternative = "two.sided")

srtplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS", ], aes(x = SRT, y = mean_NTm)) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) +
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  #geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') +
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(limits = c(0, 70),
                     breaks = seq(0, 70, 10)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "SRT (days)") +
  sm_minimal()

srtplot

# HRT
cor.test(x = allres_viable[allres_viable$biomass_type == "CAS", ]$HRT, 
         y = allres_viable[allres_viable$biomass_type == "CAS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$HRT, 
         y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

hrtplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS", ], aes(x = HRT, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(limits = c(0, 3),
                     breaks = seq(0, 3, 0.5)) + 
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "HRT (days)") +
  sm_minimal()

hrtplot

# Solids concentration 
cor.test(x = allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ]$SS_AS_gL, 
         y = allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$SS_AS_gL, 
         y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

solidsplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ], aes(x = SS_AS_gL, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4, alternative = "two.sided") + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(limits = c(2, 8),
                     breaks = seq(2, 8, 2)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "Volatile Solids (gVSS/L)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

solidsplot

# Total biomass? 
allres_viable_CASonly$total_biomass <- allres_viable_CASonly$SS_AS_gL*allres_viable_CASonly$volume

ggplot(allres_viable_CASonly[allres_viable_CASonly$plant_list != "Ballen", ], aes(x = total_biomass, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4, alternative = "two.sided") + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "Total reactor solids (gVSS)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

# Reactor volume 
ggplot(allres_viable_CASonly[allres_viable_CASonly$plant_list != "Ballen", ], aes(x = volume, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4, alternative = "two.sided") + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "Reactor Volume (m^3)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

# plant capacity 
cor.test(x = allres_viable[allres_viable$biomass_type == "CAS", ]$capacity_m3d, 
         y = allres_viable[allres_viable$biomass_type == "CAS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided", exact = F)

cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$capacity_m3d, 
         y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

cor.test(x = allres_viable$capacity_m3d, 
         y = allres_viable$mean_NTm, 
         method = "spearman", alternative = "two.sided", exact = F)

capplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS", ], aes(x = capacity_m3d, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) + 
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2,  box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) + 
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "Plant capacity (CMD)") + 
  sm_minimal()

capplot


# Influent COD
cor.test(x = allres_viable[allres_viable$biomass_type == "CAS", ]$inf_COD_gL, 
         y = allres_viable[allres_viable$biomass_type == "CAS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided", exact = F)

cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$inf_COD_gL, 
         y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided")

codplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS", ], aes(x = inf_COD_gL, y = mean_NTm)) +
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(limits = c(0, 2),
                     breaks = seq(0, 2, 0.5)) + 
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "total influent COD (g/L)") +
  sm_minimal()

codplot

# Industrial load 
allres_viable$industry_COD <- allres_viable$industrial_load*allres_viable$inf_COD_gL/100

cor.test(x = allres_viable[allres_viable$biomass_type == "CAS", ]$industry_COD, 
         y = allres_viable[allres_viable$biomass_type == "CAS", ]$mean_NTm, 
         method = "spearman", alternative = "two.sided", exact = F)

# cor.test(x = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$industry_COD, 
#          y = allres_viable[allres_viable$biomass_type == "MBR/AGS", ]$mean_NTm, 
#          method = "spearman", alternative = "two.sided")

indloadplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS", ], aes(x = industry_COD, y = mean_NTm)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_x_continuous(limits = c(0, 1.5),
                     breaks = seq(0, 1.5, 0.3)) +
  annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                      short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                      long = unit(0.1, "cm")) + 
  labs(y = expression(inferred~N[T]*'m'),
       x = "industrial COD (g/L)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

indloadplot

Fig_S4 <- (srtplot | hrtplot | codplot) / (solidsplot | capplot | indloadplot)
Fig_S4 # exported 750 x 375

# Estimated "NT" 
# do not include plant "ballen", it has SS concentration of 0.5 g/L...?

# cor.test(x = allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ]$N_AS, 
#          y = allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ]$mean_NTm, 
#          method = "spearman", alternative = "two.sided", exact = F)
# 
# nTplot <- ggplot(allres_viable[allres_viable$biomass_type == "CAS" & allres_viable$plant_list != "Ballen", ], 
#                  aes(x = N_AS, y = mean_NTm)) +
#   geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
#   scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
#   scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
#   sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
#               text_size = 4) +
#   # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') +
#   scale_y_continuous(trans = "log10",
#                      breaks = breaks_log(base = 10, n = 5),
#                      labels = label_log(base = 10),
#                      limits = c(1E2, 1E5)) +
#   scale_x_continuous(trans = "log10",
#                      labels = label_log(base = 10),
#                      limits = c(1E18, 1E21),
#                      breaks = breaks_log(base = 10, n = 5)) +
#   annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
#                       short = unit(0.05, "cm"), mid = unit(0.05, "cm"),
#                       long = unit(0.1, "cm")) +
#   labs(y = expression(inferred~N[T]*'m'),
#        x = expression(estimated~N[T]~(cells))) +
#   sm_minimal()
# 
# nTplot


# Fig S5 #### 
# Rarefied so that uneven read depth did not impact observed richness. 
ps_vestergaard_rd30000 <- rarefy_even_depth(ps_vestergaard, sample.size = 3E4, rngseed = 42)
CAS_richnesses <- estimate_richness(subset_samples(ps_vestergaard_rd30000, SampleSite %in% allres_viable$plant_list[allres_viable$biomass_type == "CAS"] & 
                                                     SampleContent == "AS"))
rownames(CAS_richnesses) <- gsub(pattern = "\\.", replacement = "-", x = rownames(CAS_richnesses))
CAS_richnesses$read_depth <- sample_sums(ps_vestergaard)[rownames(CAS_richnesses)]
CAS_richnesses$plant_list <- vester_metadata[rownames(CAS_richnesses), "SampleSite"]$SampleSite
CAS_richnesses_summarized <- CAS_richnesses %>%
  group_by(plant_list) %>% 
  summarise(mean_Obs = mean(Observed, na.rm = T),
            sd_Obs = sd(Observed, na.rm = T),
            mean_Chao1 = mean(Chao1, na.rm = T), 
            sd_Chao1 = sd(Chao1, na.rm = T), 
            mean_readdepth = mean(read_depth, na.rm = T),
            sd_readdepth = sd(read_depth, na.rm = T),
            n_samples = n())


allres_viable_CASonly <- left_join(x = allres_viable_CASonly, y = CAS_richnesses_summarized, by = "plant_list")

ggplot(allres_viable_CASonly, aes(x = mean_NTm, y = mean_Chao1)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
               text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  labs(y = "Chao1 richness",
       x = expression(inferred~N[T]*'m')) +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()


ggplot(allres_viable_CASonly, aes(x = n_samples, y = mean_Obs)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  # scale_x_continuous(trans = "log10",
  #                    breaks = breaks_log(base = 10, n = 5),
  #                    labels = label_log(base = 10),
  #                    limits = c(1E2, 1E5)) +
  # scale_y_continuous(trans = "log10",
  #                    breaks = breaks_log(base = 10, n = 5),
  #                    labels = label_log(base = 10),
  #                    limits = c(1E2, 1E5)) +
  labs(y = "Observed ASVs in AS",
       x = "number of AS samples") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

ggplot(allres_viable_CASonly, aes(x = n_samples, y = capacity_m3d)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  # scale_x_continuous(trans = "log10",
  #                    breaks = breaks_log(base = 10, n = 5),
  #                    labels = label_log(base = 10),
  #                    limits = c(1E2, 1E5)) +
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  labs(y = "plant capacity (m3/d)",
       x = expression(inferred~N[T]*'m')) +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

FigS5_1 <- ggplot(allres_viable_CASonly, aes(x = capacity_m3d, y = mean_Obs)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n =4),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E4)) +
  labs(x = "Plant capacity (m3/d)",
       y = "Observed ASVs in AS") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()
  

ggplot(allres_viable_CASonly, aes(x = capacity_m3d, y = mean_Chao1)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n =4),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E4)) +
  labs(x = "Plant capacity (m3/d)",
       y = "Chao1 richness in AS") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

FigS5_2 <- ggplot(allres_viable_CASonly[allres_viable_CASonly$plant_list != "Ballen", ], aes(x = capacity_m3d, y = SS_AS_gL)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) +
  scale_y_continuous(limits = c(0, 10),
                     breaks = seq(0, 10, 2)) +
  labs(y = "Suspended solids (gVSS/L)",
       x = "Plant capacity (m3/d)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()

FigS5_3 <- ggplot(allres_viable_CASonly, aes(x = capacity_m3d, y = volume)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) + 
  scale_y_continuous(trans = "log10",
                     labels = label_log(base = 10)) +
  labs(y = "reactor volume (m3)",
       x = "Plant capacity (m3/d)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()


cor.test(x = allres_viable_CASonly$capacity_m3d, 
         y = allres_viable_CASonly$volume, 
         method = "spearman", alternative = "two.sided", exact = F)

FigS5 <- (FigS5_1 | FigS5_2 | FigS5_3)
FigS5

ggplot(allres_viable_CASonly[allres_viable_CASonly$plant_list != "Ballen", ], aes(x = capacity_m3d, y = total_biomass)) + 
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_x_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E6),
                     breaks = breaks_log(base = 10, n = 5)) + 
  scale_y_continuous(trans = "log10",
                     labels = label_log(base = 10),
                     limits = c(1E3, 1E5),
                     breaks = breaks_log(base = 10, n = 4)) +
  labs(y = "Total solids (gVSS)",
       x = "Plant capacity (m3/d)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()


ggplot(allres_viable_CASonly, aes(x = SRT, y = mean_Chao1)) +
  geom_point(aes(color = design, fill = design), size = 2, shape = 21) +
  scale_color_manual(values = c("BioP" = "#7570b3", "ChemP" = "#CE4ABE", "AGS" = "#B00000", "A/A/O MBR" = "#156082", "Unknown" = "#111111")) +
  scale_fill_manual(values = c("BioP" = "#7570b350", "ChemP" = "#CE4ABE50", "AGS" = "#B0000050", "A/A/O MBR" = "#15608250", "Unknown" = "#11111150")) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "spearman", show_text = T, separate_by = ";",
              text_size = 4) + 
  # geom_label_repel(aes(label = plant_list), size = 2, box.padding = 0.2, point.padding = 0.3, segment.color = 'grey50') + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 5),
                     labels = label_log(base = 10),
                     limits = c(1E2, 1E5)) +
  labs(y = "Plant capacity (m3/d)",
       x = "SRT (d)") +
  # guides(fill = "none",
  #        color = "none") +
  sm_minimal()


## Extract taxa belonging to specific functional groups and visualize their immigration probabilities #####
# Nitrifiers (AOB + NOB)
nitrifierASVs <- lapply(ndf_list, function(x) {
  result <- x[grepl(x$genus, pattern = "Nitrospira|Nitrotoga|Nitrosomonas|Nitrosospira|Nitrobacter"), ]
  if(nrow(result)==0){
    result <- data.frame(column_index = rep(NA, 5), otu_name = rep(NA, 5), target_frequency = rep(NA, 5), 
                         target_abundance = rep(NA, 5), target_variance = rep(NA, 5), source_frequency = rep(NA, 5), 
                         source_abundance = rep(NA, 5), source_variance = rep(NA, 5), 
                         genus = c("Nitrospira","Nitrotoga","Nitrosomonas","Nitrosospira", "Nitrobacter"), 
                         taxon_m = rep(NA, 5), plant_name = rep(x$plant_name[1], 5))
  } 
  return(result)
})


all_nitrifiers_plants <- do.call(rbind, nitrifierASVs)
all_nitrifiers_plants$plant_name <- as.factor(all_nitrifiers_plants$plant_name)
all_nitrifiers_plants$genus <- gsub(pattern = "g__", replacement = "", x = all_nitrifiers_plants$genus)
all_nitrifiers_plants$genus <- as.factor(all_nitrifiers_plants$genus)
# all_nitrifiers_plants$func_group <- rep("Nitrifier", dim(all_nitrifiers_plants)[1])

f_nit_sum <- all_nitrifiers_plants %>%
  group_by(plant_name, genus) %>%
  summarise(taxon_m = sum(taxon_m), 
            IWW_abund = sum(source_abundance), 
            AS_abund = sum(target_abundance),
            .groups = "drop")

# f_nit_abund <- all_nitrifiers_plants %>%
#   group_by(plant_name, genus) %>%
#   summarise(IWW_abund = sum(source_abundance), .groups = "drop") %>%
#   complete(genus, plant_name, fill = list(IWW_abund = NA))

f_nit_complete <- f_nit_sum %>% 
  complete(genus, plant_name, fill = list(taxon_m = NA, IWW_abund = NA, AS_abund = NA))

ordered_genera <- f_nit_complete %>%
  group_by(genus) %>%
  summarise(med_taxon_m = median(-taxon_m, na.rm = TRUE)) %>%
  arrange(desc(med_taxon_m)) %>%
  pull(genus)

f_nit_complete <- f_nit_complete %>%
  mutate(genus = factor(genus, levels = ordered_genera))
# 
# f_nit_complete_all <- f_nit_complete %>%
#   left_join(f_nit_abund, by = c("plant_name", "genus"))

nit_plot_1 <- ggplot(f_nit_complete, aes(y = genus, x = taxon_m)) + 
  #sm_forest(points = F) + 
  #sm_forest(point.params = list(alpha = 0.5, size = 1),  avgPoint.params = list(size = 4), borders = T, point_jitter_width = 0.2, sep_level = 2) +
  sm_forest(point.params = list(alpha = 0.1, size = 1), avgPoint.params = list(color = "#1b9e77",size = 3), borders = T, point_jitter_width = 0.2, sep_level = 2) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  geom_vline(xintercept = 3.856385e-21, linetype = "dashed", color = "black") +
  labs(y = "Genus",
       x = "Taxon immigration probability") + 
  sm_minimal()

nit_plot_2 <- ggplot(f_nit_complete, aes(y = genus, x = plant_name, fill = taxon_m)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 6),
    labels = label_log(base = 10),
    limits = c(1E-24, 1E-14), 
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  sm_minimal() + 
  # theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
  #       axis.title.y=element_blank(), axis.text.y = element_blank())
  theme(axis.title.x=element_blank(), axis.text.x = element_blank())


nit_plot_5 <- ggplot(f_nit_complete, aes(y = genus, x = plant_name, fill = AS_abund)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 4),
    labels = label_log(base = 10),
    limits = c(2E-6, 2E-1),
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  sm_minimal() + 
  theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
        axis.title.y=element_blank(), axis.text.y = element_blank())
# theme(axis.title.x=element_blank(), axis.text.x = element_blank())

nit_plot_5

Fig_S4_1 <- (nit_plot_1 | nit_plot_2) + plot_layout(widths = c(1, 4))
Fig_S4_1


Fig_4_1 <- (nit_plot_1 | nit_plot_5) + plot_layout(widths = c(1, 4))
Fig_4_1


# 
nit_plot_3 <- ggplot(f_nit_complete, aes(y = AS_abund, x = taxon_m)) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
              text_size = 4) + 
  geom_point(color = "#1b9e7780") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Taxon immigration probability") +
  sm_hvgrid() 

nit_plot_3


Fig_5_1 <- (nit_plot_3 | nit_plot_1) + plot_layout(widths = c(1, 1))
Fig_5_1

nit_plot_4 <- ggplot(f_nit_complete, aes(y = AS_abund, x = taxon_m)) + 
  geom_point(size = 2) + 
  sm_statCorr(corr_method = "pearson", show_text = T) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", x ="Taxon immigration probability") +
  facet_wrap(~genus, nrow = 1, ncol = 5) +
  sm_hvgrid() 

nit_plot_4

nit_plot_6 <- ggplot(f_nit_complete, aes(y = AS_abund, x = IWW_abund)) + 
  # sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
  #             text_size = 4) + 
  geom_abline(slope = 1, color = "#000000CC", linetype = "dashed", linewidth = 1) +
  geom_point(color = "#1b9e7780") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Relative Abundance in IWW") +  
  sm_hvgrid() 

nit_plot_6

# Denitrifiers
denit_midas <- read.csv("all_denitrifiers_midas.csv")
denitrifier_genera <- denit_midas$Canonical.Name
denitrifier_genera <- gsub("Ca ", "Ca_", denitrifier_genera)
#denitrifier_genera <- c(denitrifier_genera)
denitrifier_genera <- denitrifier_genera[!grepl(x = denitrifier_genera, pattern = "Nitro|Nitroso|Hypho|UCG|Azonexus|Phosphitivorax|Steroidobacter|Skermania|Competibacter|Accumuli")]
#denitrifier_genera <- paste(denitrifier_genera, collapse = "|")
n_denits <- length(denitrifier_genera)

DenitrifierASVs <- lapply(ndf_list, function(x) {
  result <- x[grepl(x$genus, pattern = paste(denitrifier_genera, collapse = "|")), ]
  # result <- x[grepl(x$genus, pattern = "Rhodoferax|Zoogloea|Thauera|Rhodobacter|Sulfuritalea|Paracoccus|Azoarcus"), ]
  if(nrow(result) == 0) {
    result <- data.frame(column_index = rep(NA, n_denits), otu_name = rep(NA, n_denits), target_frequency = rep(NA, n_denits), 
                         target_abundance = rep(NA, n_denits), target_variance = rep(NA, n_denits), source_frequency = rep(NA, n_denits), 
                         source_abundance = rep(NA, n_denits), source_variance = rep(NA, n_denits), genus = denitrifier_genera, 
                         taxon_m = rep(NA, n_denits), plant_name = rep(x$plant_name[1], n_denits))
  }
  return(result)
}) 


all_Denitrifiers_plants <- do.call(rbind, DenitrifierASVs)
all_Denitrifiers_plants$plant_name <- as.factor(all_Denitrifiers_plants$plant_name)
all_Denitrifiers_plants$genus <- gsub(pattern = "g__", replacement = "", x = all_Denitrifiers_plants$genus)
all_Denitrifiers_plants$genus <- gsub(pattern = "Candidatus", replacement = "Ca", x = all_Denitrifiers_plants$genus)
all_Denitrifiers_plants$genus <- gsub(pattern = "Ca_", replacement = "Ca ", x = all_Denitrifiers_plants$genus)
all_Denitrifiers_plants$genus <- gsub("Anaerolineaceae UCG-001|Anaerolineaceae_UCG-001", "Anaerolinea", all_Denitrifiers_plants$genus)
all_Denitrifiers_plants$genus <- as.factor(all_Denitrifiers_plants$genus)
# all_Denitrifiers_plants$func_group <- rep("Denitrifier", dim(all_Denitrifiers_plants)[1])

f_Denit_sum <- all_Denitrifiers_plants %>%
  group_by(plant_name, genus) %>%
  summarise(taxon_m = sum(taxon_m), 
            IWW_abund = sum(source_abundance),
            AS_abund = sum(target_abundance),
            .groups = "drop")

f_Denit_complete <- f_Denit_sum %>% 
  complete(genus, plant_name, fill = list(taxon_m = NA, IWW_abund = NA, AS_abund = NA))

ordered_genera <- f_Denit_complete %>%
  group_by(genus) %>%
  summarise(med_taxon_m = median(-taxon_m, na.rm = TRUE)) %>%
  arrange(desc(med_taxon_m)) %>%
  pull(genus)

f_Denit_complete <- f_Denit_complete %>%
  mutate(genus = factor(genus, levels = ordered_genera))


Denit_plot_1 <- ggplot(f_Denit_complete[!f_Denit_complete$genus %in% c("Thermogutta", "Ca Brocadia"), ], aes(y = genus, x = taxon_m)) + 
  #sm_forest(points = F) + 
  #sm_forest(point.params = list(alpha = 0.5, size = 1),  avgPoint.params = list(size = 4), borders = T, point_jitter_width = 0.2, sep_level = 2) +
  sm_forest(point.params = list(alpha = 0.1, size = 1), avgPoint.params = list(color = "#d95f02",size = 3), borders = T, point_jitter_width = 0.2, sep_level = 2) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  geom_vline(xintercept = 4.777665e-20, linetype = "dashed", color = "black") +
  labs(y = "Genus",
       x = "Taxon immigration probability") + 
  sm_minimal()

Denit_plot_2 <- ggplot(f_Denit_complete[!f_Denit_complete$genus %in% c("Thermogutta", "Ca Brocadia"), ], aes(y = genus, x = plant_name, fill = taxon_m)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 6),
    labels = label_log(base = 10),
    limits = c(1E-24, 1E-14), 
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  sm_minimal() + 
  # theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
  #       axis.title.y=element_blank(), axis.text.y = element_blank())
  theme(axis.title.x=element_blank(), axis.text.x = element_blank())

Fig_S4_2 <- (Denit_plot_1 | Denit_plot_2) + plot_layout(widths = c(1, 4))
# Fig_S4_2

# 
Denit_plot_3 <- ggplot(f_Denit_complete, aes(y = AS_abund, x = taxon_m)) + 
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
              text_size = 4) + 
  geom_point(color = "#d95f0280") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", x =  "Taxon immigration probability") +
  sm_hvgrid() 

Denit_plot_3

Fig_5_2 <- (Denit_plot_3 | Denit_plot_2) + plot_layout(widths = c(1, 3))
Fig_5_2

Denit_plot_5 <- ggplot(f_Denit_complete, aes(y = genus, x = plant_name, fill = AS_abund)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 4),
    labels = label_log(base = 10),
    limits = c(2E-6, 2E-1),
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  sm_minimal() + 
  theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
        axis.title.y=element_blank(), axis.text.y = element_blank())
# theme(axis.title.x=element_blank(), axis.text.x = element_blank())

Denit_plot_5

Fig_4_2 <- (Denit_plot_1 | Denit_plot_5) + plot_layout(widths = c(1, 4))
Fig_4_2

Denit_plot_6 <- ggplot(f_Denit_complete, aes(y = AS_abund, x = IWW_abund)) + 
  # sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
  #             text_size = 4) + 
  geom_abline(slope = 1, color = "#000000CC", linetype = "dashed", linewidth = 1) +
  geom_point(color = "#d95f0280") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Relative Abundance in IWW") +  
  sm_hvgrid() 

Denit_plot_6

# PAOs
paoASVs <- lapply(ndf_list, function(x) {
  result <- x[grepl(x$genus, pattern = "Accumulibacter|Tetrasphaera|Azonexus|Microlunatus|Phosphoribacter"), ]
  if(nrow(result)==0){
    result <- data.frame(column_index = rep(NA, 5), otu_name = rep(NA, 5), target_frequency = rep(NA, 5), 
                         target_abundance = rep(NA, 5), target_variance = rep(NA, 5), source_frequency = rep(NA, 5), 
                         source_abundance = rep(NA, 5), source_variance = rep(NA, 5), 
                         genus = c("Accumulibacter","Tetrasphaera","Azonexus","Microlunatus","Phosphoribacter"), 
                         taxon_m = rep(NA, 5), plant_name = rep(x$plant_name[1], 5))
  } 
  return(result)
})

all_paos_plants <- do.call(rbind, paoASVs)
all_paos_plants$plant_name <- as.factor(all_paos_plants$plant_name)
all_paos_plants$genus <- gsub(pattern = "g__", replacement = "", x = all_paos_plants$genus)
all_paos_plants$genus <- gsub(pattern = "Candidatus", replacement = "Ca", x = all_paos_plants$genus)
all_paos_plants$genus <- gsub(pattern = "Ca_", replacement = "Ca ", x = all_paos_plants$genus)
all_paos_plants$genus <- as.factor(all_paos_plants$genus)
# all_paos_plants$func_group <- rep("PAO", dim(all_paos_plants)[1])
# all_paos_plants$genus <- droplevels()
#all_paos_plants$func_group <- rep("Nitrifier", dim(all_paos_plants)[1])


f_pao_sum <- all_paos_plants %>%
  group_by(plant_name, genus) %>%
  summarise(taxon_m = sum(taxon_m), 
            IWW_abund = sum(source_abundance),            
            AS_abund = sum(target_abundance),
            .groups = "drop")

f_pao_complete <- f_pao_sum %>% 
  complete(genus, plant_name, fill = list(taxon_m = NA, IWW_abund = NA, AS_abund = NA))

ordered_genera <- f_pao_complete %>%
  group_by(genus) %>%
  summarise(med_taxon_m = median(-taxon_m, na.rm = TRUE)) %>%
  arrange(desc(med_taxon_m)) %>%
  pull(genus)

f_pao_complete <- f_pao_complete %>%
  mutate(genus = factor(genus, levels = ordered_genera))

pao_plot_1 <- ggplot(f_pao_complete, aes(y = genus, x = taxon_m)) + 
  #sm_forest(points = F) + 
  #sm_forest(point.params = list(alpha = 0.5, size = 1),  avgPoint.params = list(size = 4), borders = T, point_jitter_width = 0.2, sep_level = 2) +
  sm_forest(point.params = list(alpha = 0.1, size = 1), avgPoint.params = list(color = "#7570b3", size = 3), borders = T, point_jitter_width = 0.2, sep_level = 2) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  geom_vline(xintercept = 7.628506e-20, linetype = "dashed", color = "black") +
  labs(y = "Genus",
       x = "Taxon immigration probability") + 
  sm_minimal()

pao_plot_2 <- ggplot(f_pao_complete, aes(y = genus, x = plant_name, fill = taxon_m)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 6),
    labels = label_log(base = 10),
    limits = c(1E-24, 1E-14), 
    na.value = "white") +
  sm_minimal() + 
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
        axis.title.y=element_blank(), axis.text.y = element_blank())
# theme(axis.title.x=element_blank(), axis.text.x = element_blank())

Fig_S4_3 <- (pao_plot_1 | pao_plot_2) + plot_layout(widths = c(1, 4))
# Fig_S4_3

# 
pao_plot_3 <- ggplot(f_pao_complete, aes(y = AS_abund, x = taxon_m)) + 
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
              text_size = 4) + 
  geom_point(color = "#7570b380") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Taxon immigration probability") +
  sm_hvgrid() 

pao_plot_3

Fig_5_3 <- (pao_plot_3 | pao_plot_2) + plot_layout(widths = c(1, 3))
Fig_5_3

pao_plot_4 <- ggplot(f_pao_complete, aes(y = AS_abund, x = taxon_m)) + 
  geom_point(size = 2) + 
  sm_statCorr(corr_method = "pearson", show_text = T) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(x = "Relative Abundance in AS", y ="Taxon immigration probability") +
  facet_wrap(~genus, nrow = 1, ncol = 5) +
  sm_hvgrid() 

pao_plot_4


pao_plot_5 <- ggplot(f_pao_complete, aes(y = genus, x = plant_name, fill = AS_abund)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 4),
    labels = label_log(base = 10),
    limits = c(2E-6, 2E-1),
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  sm_minimal() + 
  theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
        axis.title.y=element_blank(), axis.text.y = element_blank())
# theme(axis.title.x=element_blank(), axis.text.x = element_blank())

pao_plot_5

Fig_4_3 <- (pao_plot_1 | pao_plot_5) + plot_layout(widths = c(1, 4))
Fig_4_3

pao_plot_6 <- ggplot(f_pao_complete, aes(y = AS_abund, x = IWW_abund)) + 
  # sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
  #             text_size = 4) + 
  geom_abline(slope = 1, color = "#000000CC", linetype = "dashed", linewidth = 1) +
  geom_point(color = "#7570b380") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Relative Abundance in IWW") +  
  sm_hvgrid() 

pao_plot_6

# GAO
gaoASVs <- lapply(ndf_list, function(x) {
  result <- x[grepl(x$genus, pattern = "Defluviicoccus|Competibacter|Propionivibrio|Contendobacter|Micropruina"), ]
  if(nrow(result)==0){
    result <- data.frame(column_index = rep(NA, 5), otu_name = rep(NA, 5), target_frequency = rep(NA, 5), 
                         target_abundance = rep(NA, 5), target_variance = rep(NA, 5), source_frequency = rep(NA, 5), 
                         source_abundance = rep(NA, 5), source_variance = rep(NA, 5), 
                         genus = c("Defluviicoccus","Competibacter","Propionivibrio","Contendobacter","Micropruina"), 
                         taxon_m = rep(NA, 5), plant_name = rep(x$plant_name[1], 5))
  } 
  return(result)
})

all_gaos_plants <- do.call(rbind, gaoASVs)
all_gaos_plants$plant_name <- as.factor(all_gaos_plants$plant_name)
all_gaos_plants$genus <- gsub(pattern = "g__", replacement = "", x = all_gaos_plants$genus)
all_gaos_plants$genus <- gsub(pattern = "Candidatus", replacement = "Ca", x = all_gaos_plants$genus)
all_gaos_plants$genus <- gsub(pattern = "Ca_", replacement = "Ca ", x = all_gaos_plants$genus)
all_gaos_plants$genus <- as.factor(all_gaos_plants$genus)
# all_gaos_plants$func_group <- rep("GAO", dim(all_gaos_plants)[1])

f_gao_sum <- all_gaos_plants %>%
  group_by(plant_name, genus) %>%
  summarise(taxon_m = sum(taxon_m), 
            IWW_abund = sum(source_abundance),
            AS_abund = sum(target_abundance),
            .groups = "drop")

f_gao_complete <- f_gao_sum %>% 
  complete(genus, plant_name, fill = list(taxon_m = NA, IWW_abund = NA, AS_abund = NA))

ordered_genera <- f_gao_complete %>%
  group_by(genus) %>%
  summarise(med_taxon_m = median(-taxon_m, na.rm = TRUE)) %>%
  arrange(desc(med_taxon_m)) %>%
  pull(genus)

f_gao_complete <- f_gao_complete %>%
  mutate(genus = factor(genus, levels = ordered_genera))


gao_plot_1 <- ggplot(f_gao_complete, aes(y = genus, x = taxon_m)) + 
  #sm_forest(points = F) + 
  #sm_forest(point.params = list(alpha = 0.5, size = 1),  avgPoint.params = list(size = 4), borders = T, point_jitter_width = 0.2, sep_level = 2) +
  sm_forest(point.params = list(alpha = 0.1, size = 1), avgPoint.params = list(color = "#e7298a", size = 3), borders = T, point_jitter_width = 0.2, sep_level = 2) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  geom_vline(xintercept = 7.92079e-20, linetype = "dashed", color = "black") +
  labs(y = "Genus",
       x = "Taxon immigration probability") + 
  sm_minimal()

gao_plot_2 <- ggplot(f_gao_complete, aes(y = genus, x = plant_name, fill = taxon_m)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 6),
    labels = label_log(base = 10),
    limits = c(1E-24, 1E-14), 
    na.value = "white") +
  sm_minimal() + 
  labs(x = "Plant name", fill = "Taxon immigration probability") +
  # theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0),
  #       axis.title.y=element_blank(), axis.text.y = element_blank())
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0))

Fig_S4_4 <- (gao_plot_1 | gao_plot_2) + plot_layout(widths = c(1, 4))

gao_plot_2 + sm_minimal(legends = T)

FigS4 <- (Fig_S4_1/ Fig_S4_2 / Fig_S4_3 / Fig_S4_4) + plot_layout(heights = c(1, 4, 1, 1))
FigS4

# Fig_4_1
# Fig_4_2
# Fig_4_3
# Fig_4_4

gao_plot_3 <- ggplot(f_gao_complete, aes(y = AS_abund, x = taxon_m)) +
  sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
              text_size = 4) + 
  geom_point(color = "#e7298a80") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Taxon immigration probability") +
  sm_hvgrid() 

gao_plot_3

Fig_5_4 <- (gao_plot_3 | gao_plot_2) + plot_layout(widths = c(1, 3))
Fig_5_4

gao_plot_4 <- ggplot(f_gao_complete, aes(y = AS_abund, x = taxon_m)) + 
  geom_point(size = 2) + 
  sm_statCorr(corr_method = "pearson", show_text = T) + 
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-24, 1E-14)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(x = "Relative Abundance in AS", y ="Taxon immigration probability") +
  facet_wrap(~genus, nrow = 1, ncol = 5) +
  sm_hvgrid() 

gao_plot_4

gao_plot_5 <- ggplot(f_gao_complete, aes(y = genus, x = plant_name, fill = AS_abund)) + 
  geom_tile(color="black", size = 0.1) + 
  scale_fill_gradientn(
    colours = viridis::magma(100),
    trans = "log10",
    breaks = breaks_log(base = 10, n = 6),
    labels = label_log(base = 10),
    limits = c(2E-6, 2E-1),
    na.value = "white") +
  theme_minimal() +
  labs(x = "Plant name", fill = "Relative Abundance in AS") +
  sm_minimal() + 
  # theme(axis.title.x=element_blank(), axis.text.x = element_blank(),
  #       axis.title.y=element_blank(), axis.text.y = element_blank())
  theme(axis.title.y=element_blank(), axis.text.y = element_blank()) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0))

gao_plot_5 + sm_minimal(legends = T)

Fig_4_4 <- (gao_plot_1 | gao_plot_5) + plot_layout(widths = c(1, 4))
Fig_4_4


gao_plot_6 <- ggplot(f_gao_complete, aes(y = AS_abund, x = IWW_abund)) +
  # sm_statCorr(fullrange = T, se = T, color = "#000000CC", fill = "#AAAAAADD", corr_method = "pearson", show_text = T, separate_by = ";",
  #              text_size = 4) + 
  geom_abline(slope = 1, color = "#000000CC", linetype = "dashed", linewidth = 1)+
  geom_point(color = "#e7298a80") +
  scale_x_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  scale_y_continuous(trans = "log10",
                     breaks = breaks_log(base = 10, n = 6),
                     labels = label_log(base = 10),
                     limits = c(1E-6, 1E-0)) + 
  labs(y = "Relative Abundance in AS", color = "genus", x =  "Relative Abundance in IWW") +
  sm_hvgrid() 

gao_plot_6

Fig4 <- (Fig_4_1 / Fig_4_2 / Fig_4_3 / Fig_4_4) + plot_layout(heights = c(1, 4, 1, 1))
Fig4

# Fig_5 # immigration probabilities and abundances in AS communities? # 
# Fig5 <- (Fig_5_1/ Fig_5_2 / Fig_5_3 / Fig_5_4) + plot_layout(heights = c(1, 4, 1, 1))
# Fig5

Fig5 <- (nit_plot_3 | Denit_plot_3 | pao_plot_3 | gao_plot_3) 
Fig5

Fig5_2 <- (nit_plot_6 | Denit_plot_6 | pao_plot_6 | gao_plot_6) 
Fig5_2

Fig_5_all <- Fig5/Fig5_2
Fig_5_all

# correlate abundances between functional groups
cor.test(x = log10(f_nit_complete$IWW_abund), 
         y = log10(f_nit_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_Denit_complete$IWW_abund), 
         y = log10(f_Denit_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_pao_complete$IWW_abund), 
         y = log10(f_pao_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_gao_complete$IWW_abund), 
         y = log10(f_gao_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

# correlate m and abundances between functional groups
cor.test(x = log10(f_nit_complete$taxon_m), 
         y = log10(f_nit_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_Denit_complete$taxon_m), 
         y = log10(f_Denit_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_pao_complete$taxon_m), 
         y = log10(f_pao_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

cor.test(x = log10(f_gao_complete$taxon_m), 
         y = log10(f_gao_complete$AS_abund), 
         method = "pearson", alternative = "two.sided", exact = F)

# fit to straight y=x line? 
summary(lm(data = f_nit_complete, formula = log10(AS_abund) ~ log10(IWW_abund)))

summary(lm(data = f_Denit_complete, formula = log10(AS_abund) ~ log10(IWW_abund)))

summary(lm(data = f_pao_complete, formula = log10(AS_abund) ~ log10(IWW_abund)))

summary(lm(data = f_gao_complete, formula = log10(AS_abund) ~ log10(IWW_abund)))

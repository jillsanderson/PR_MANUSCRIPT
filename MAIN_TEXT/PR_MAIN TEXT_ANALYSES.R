# PR ANALYSES

setwd("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/Puerto-Rico-Chapter/PR_MANUSCRIPT")

library(phytools)
library(nlme)
library(tidyverse)
library(piecewiseSEM)
library(ggplot2)
library(caper)





######################## Efficacy Optimization Hypothesis ##############################


### Species-Signal Component Plot
library(ggimage)
library(tidyr)
HL_dat <- read.csv("MAIN_TEXT/attenutation_distance_mean.csv", row.names = 1)
HL_dat$Pattern.Complexity <- HL_dat$Pattern.Complexity/1000
HL_dat$Colour.Contrast <- HL_dat$Colour.Contrast/1000
HL_dat$Alert.Speed <- HL_dat$Alert.Speed/1000
HL_dat$Headbob.Speed <- HL_dat$Headbob.Speed/1000
HL_dat$Dewlap.Speed <- HL_dat$Dewlap.Speed/1000

HL_dat <- HL_dat[-c(11),]

HL_dat_long <- HL_dat %>%
  pivot_longer(cols = 1:5, 
               names_to = "signal_type", 
               values_to = "value")

print(HL_dat_long)

HL_dat_long$signal_type <- factor(HL_dat_long$signal_type)
repeated_names <- rep(rownames(HL_dat), each = 5)
HL_dat_long$species_names <- repeated_names



image_paths <- list.files("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/Puerto-Rico-Chapter/PR_MANUSCRIPT/PR_symbols", full.names = TRUE, pattern = "\\.png$")

species_names <- rownames(HL_dat) # Assuming species names are the row names of HL_dat_all
image_map <- setNames(image_paths, species_names)

# Check the mapping
print(image_map)

HL_dat_long$image <- image_map[HL_dat_long$species_names]


# Reorder the signal_type factor levels
HL_dat_long$signal_type <- factor(HL_dat_long$signal_type, 
                                  levels = c("Pattern.Complexity", "Dewlap.Speed", "Headbob.Speed", 
                                             "Colour.Contrast", "Alert.Speed"))

# Create the plot
ggplot(HL_dat_long, aes(x = value, y = signal_type, image = image)) +
  geom_image(size = 0.03, position = position_jitter(width = 0.2, height = 0)) +  # Add horizontal jitter
  scale_x_continuous(limits = c(0, 10)) +
  scale_y_discrete() +
  labs(x = "Viewing Distance (m)", y = "Signal Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 18), 
        axis.title.x = element_text(size = 20),
        axis.text.y = element_text(size = 18), 
        axis.title.y = element_text(size = 20))




### Phylogenetic T.Tests

#load in phylogenetic tree
Mahler_tree<-read.tree("Mahler.et.al.2016.5Loc_25milburn_100kthin.MCC.median_cleaned.tre")
tips_to_drop = setdiff(Mahler_tree$tip.label, rownames(HL_dat))
Mahler_anole_pruned = drop.tip(Mahler_tree, tips_to_drop)

#add sister taxa to tree
tip<-"poncensis"
sister<-"gundlachi"
tree_all<-bind.tip(Mahler_anole_pruned,tip,where=which(Mahler_anole_pruned$tip.label==sister),
                   position=0.5*Mahler_anole_pruned$edge.length[which(Mahler_anole_pruned$edge[,2]==
                                                                        which(Mahler_anole_pruned$tip.label==sister))])
plot(tree_all)


# match order of species in data set to tip labels of tree
HL_dat = HL_dat[tree_all$tip.label,]

# subset data for analyses
HL_dat8 = HL_dat[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)

HL_dat5 = HL_dat[-c(1:3,8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat5))
tree5 = drop.tip(tree_all, tips_to_drop)
plot(tree5)


alert8 <- HL_dat8$Alert.Speed
names(alert8) <- row.names(HL_dat8)

hb8 <- HL_dat8$Headbob.Speed
names(hb8) <- row.names(HL_dat8)

dew8 <- HL_dat8$Dewlap.Speed
names(dew8) <- row.names(HL_dat8)

comp8 <- HL_dat8$Pattern.Complexity
names(comp8) <- row.names(HL_dat8)

cont5 <- HL_dat5$Colour.Contrast
names(cont5) <- row.names(HL_dat5)

alert5 <- HL_dat5$Alert.Speed
names(alert5) <- row.names(HL_dat5)

hb5 <- HL_dat5$Headbob.Speed
names(hb5) <- row.names(HL_dat5)

dew5 <- HL_dat5$Dewlap.Speed
names(dew5) <- row.names(HL_dat5)

comp5 <- HL_dat5$Pattern.Complexity
names(comp5) <- row.names(HL_dat5)


pttest <- phyl.pairedttest(tree5, comp5, cont5, fixed = F)
pttest

# False Discovery Rate
EOH_pvals <- c(0.00110202, 0.00302804, 8.42472e-05, 0.496196, 0.100806, 0.000314538, 0.885529, 0.00433471, 0.694526, 0.201388) 

adjusted_pvals <- p.adjust(EOH_pvals, method = "BH")



######################## Signal Information Content Hypotheses ##############################
PR_dat_all <-read.csv("PR_WORKING.csv", row.names = 1)

image_paths <- list.files("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/Puerto-Rico-Chapter/PR_MANUSCRIPT/PR_symbols", full.names = TRUE, pattern = "\\.png$")

species_names <- rownames(PR_dat_all) # Assuming species names are the row names 
image_map <- setNames(image_paths, species_names)

# Check the mapping
print(image_map)

# Add row names as a column
PR_dat_all$species_names <- rownames(PR_dat_all)

# Map images to species names
PR_dat_all$image <- image_map[PR_dat_all$species_names]



#load in phylogenetic tree
Mahler_tree<-read.tree("Mahler.et.al.2016.5Loc_25milburn_100kthin.MCC.median_cleaned.tre")
tips_to_drop = setdiff(Mahler_tree$tip.label, rownames(PR_dat_all))
Mahler_anole_pruned = drop.tip(Mahler_tree, tips_to_drop)

#add sister taxa to tree
tip<-"poncensis"
sister<-"gundlachi"
tree_all<-bind.tip(Mahler_anole_pruned,tip,where=which(Mahler_anole_pruned$tip.label==sister),
                   position=0.5*Mahler_anole_pruned$edge.length[which(Mahler_anole_pruned$edge[,2]==
                                                                        which(Mahler_anole_pruned$tip.label==sister))])
plot(tree_all)


# match order of species in data set to tip labels of tree
PR_dat_all = PR_dat_all[tree_all$tip.label,]

# subset data for analyses
PR_dat8 = PR_dat_all[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)

PR_dat7 = PR_dat_all[-c(1,3,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat7))
tree7 = drop.tip(tree_all, tips_to_drop)
plot(tree7)

PR_dat5 = PR_dat_all[-c(1:3,8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat5))
tree5 = drop.tip(tree_all, tips_to_drop)
plot(tree5)


hist(PR_dat_all$avg_bt_spp_dist_comp)
hist(log(PR_dat_all$avg_bt_spp_dist_comp))
hist(PR_dat_all$avg_bt_spp_dist_comp^(1/6))
hist(PR_dat_all$avg_bt_spp_dist_comp^(1/2))
PR_dat_all$comp_org_trans <- PR_dat_all$avg_bt_spp_dist_comp^(1/10)

hist(PR_dat_all$avg_bt_spp_dist_cont)
hist(log(PR_dat_all$avg_bt_spp_dist_cont))
hist(PR_dat_all$avg_bt_spp_dist_cont^(1/9))
PR_dat_all$cont_org_trans <- PR_dat_all$avg_bt_spp_dist_cont^(1/9)

hist(PR_dat_all$avg_bt_spp_dist_sig_all)
hist(log(PR_dat_all$avg_bt_spp_dist_sig_all))
hist(PR_dat_all$avg_bt_spp_dist_sig_all^(1/2))
hist(PR_dat_all$avg_bt_spp_dist_sig_all^(1/9))
PR_dat_all$all_org_trans <- PR_dat_all$avg_bt_spp_dist_sig_all^(1/9)

hist(PR_dat8$avg_bt_spp_dist_alert)
hist(log(PR_dat8$avg_bt_spp_dist_alert))
hist(PR_dat8$avg_bt_spp_dist_alert^(1/5))
PR_dat8$alert_org_trans <- PR_dat8$avg_bt_spp_dist_alert^(1/5)

hist(PR_dat8$avg_bt_spp_dist_hb)
hist(log(PR_dat8$avg_bt_spp_dist_hb))
hist(PR_dat8$avg_bt_spp_dist_hb^(1/10))
PR_dat8$hb_org_trans <- PR_dat8$avg_bt_spp_dist_hb^(1/10)

hist(PR_dat8$avg_bt_spp_dist_dew)
hist(log(PR_dat8$avg_bt_spp_dist_dew))
hist(PR_dat8$avg_bt_spp_dist_hb^(1/10))
PR_dat8$dew_org_trans <- PR_dat8$avg_bt_spp_dist_hb^(1/10)


#caper 
comp.data.all <- comparative.data(tree_all, PR_dat_all, names.col="species_names", vcv.dim=2, na.omit = F, warn.dropped=TRUE)
comp.data8 <- comparative.data(tree8, PR_dat8, names.col="species_names", vcv.dim=2, na.omit = F, warn.dropped=TRUE)


### Sexual Selection Hypothesis
comp.data8$data$hb_speed_max
# analyses
names(PR_dat_all)
model<-pgls(log(alert_speed_max) ~ SSD_butler, data=comp.data8, lambda = "ML")
model<-pgls(log(hb_speed_max) ~ SSD_butler, data=comp.data8, lambda = 1)
model<-pgls(log(dew_speed_max) ~ SSD_butler, data=comp.data8, lambda = "ML")
model<-pgls(log(blur_wave100) ~ SSD_butler, data=comp.data.all, lambda = "ML")
model<-pgls(log(JND_100) ~ SSD_butler, data=comp.data.all, lambda = "ML")
summary(model) 

# Apply FDR correction using Benjamini-Hochberg
SSH_pvals <- c(0.01169, 0.03154, 0.9116, 0.0007246,0.7386)  
adjusted_pvals <- p.adjust(SSH_pvals, method = "BH")
adjusted_pvals

# plot
plot <- ggplot(PR_dat8, aes(x = SSD_butler, y = log(dew_speed_max))) +
  geom_image(aes(image = image), size = 0.06) +  # Use images
  xlab("SSD") +
  ylab("log(Dewlap Speed)") +
#  geom_abline(intercept = 2.52873, slope = 1.95024, color = "red") + 
  theme_bw() +
  theme(
    axis.text = element_text(size = 14),  # Adjust axis text size
    axis.title = element_text(size = 16),  # Adjust axis title size
    legend.position = "none")
plot

### Signal Transmission Hypothesis

# analyses
model<-pgls(log(AD_alert_10) ~ log(Receiver_distance_m_mean), data=comp.data8, lambda = "ML")
model<-pgls(log(AD_headbob_10) ~ log(Receiver_distance_m_mean), data=comp.data8, lambda = "ML")
model<-pgls(log(AD_dewlap_10) ~ log(Receiver_distance_m_mean), data=comp.data8, lambda = "ML")
model<-pgls(log(AD_complexity_10) ~ log(Receiver_distance_m_mean), data=comp.data8, lambda = "ML")
model<-pgls(log(JND_100) ~ log(Receiver_distance_m_mean), data=comp.data8, lambda = "ML")
summary(model) 


# Apply FDR correction using Benjamini-Hochberg
STH_pvals <- c(0.14986, 0.02647, 0.3692, 0.9328, 0.13025)  
adjusted_pvals <- p.adjust(STH_pvals, method = "BH")
adjusted_pvals

# plot
plot <- ggplot(PR_dat8, aes(x = log(Receiver_distance_m_mean), y = log(AD_complexity_10))) +
  geom_image(aes(image = image), size = 0.06) +  # Use images
  xlab("log(Average Receiver Distance)") +
  ylab("log(Within-Dewlap Complexity Attenuation Distance)") +
#  geom_abline(intercept = 0.54711, slope = 0.67151, color = "red", linetype = "dashed") + 
  theme_bw() +
  theme(
    axis.text = element_text(size = 14),  # Adjust axis text size
    axis.title = element_text(size = 16),  # Adjust axis title size
    legend.position = "none")
plot


### Diversity-differentiation Hypothesis
names(PR_dat_all)
names(PR_dat8)
PR_dat_all

# analyses
model<-pgls(log(avg_bt_spp_dist_alert) ~ meanSRabW_0.5, data=comp.data8, lambda = "ML")
model<-pgls(log(avg_bt_spp_dist_hb) ~ meanSRabW_0.5, data=comp.data8, lambda = "ML")
model<-pgls(log(avg_bt_spp_dist_dew) ~ meanSRabW_0.5, data=comp.data8, lambda = "ML")
model<-pgls(log(avg_bt_spp_dist_comp) ~ meanSRabW_0.5, data=comp.data.all, lambda = "ML")
model<-pgls(log(avg_bt_spp_dist_cont) ~ meanSRabW_0.5, data=comp.data.all, lambda = "ML")
model<-pgls(log(avg_bt_spp_dist_sig_all) ~ meanSRabW_0.5, data=comp.data.all, lambda = "ML")

summary(model) 
unclass(model)

hist(model$phyres)


# Apply FDR correction using Benjamini-Hochberg
DDH_pvals <- c(0.445461, 0.204483, 0.500819, 0.08107, 0.97378, 0.644458)  
adjusted_pvals <- p.adjust(DDH_pvals, method = "BH")
adjusted_pvals

plot <- ggplot(PR_dat_all, aes(x = meanSRabW_0.5, y = log(avg_bt_spp_dist_comp))) +
  geom_image(aes(image = image), size = 0.06) +  # Use images
  xlab("Average Congeneric Species Richness") +
  ylab("log(Average Dewlap Complexity Originality)") +
  theme_bw() +
  theme(
    axis.text = element_text(size = 14),  # Adjust axis text size
    axis.title = element_text(size = 16),  # Adjust axis title size
    legend.position = "none")
plot


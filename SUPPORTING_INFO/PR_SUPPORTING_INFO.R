###### PR SUPPORTING INFO

setwd("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/Puerto-Rico-Chapter/PR_MANUSCRIPT/SUPPORTING_INFO")
library(phytools)
library(nlme)
library(tidyverse)
library(piecewiseSEM)
library(ggplot2)
library(caper)

# S3: TESTING DIFFERENT PERCEPTUAL THRESHOLD CUT OFF VALUES FOR DEWLAP COLOUR CONTRAST

# a) Attenuation distances
jnd <-read.csv("jnd_mspec_distance_mean.csv")
interp_func <- approxfun(jnd$distance, jnd$cooki)
new_distances <- seq(0, 10000, by = 10)
interpolated_speeds <- interp_func(new_distances)
interpolated_points <- data.frame(distance = new_distances, detectable_speed = interpolated_speeds)
options(max.print = 99999)

#find distance value at which signal value drops below threshold (1, 2, or 3)
print(interpolated_points) #copy values into spreadsheet

#repeat with each species

# b) T-tests
HL_dat <- read.csv("attenuation_distance_jnd_other_thresholds.csv", row.names = 1)
HL_dat$CC_1 <- HL_dat$CC_1/1000
HL_dat$CC_2 <- HL_dat$CC_2/1000
HL_dat$CC_3 <- HL_dat$CC_3/1000
HL_dat$complexity_mspec_10 <- HL_dat$complexity_mspec_10/1000
HL_dat$alert_speed <- HL_dat$alert_speed/1000
HL_dat$headbob_speed <- HL_dat$headbob_speed/1000
HL_dat$dewlap_speed <- HL_dat$dewlap_speed/1000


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
HL_dat5 = HL_dat[-c(1:3,8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat5))
tree5 = drop.tip(tree_all, tips_to_drop)
plot(tree5)

HL_dat3 = HL_dat[-c(1:3,6:8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat3))
tree3 = drop.tip(tree_all, tips_to_drop)
plot(tree3)


cont5_1 <- HL_dat5$CC_1
names(cont5_1) <- row.names(HL_dat5)

alert5 <- HL_dat5$alert_speed
names(alert5) <- row.names(HL_dat5)

hb5 <- HL_dat5$headbob_speed
names(hb5) <- row.names(HL_dat5)

dew5 <- HL_dat5$dewlap_speed
names(dew5) <- row.names(HL_dat5)

comp5 <- HL_dat5$complexity_mspec_10
names(comp5) <- row.names(HL_dat5)


cont3_3 <- HL_dat3$CC_3
names(cont3_3) <- row.names(HL_dat3)

alert3 <- HL_dat3$alert_speed
names(alert3) <- row.names(HL_dat3)

hb3 <- HL_dat3$headbob_speed
names(hb3) <- row.names(HL_dat3)

dew3 <- HL_dat3$dewlap_speed
names(dew3) <- row.names(HL_dat3)

comp3 <- HL_dat3$complexity_mspec_10
names(comp3) <- row.names(HL_dat3)


pttest <- phyl.pairedttest(tree3, comp3, cont3_3, fixed = F)
pttest

# False Discovery Rate
pvals <- c(0.00777269, 0.115151, 0.149564, 0.0146339, 0.135, 0.393, 0.884, 0.725) 

adjusted_pvals <- p.adjust(pvals, method = "BH")
adjusted_pvals



# S4: TESTING DIFFERENT PERCEPTUAL THRESHOLD CUT OFF VALUES FOR DEWLAP PATTERN COMPLEXITY

# a) Attenuation distances
waves.mspec <- read.csv("complexity_mspec_distance.csv", header = TRUE)
names(waves.mspec)

# Define the percentages to test
percentages <- c(0.025, 0.05, 0.10, 0.15, 0.20, 0.50)

# Get species names (assuming species are columns after 'distance')
species <- names(waves.mspec)[-1]  # Exclude 'distance' column

# Create an empty data frame to store results
results <- data.frame(percentage = numeric(), species = character(), distance = numeric())

# Loop through each percentage
for (p in percentages) {
  # Step 1: Calculate thresholds for all species and compute the average threshold
  thresholds <- sapply(species, function(sp) {
    y_diff <- waves.mspec[1, sp] - waves.mspec[nrow(waves.mspec), sp]  # Difference between first and last value
    y_add <- y_diff * p                                              # Multiply by the percentage
    y_thresh <- waves.mspec[nrow(waves.mspec), sp] + y_add           # Add to the last value
    return(y_thresh)
  })
  
  avg_y_thresh <- mean(thresholds)  # Average threshold for this percentage
  
  # Step 2: For each species, find the distance closest to the average threshold
  for (sp in species) {
    interp_func <- approxfun(waves.mspec$distance, waves.mspec[[sp]]) # Interpolation function
    new_distances <- seq(min(waves.mspec$distance), max(waves.mspec$distance), by = 10) # Interpolated distances
    interpolated_speeds <- interp_func(new_distances)                                   # Interpolated speeds
    interpolated_points <- data.frame(distance = new_distances, detectable_speed = interpolated_speeds)
    
    # Step 3: Find the closest distance to the average threshold
    closest_row <- interpolated_points[which.min(abs(interpolated_points$detectable_speed - avg_y_thresh)), ]
    
    # Store the results
    results <- rbind(results, data.frame(percentage = p, species = sp, distance = closest_row$distance))
  }
}

# Print the results
print(results)

write.csv(results, "complexity_perceptual_thresolds_results.csv", row.names = FALSE)






#repeat with each species (change second number in [] in line 61 & 63, change species name in line 66)


y_diff <- waves.mspec[c(1),c(2)] - waves.mspec[c(12),c(2)]
y_add <- y_diff * 0.05
y_thresh <- waves.mspec[c(12),c(2)] + y_add
y_thresh # 0.00210773

interp_func <- approxfun(waves.mspec$distance, waves.mspec$cooki)
new_distances <- seq(min(waves.mspec$distance), max(waves.mspec$distance), by = 10)
interpolated_speeds <- interp_func(new_distances)
interpolated_points <- data.frame(distance = new_distances, detectable_speed = interpolated_speeds)
print(interpolated_points)


# b) T-test 
HL_dat <- read.csv("attenuation_distance_complexity_other_thresholds.csv", row.names = 1)
HL_dat$PC_2.5 <- HL_dat$PC_2.5/1000
HL_dat$PC_5 <- HL_dat$PC_5/1000
HL_dat$PC_15 <- HL_dat$PC_15/1000
HL_dat$PC_20 <- HL_dat$PC_20/1000
HL_dat$PC_50 <- HL_dat$PC_50/1000
HL_dat$CC_2 <- HL_dat$CC_2/1000
HL_dat$alert_speed <- HL_dat$alert_speed/1000
HL_dat$headbob_speed <- HL_dat$headbob_speed/1000
HL_dat$dewlap_speed <- HL_dat$dewlap_speed/1000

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


names(HL_dat5)

cont5 <- HL_dat5$CC_2
names(cont5) <- row.names(HL_dat5)

comp5_2.5 <- HL_dat5$PC_2.5
names(comp5_2.5) <- row.names(HL_dat5)

comp5_5 <- HL_dat5$PC_5
names(comp5_5) <- row.names(HL_dat5)

comp5_15 <- HL_dat5$PC_15
names(comp5_15) <- row.names(HL_dat5)

comp5_20 <- HL_dat5$PC_20
names(comp5_20) <- row.names(HL_dat5)

comp5_50 <- HL_dat5$PC_50
names(comp5_50) <- row.names(HL_dat5)




alert8 <- HL_dat8$alert_speed
names(alert8) <- row.names(HL_dat8)

hb8 <- HL_dat8$headbob_speed
names(hb8) <- row.names(HL_dat8)

dew8 <- HL_dat8$dewlap_speed
names(dew8) <- row.names(HL_dat8)

comp8_2.5 <- HL_dat8$PC_2.5
names(comp8_2.5) <- row.names(HL_dat8)

comp8_5 <- HL_dat8$PC_5
names(comp8_5) <- row.names(HL_dat8)

comp8_15 <- HL_dat8$PC_15
names(comp8_15) <- row.names(HL_dat8)

comp8_20 <- HL_dat8$PC_20
names(comp8_20) <- row.names(HL_dat8)

comp8_50 <- HL_dat8$PC_50
names(comp8_50) <- row.names(HL_dat8)


pttest <- phyl.pairedttest(tree8, comp8_20, dew8, fixed = F)
pttest

# False Discovery Rate
pvals <- c(0.152873, 4.91888e-05, 0.000126519, 0.000375622) 

adjusted_pvals <- p.adjust(pvals, method = "BH")
adjusted_pvals




# c) PGLS results
HL_dat <- read.csv("attenuation_distance_complexity_other_thresholds.csv", row.names = 1)
HL_dat

library(phytools)
library(nlme)
library(tidyverse)
library(piecewiseSEM)
library(ggplot2)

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

HL_dat = HL_dat[tree_all$tip.label,]


HL_dat8 = HL_dat[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)


names(HL_dat)
pgls <- gls(log(PC_50) ~ log(Receiver_distance_m_mean), data=HL_dat8, correlation=corPagel(1,tree8))
summary(pgls) # 
rsquared(pgls)

#repeat with different thresholds
diff_thresh_pvals <- c(0.744,0.749, 0.667, 0.356, 0.594)
adjusted_pvals <- p.adjust(diff_thresh_pvals, method = "BH")
adjusted_pvals

# S5: SPECIES SPECIFIC SIGNAL DEGREDATION PLOTS 

# Display speed (alert, headbob, dewlap)
speed <-read.csv("speed_distance_2024-07-18.csv")

speed.test <- speed[,-c(1)]
max(speed.test)
min(speed.test)

png("spp_signal_deg_plots/cooki_temporal.png", width = 2400, height = 1800, res = 300)
plot(NULL, xlim=c(0,10), ylim=c(-5,5), ylab="Signal Strength", xlab="Distance (m)")
abline(h=0, col = "red", lwd = 1)
lines(x = speed$distance,
      y = speed$cooki_alert_max,
      type = "l", lwd = 1) 
lines(x = speed$distance,
      y = speed$cooki_headbob_max,
      type = "l", lty = "dashed", lwd = 1) 
lines(x = speed$distance,
      y = speed$cooki_dewlap_max,
      type = "l", lty = "dotted", lwd = 1) 
legend("topright", 
       legend = c("Alert Speed", "Headbob Speed", "Dewlap Speed"), 
       lty = c("solid", "dashed", "dotted"), 
       col = "black", 
       lwd = 1,
       bty = "n")  # Remove the box around the legend
dev.off()
#repeat for every species

# Dewlap colour contrast
jnd <-read.csv("jnd_mspec_distance_mean_log.csv")

png("spp_signal_deg_plots/cooki_jnd_log.png", width = 2400, height = 1800, res = 300)
plot(NULL, xlim=c(0,10), ylim=c(-2,2), ylab="Signal Strength", xlab="Distance (m)")
abline(h=0, col = "red", lwd = 1)
lines(x = jnd$distance,
      y = jnd$stratulus,
      type = "l", lwd = 1) 
dev.off()
#repeat for every species

# Dewlap pattern complexity
waves.mspec <-read.csv("complexity_mspec_distance_log.csv", header = TRUE) 

png("spp_signal_deg_plots/cooki_comp_log.png", width = 2400, height = 1800, res = 300)
plot(NULL, xlim=c(0,10), ylim=c(-2,3), ylab="Signal Strength", xlab="Distance (m)")
abline(h=0, col = "red", lwd = 1)
lines(x = waves.mspec$distance,
      y = waves.mspec$cuvieri,
      type = "l", lwd = 1) 
dev.off()
#repeat for every species







####### S6 REPEATED ANALYSES OMITING A. OCCULTUS & A. PONCENSIS DEWLAP PATTERN COMPLEXITY ATTENUATION DISTANCES
HL_dat <- read.csv("S5_attenutation_distances.csv", row.names = 1)
HL_dat$Pattern.Complexity <- HL_dat$Pattern.Complexity/1000
HL_dat$Colour.Contrast <- HL_dat$Colour.Contrast/1000
HL_dat$Alert.Speed <- HL_dat$Alert.Speed/1000
HL_dat$Headbob.Speed <- HL_dat$Headbob.Speed/1000
HL_dat$Dewlap.Speed <- HL_dat$Dewlap.Speed/1000


# a) Attenuation distances plot
HL_dat_long <- HL_dat %>%
  pivot_longer(cols = 1:5, 
               names_to = "signal_type", 
               values_to = "value")

print(HL_dat_long)

HL_dat_long$signal_type <- factor(HL_dat_long$signal_type)
repeated_names <- rep(rownames(HL_dat), each = 5)
HL_dat_long$species_names <- repeated_names



image_paths <- list.files("PR_syms", full.names = TRUE, pattern = "\\.png$")

species_names <- rownames(HL_dat_all) # Assuming species names are the row names of HL_dat_all
image_map <- setNames(image_paths, species_names)

# Check the mapping
print(image_map)

HL_dat_long$image <- image_map[HL_dat_long$species_names]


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


#b) T-test results  
ttest_results = t.test(HL_dat$Pattern.Complexity, HL_dat$Colour.Contrast, paired = T)
ttest_results = t.test(HL_dat$Pattern.Complexity, HL_dat$Alert.Speed, paired = T)
ttest_results = t.test(HL_dat$Pattern.Complexity, HL_dat$Headbob.Speed, paired = T)
ttest_results = t.test(HL_dat$Pattern.Complexity, HL_dat$Dewlap.Speed, paired = T)
ttest_results 


#c) PGLS results
library(phytools)
library(nlme)
library(tidyverse)
library(piecewiseSEM)
library(ggplot2)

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


HL_dat = HL_dat[tree_all$tip.label,]


HL_dat7 = HL_dat[-c(1,3,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(HL_dat7))
tree7 = drop.tip(tree_all, tips_to_drop)
plot(tree7)


names(HL_dat)
pgls <- gls(log(Pattern.Complexity) ~ log(Receiver_distance_m_mean), data=HL_dat7, correlation=corPagel(1,tree7))
summary(pgls) # 
rsquared(pgls)
theme <- theme_bw() + theme(legend.direction="horizontal", legend.position=c(0.92,0.96), legend.title=element_blank())
plot<- ggplot(HL_dat7, aes(x=log(Receiver_distance_m_mean), y=(log(Pattern.Complexity)))) +
  geom_text(label = rownames(PR_dat8)) +
  xlab("Average Receiver Distance (log)") +
  ylab("Complexity Attenuation Distance (log)")
plot+theme 
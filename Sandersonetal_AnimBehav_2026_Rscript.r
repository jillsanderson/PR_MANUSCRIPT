####################### PR_MAIN TEXT_ANALYSES

setwd("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/PR_MANUSCRIPT/")

library(phytools)
library(nlme)
library(tidyverse)
library(ggplot2)
library(ggimage)


######################## Efficacy Optimization Hypothesis ##############################

### Species-Signal Component Plot
library(ggimage)
library(tidyr)

#load data
PR_dat <- read.csv("Sandersonetal_AnimBehav_2026_SpeciesData.csv", row.names = 1)

#add images to data frame
image_paths <- list.files("/Users/jill/Documents/Grad School/Mahler Lab/Data/GitHub/Puerto-Rico-Chapter/PR_MANUSCRIPT/PR_symbols", full.names = TRUE, pattern = "\\.png$")

#add species names to data frame
species_names <- rownames(PR_dat) # Assuming species names are the row names 
image_map <- setNames(image_paths, species_names)

# Check the mapping
print(image_map)

# Add row names as a column
PR_dat$species_names <- rownames(PR_dat)

# Map images to species names
PR_dat$image <- image_map[PR_dat$species_names]


#subset data to attenuation distances for each signal component
EOH_dat <- PR_dat[,c(11,13,15,17,19)]

#make long format
EOH_dat_long <- EOH_dat %>%
  pivot_longer(cols = 1:5, 
               names_to = "signal_type", 
               values_to = "value")

EOH_dat_long$signal_type <- factor(EOH_dat_long$signal_type)
repeated_names <- rep(rownames(PR_dat), each = 5)
EOH_dat_long$species_names <- repeated_names

EOH_dat_long$image <- image_map[EOH_dat_long$species_names]

# reorder the signal_type factor levels
EOH_dat_long$signal_type <- factor(EOH_dat_long$signal_type, 
                                  levels = c("complexity_AD_mean10", "JND_AD_mean2", "dewlap_AD_mean", 
                                             "headbob_AD_mean", "alert_AD_mean"))


# Create the plot
ggplot(EOH_dat_long, aes(x = value, y = signal_type, image = image)) +
  geom_image(size = 0.035, position = position_jitter(width = 0, height = 0.10)) +
  scale_x_continuous(limits = c(0, 10)) +
  scale_y_discrete(labels = c(
    complexity_AD_mean10 = "Pattern Complexity",
    JND_AD_mean2         = "Colour Contrast",
    dewlap_AD_mean      = "Dewlap Speed",
    headbob_AD_mean     = "Headbob Speed",
    alert_AD_mean       = "Alert Speed"
  )) +
  labs(x = "Attenuation Distance (m)", y = "Signal Type") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 14), 
    axis.title.x = element_text(size = 16),
    axis.text.y = element_text(size = 14), 
    axis.title.y = element_text(size = 16)
  )


### Phylogenetic T.Tests

#load in phylogenetic tree
Mahler_tree<-read.tree("Mahler.et.al.2016.5Loc_25milburn_100kthin.MCC.median_cleaned.tre")
tips_to_drop = setdiff(Mahler_tree$tip.label, rownames(PR_dat))
Mahler_anole_pruned = drop.tip(Mahler_tree, tips_to_drop)

#add sister taxa to tree
tip<-"poncensis"
sister<-"gundlachi"
tree_all<-bind.tip(Mahler_anole_pruned,tip,where=which(Mahler_anole_pruned$tip.label==sister),
                   position=0.5*Mahler_anole_pruned$edge.length[which(Mahler_anole_pruned$edge[,2]==
                                                                        which(Mahler_anole_pruned$tip.label==sister))])
plot(tree_all)


# match order of species in data set to tip labels of tree
PR_dat = PR_dat[tree_all$tip.label,]

# subset data for analyses
PR_dat8 = PR_dat[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)

PR_dat7 = PR_dat[-c(1,3,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat7))
tree7 = drop.tip(tree_all, tips_to_drop)
plot(tree7)

PR_dat5 = PR_dat[-c(1:3,8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat5))
tree5 = drop.tip(tree_all, tips_to_drop)
plot(tree5)

# create objects from data frame columns
alert8 <- PR_dat8$alert_AD_mean
names(alert8) <- row.names(PR_dat8)

hb8 <- PR_dat8$headbob_AD_mean
names(hb8) <- row.names(PR_dat8)

dew8 <- PR_dat8$dewlap_AD_mean
names(dew8) <- row.names(PR_dat8)

comp8 <- PR_dat8$complexity_AD_mean10
names(comp8) <- row.names(PR_dat8)

alert7 <- PR_dat7$alert_AD_mean
names(alert7) <- row.names(PR_dat7)

hb7 <- PR_dat7$headbob_AD_mean
names(hb7) <- row.names(PR_dat7)

dew7 <- PR_dat7$dewlap_AD_mean
names(dew7) <- row.names(PR_dat7)

comp7 <- PR_dat7$complexity_AD_mean10
names(comp7) <- row.names(PR_dat7)

cont5 <- PR_dat5$JND_AD_mean2
names(cont5) <- row.names(PR_dat5)

alert5 <- PR_dat5$alert_AD_mean
names(alert5) <- row.names(PR_dat5)

hb5 <- PR_dat5$headbob_AD_mean
names(hb5) <- row.names(PR_dat5)

dew5 <- PR_dat5$dewlap_AD_mean
names(dew5) <- row.names(PR_dat5)

comp5 <- PR_dat5$complexity_AD_mean10
names(comp5) <- row.names(PR_dat5)

#phylogenetic t-test (all combinations)
pttest <- phyl.pairedttest(tree8, alert8, hb8, fixed = 1)
pttest <- phyl.pairedttest(tree7, alert7, dew7, fixed = 1)
pttest <- phyl.pairedttest(tree8, alert8, comp8, fixed = 1)
pttest <- phyl.pairedttest(tree5, alert5, cont5, fixed = 1)
pttest <- phyl.pairedttest(tree7, hb7, dew7, fixed = 1)
pttest <- phyl.pairedttest(tree8, hb8, comp8, fixed = 1)
pttest <- phyl.pairedttest(tree5, hb5, cont5, fixed = 1)
pttest <- phyl.pairedttest(tree7, dew7, comp7, fixed = 1)
pttest <- phyl.pairedttest(tree5, dew5, cont5, fixed = 1)
pttest <- phyl.pairedttest(tree5, comp5, cont5, fixed = 1)
pttest

# bootstrap CIs (repeat with all models above)
mu_hat <- pttest$dbar     # phylogenetic mean difference
sig2_hat <- pttest$sig2 

set.seed(2026)

nboot <- 1000
boot_diff <- numeric(nboot)

# extract fitted values
mu_hat   <- pttest$dbar
sig2_hat <- pttest$sig2

for(i in 1:nboot){
  
  # simulate difference trait under BM with mean = mu_hat
  sim_diff <- fastBM(tree8, sig2 = sig2_hat, a = mu_hat)
  
  # reconstruct paired traits
  sim_alert <- sim_diff + comp8   # keep comp8 fixed
  sim_comp  <- comp8
  
  # refit phylogenetic paired t-test
  fit <- phyl.pairedttest(tree8, sim_alert, sim_comp, fixed = 1)
  
  # save the phylogenetic mean difference
  boot_diff[i] <- fit$dbar
}

# 95% bootstrap percentile CI
quantile(boot_diff, c(0.025, 0.975))

ci <- quantile(boot_diff, c(0.025, 0.975))
ci




######################## Signal Attenuation ~ Environmental Predictors ##############################

# log and standardize variable
#predictors
PR_dat$receiver_distance_scale <- scale(log(PR_dat$Receiver_distance_m_mean))
PR_dat$ambient_light_scale <- scale(PR_dat$Log10_ambientlight_mean)
PR_dat$visual_noise_scale <- scale(log(PR_dat$Visual_noise_mean))
PR_dat$svl_scale <- scale(log(PR_dat$svl_mean))

names(PR_dat)

#dynamic
PR_dat$alert_scale_mean <- scale(log(PR_dat$alert_AD_mean))
PR_dat$alert_scale_SE <- scale(log(PR_dat$alert_AD_SE))
PR_dat$headbob_scale_mean <- scale(log(PR_dat$headbob_AD_mean))
PR_dat$headbob_scale_SE <- scale(log(PR_dat$headbob_AD_SE))
PR_dat$dewlap_scale_mean <- scale(log(PR_dat$dewlap_AD_mean))
PR_dat$dewlap_scale_SE <- scale(log(PR_dat$dewlap_AD_SE))

#static
PR_dat$complexity_scale_mean <- scale(log(PR_dat$complexity_AD_mean10))
PR_dat$complexity_scale_SE <- scale(log(PR_dat$complexity_AD_SE10))
PR_dat$contrast_scale_mean <- scale(log(PR_dat$JND_b100_mean))
PR_dat$contrast_scale_SE <- scale(log(PR_dat$JND_b100_SE))


# subset data for analyses
PR_dat8 = PR_dat[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)

PR_dat7 = PR_dat[-c(1,3,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat7))
tree7 = drop.tip(tree_all, tips_to_drop)
plot(tree7)


### MULTIPLE REGRESSION FRAMEWORK

#### pgls.SEy()
names(PR_dat8)

#alert 
alert_scale_SE <- setNames(PR_dat8$alert_scale_SE, rownames(PR_dat8))
model <- pgls.SEy(alert_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=alert_scale_SE,tree=tree8,method="ML")
summary(model)

#headbob
headbob_scale_SE <- setNames(PR_dat8$headbob_scale_SE, rownames(PR_dat8))
model <- pgls.SEy(headbob_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=headbob_scale_SE,tree=tree8,method="ML")
summary(model)

#dewlap
dewlap_scale_SE <- setNames(PR_dat7$dewlap_scale_SE, rownames(PR_dat7))
model <- pgls.SEy(dewlap_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat7,se=dewlap_scale_SE,tree=tree7,method="ML")
summary(model)

#complexity
complexity_scale_SE <- setNames(PR_dat8$complexity_scale_SE, rownames(PR_dat8))
model <- pgls.SEy(complexity_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=complexity_scale_SE,tree=tree8,method="ML")
summary(model)

#contrast
contrast_scale_SE <- setNames(PR_dat8$contrast_scale_SE, rownames(PR_dat8))
model <- pgls.SEy(contrast_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=contrast_scale_SE,tree=tree8,method="ML")
summary(model)




## effect sizes from GLS
alpha <- 0.05

n <- nrow(PR_dat8)            # number of observations
p <- length(coef(model))      # number of parameters
df <- n - p                   # residual df
df

# extract coefficients and standard errors
coefs <- summary(model)$tTable
# tTable has columns: Value, Std.Error, t-value, p-value

t_crit <- qt(0.975, df)

CI <- data.frame(
  term = rownames(coefs),
  estimate = coefs[, "Value"],
  lower = coefs[, "Value"] - t_crit * coefs[, "Std.Error"],
  upper = coefs[, "Value"] + t_crit * coefs[, "Std.Error"]
)

CI

# remove intercept for plotting
CI_plot <- CI[CI$term != "(Intercept)", ]
CI_plot

ggplot(CI_plot, aes(x = estimate, y = term)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper),
    width = 0.15,
    orientation = "y"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  theme_bw() +
  xlab("") +
  ylab("") +
  labs(title = "Pushup attenuation distance") +
  scale_y_discrete(labels = c(
    visual_noise_scale      = "Visual Noise",
    receiver_distance_scale = "Receiver Distance",
    ambient_light_scale     = "Ambient Light"
  )) +
  theme(
    axis.text.y = element_text(size = 12),  # predictor names
    axis.text.x = element_text(size = 12),  # numbers on x-axis
    axis.title.x = element_text(size = 13.5), # x-axis title
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )





####################### PR_SUPPORTING INFO_ANALYSES

# S3: TESTING DIFFERENT PERCEPTUAL THRESHOLD CUT OFF VALUES FOR DEWLAP COLOUR CONTRAST
names(PR_dat)

###### JND 1
#10
cont_1 <- PR_dat$JND_AD_mean1
names(cont_1) <- row.names(PR_dat)

comp <- PR_dat$complexity_AD_mean10
names(comp) <- row.names(PR_dat)

pttest <- phyl.pairedttest(tree_all, cont_1, comp, fixed = 1)
pttest

#8
cont_1_8 <- PR_dat8$JND_AD_mean1
names(cont_1_8) <- row.names(PR_dat8)

alert8 <- PR_dat8$alert_AD_mean
names(alert8) <- row.names(PR_dat8)

hb8 <- PR_dat8$headbob_AD_mean
names(hb8) <- row.names(PR_dat8)

pttest <- phyl.pairedttest(tree8, cont_1_8, alert8, fixed = 1)
pttest <- phyl.pairedttest(tree8, cont_1_8, hb8, fixed = 1)
pttest

#7
cont_1_7 <- PR_dat7$JND_AD_mean1
names(cont_1_7) <- row.names(PR_dat7)

dew7 <- PR_dat7$dewlap_AD_mean
names(dew7) <- row.names(PR_dat7)

pttest <- phyl.pairedttest(tree7, cont_1_7, dew7, fixed = 1)
pttest



###### JND 3
PR_dat4 = PR_dat[-c(1:3,6,8,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat4))
tree4 = drop.tip(tree_all, tips_to_drop)
plot(tree4)

cont_3_4 <- PR_dat4$JND_AD_mean1
names(cont_3_4) <- row.names(PR_dat4)

comp_4 <- PR_dat4$complexity_AD_mean10
names(comp_4) <- row.names(PR_dat4)

alert_4 <- PR_dat4$alert_AD_mean
names(alert_4) <- row.names(PR_dat4)

hb_4 <- PR_dat4$headbob_AD_mean
names(hb_4) <- row.names(PR_dat4)

dew_4 <- PR_dat4$dewlap_AD_mean
names(dew_4) <- row.names(PR_dat4)


pttest <- phyl.pairedttest(tree4, cont_3_4, comp_4, fixed = 1)
pttest <- phyl.pairedttest(tree4, cont_3_4, alert_4, fixed = 1)
pttest <- phyl.pairedttest(tree4, cont_3_4, hb_4, fixed = 1)
pttest <- phyl.pairedttest(tree4, cont_3_4, dew_4, fixed = 1)
pttest



# S4: TESTING DIFFERENT PERCEPTUAL THRESHOLD CUT OFF VALUES FOR DEWLAP PATTERN COMPLEXITY

# T-test 

# 5
comp_5_5 <- PR_dat5$complexity_AD_mean5
names(comp_5_5) <- row.names(PR_dat5)

comp_5_20 <- PR_dat5$complexity_AD_mean20
names(comp_5_20) <- row.names(PR_dat5)

comp_5_50 <- PR_dat5$complexity_AD_mean50
names(comp_5_50) <- row.names(PR_dat5)

cont_5 <- PR_dat5$JND_AD_mean2
names(cont_5) <- row.names(PR_dat5)

# 7
comp_7_5 <- PR_dat7$complexity_AD_mean5
names(comp_7_5) <- row.names(PR_dat7)

comp_7_20 <- PR_dat7$complexity_AD_mean20
names(comp_7_20) <- row.names(PR_dat7)

comp_7_50 <- PR_dat7$complexity_AD_mean50
names(comp_7_50) <- row.names(PR_dat7)

dew_7 <- PR_dat7$dewlap_AD_mean
names(dew_7) <- row.names(PR_dat7)

#8
comp_8_5 <- PR_dat8$complexity_AD_mean5
names(comp_8_5) <- row.names(PR_dat8)

comp_8_20 <- PR_dat8$complexity_AD_mean20
names(comp_8_20) <- row.names(PR_dat8)

comp_8_50 <- PR_dat8$complexity_AD_mean50
names(comp_8_50) <- row.names(PR_dat8)

alert_8 <- PR_dat8$alert_AD_mean
names(alert_8) <- row.names(PR_dat8)

hb_8 <- PR_dat8$headbob_AD_mean
names(hb_8) <- row.names(PR_dat8)

# 5%
pttest <- phyl.pairedttest(tree5, comp_7_5, cont_5, fixed = F)
pttest <- phyl.pairedttest(tree8, comp_8_5, alert_8, fixed = F)
pttest <- phyl.pairedttest(tree8, comp_8_5, hb_8, fixed = F)
pttest <- phyl.pairedttest(tree7, comp_7_5, dew_7, fixed = F)
pttest

# 20%
pttest <- phyl.pairedttest(tree5, comp_7_20, cont_5, fixed = 1)
pttest <- phyl.pairedttest(tree8, comp_8_20, alert_8, fixed = 1)
pttest <- phyl.pairedttest(tree8, comp_8_20, hb_8, fixed = 1)
pttest <- phyl.pairedttest(tree7, comp_7_20, dew_7, fixed = 1)
pttest

# 50%
pttest <- phyl.pairedttest(tree5, comp_7_50, cont_5, fixed = 1)
pttest <- phyl.pairedttest(tree8, comp_8_50, alert_8, fixed = 1)
pttest <- phyl.pairedttest(tree8, comp_8_50, hb_8, fixed = 1)
pttest <- phyl.pairedttest(tree7, comp_7_50, dew_7, fixed = 1)
pttest


#  PGLS

# 5
PR_dat$complexity_scale_mean5 <- scale(log(PR_dat$complexity_AD_mean5))
PR_dat$complexity_scale_SE5 <- scale(log(PR_dat$complexity_AD_SE5))
# 20
PR_dat$complexity_scale_mean20 <- scale(log(PR_dat$complexity_AD_mean20))
PR_dat$complexity_scale_SE20 <- scale(log(PR_dat$complexity_AD_SE20))
# 50
PR_dat$complexity_scale_mean50 <- scale(log(PR_dat$complexity_AD_mean50))
PR_dat$complexity_scale_SE50 <- scale(log(PR_dat$complexity_AD_SE50))

# subset data for analyses
PR_dat8 = PR_dat[-c(1,10),]
tips_to_drop = setdiff(tree_all$tip.label, rownames(PR_dat8))
tree8 = drop.tip(tree_all, tips_to_drop)
plot(tree8)

# 5
complexity_scale_SE5 <- setNames(PR_dat8$complexity_scale_SE5, rownames(PR_dat8))
model <- pgls.SEy(complexity_scale_mean5 ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=complexity_scale_SE5,tree=tree8,method="ML")
summary(model)

# 20
complexity_scale_SE20 <- setNames(PR_dat8$complexity_scale_SE20, rownames(PR_dat8))
model <- pgls.SEy(complexity_scale_mean20 ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=complexity_scale_SE20,tree=tree8,method="ML")
summary(model)

# 50
complexity_scale_SE50 <- setNames(PR_dat8$complexity_scale_SE50, rownames(PR_dat8))
model <- pgls.SEy(complexity_scale_mean50 ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=complexity_scale_SE50,tree=tree8,method="ML")
summary(model)

## effect sizes from GLS
alpha <- 0.05

n <- nrow(PR_dat8)            # number of observations
p <- length(coef(model))      # number of parameters
df <- n - p                   # residual df
df

# extract coefficients and standard errors
coefs <- summary(model)$tTable
# tTable has columns: Value, Std.Error, t-value, p-value

t_crit <- qt(0.975, df)

CI <- data.frame(
  term = rownames(coefs),
  estimate = coefs[, "Value"],
  lower = coefs[, "Value"] - t_crit * coefs[, "Std.Error"],
  upper = coefs[, "Value"] + t_crit * coefs[, "Std.Error"]
)

CI

# remove intercept for plotting
CI_plot <- CI[CI$term != "(Intercept)", ]











# S5: FULL LINEAR MODEL RESULTS 

# phylogenetic 

#alert 
alert_scale_SE <- setNames(PR_dat8$alert_scale_SE, rownames(PR_dat8))
model_alert <- pgls.SEy(alert_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=alert_scale_SE,tree=tree8,method="ML")
summary(model)

#change predictor to see different relationships
ggplot(PR_dat8, aes(x = receiver_distance_scale, y = alert_scale_mean)) +
  geom_image(aes(image = image), size = 0.06) +  #  images
  theme_bw() 

#headbob
headbob_scale_SE <- setNames(PR_dat8$headbob_scale_SE, rownames(PR_dat8))
model_headbob <- pgls.SEy(headbob_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=headbob_scale_SE,tree=tree8,method="ML")
summary(model)

#change predictor to see different relationships
ggplot(PR_dat8, aes(x = receiver_distance_scale, y = headbob_scale_mean)) +
  geom_image(aes(image = image), size = 0.06) +  #  images
  theme_bw() 

#dewlap
dewlap_scale_SE <- setNames(PR_dat7$dewlap_scale_SE, rownames(PR_dat7))
model_dewlap <- pgls.SEy(dewlap_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat7,se=dewlap_scale_SE,tree=tree7,method="ML")
summary(model)

#change predictor to see different relationships
ggplot(PR_dat7, aes(x = receiver_distance_scale, y = dewlap_scale_mean)) +
  geom_image(aes(image = image), size = 0.06) +  #  images
  theme_bw() 

#complexity
complexity_scale_SE <- setNames(PR_dat8$complexity_scale_SE, rownames(PR_dat8))
model_complexity <- pgls.SEy(complexity_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=complexity_scale_SE,tree=tree8,method="ML")
summary(model)

#change predictor to see different relationships
ggplot(PR_dat8, aes(x = receiver_distance_scale, y = complexity_scale_mean)) +
  geom_image(aes(image = image), size = 0.06) +  #  images
  theme_bw() 

#contrast
contrast_scale_SE <- setNames(PR_dat8$contrast_scale_SE, rownames(PR_dat8))
model_contrast <- pgls.SEy(contrast_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,data=PR_dat8,se=contrast_scale_SE,tree=tree8,method="ML")
summary(model)

#change predictor to see different relationships
ggplot(PR_dat8, aes(x = receiver_distance_scale, y = contrast_scale_mean)) +
  geom_image(aes(image = image), size = 0.06) +  #  images
  theme_bw() 


### partial effect plots
plot_partial <- function(model, data, xvar, yvar, hold) {
  
  newdat <- data.frame(
    x = seq(min(data[[xvar]], na.rm = TRUE),
            max(data[[xvar]], na.rm = TRUE),
            length.out = 100)
  )
  names(newdat) <- xvar
  
  for (v in hold) {
    newdat[[v]] <- mean(data[[v]], na.rm = TRUE)
  }
  
  newdat$pred <- predict(model, newdata = newdat)
  
  ggplot(data, aes_string(x = xvar, y = yvar)) +
    geom_image(aes(image = image), size = 0.06, alpha = 0.9) +
    geom_line(
      data = newdat,
      aes_string(x = xvar, y = "pred"),
      inherit.aes = FALSE,
      linewidth = 0.5
    ) +
    theme_bw()
}


#alert ~ light
plot_partial(
  model = model_alert,   
  data  = PR_dat8,
  xvar  = "ambient_light_scale",
  yvar  = "alert_scale_mean",
  hold  = c("receiver_distance_scale", "visual_noise_scale")
)


#alert ~ visual noise
plot_partial(
  model = model_alert,   
  data  = PR_dat8,
  xvar  = "visual_noise_scale",
  yvar  = "alert_scale_mean",
  hold  = c("receiver_distance_scale", "ambient_light_scale")
)

#headbob ~ light
plot_partial(
  model = model_headbob,
  data  = PR_dat8,
  xvar  = "ambient_light_scale",
  yvar  = "headbob_scale_mean",
  hold  = c("receiver_distance_scale", "visual_noise_scale")
)

#headbob ~ visual noise
plot_partial(
  model = model_headbob,
  data  = PR_dat8,
  xvar  = "visual_noise_scale",
  yvar  = "headbob_scale_mean",
  hold  = c("receiver_distance_scale", "ambient_light_scale")
)

#headbob ~ receiver distance
plot_partial(
  model = model_headbob,
  data  = PR_dat8,
  xvar  = "receiver_distance_scale",
  yvar  = "headbob_scale_mean",
  hold  = c("ambient_light_scale", "visual_noise_scale")
)

#dewlap ~ visual noise
plot_partial(
  model = model_dewlap,
  data  = PR_dat8,
  xvar  = "visual_noise_scale",
  yvar  = "dewlap_scale_mean",
  hold  = c("receiver_distance_scale", "ambient_light_scale")
)


# non-phylogenetic
# alert
model <- lm(
  alert_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,
  data = PR_dat8,
  weights = 1 / alert_scale_SE^2
)

#hb
model <- lm(
  headbob_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,
  data = PR_dat8,
  weights = 1 / headbob_scale_SE^2
)

#dew
model <- lm(
  dewlap_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,
  data = PR_dat7,
  weights = 1 / dewlap_scale_SE^2
)

#complexity
model <- lm(
  complexity_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,
  data = PR_dat8,
  weights = 1 / complexity_scale_SE^2
)

#contrast
model <- lm(
  contrast_scale_mean ~ receiver_distance_scale + ambient_light_scale + visual_noise_scale,
  data = PR_dat8,
  weights = 1 / contrast_scale_SE^2
)
summary(model)


## effect sizes from lm (re-run per model)
alpha <- 0.05

n <- nrow(PR_dat8)             # number of observations
p <- length(coef(model))       # number of parameters
df <- n - p                     # residual df

# extract coefficients and standard errors from lm
coefs <- summary(model)$coefficients

t_crit <- qt(0.975, df)  # 95% CI


CI <- data.frame(
  term = rownames(coefs),
  estimate = coefs[, "Estimate"],
  lower = coefs[, "Estimate"] - t_crit * coefs[, "Std. Error"],
  upper = coefs[, "Estimate"] + t_crit * coefs[, "Std. Error"]
)

# remove intercept for plotting
CI_plot <- CI[CI$term != "(Intercept)", ]
CI_plot

# plot
ggplot(CI_plot, aes(x = estimate, y = term)) +
  geom_point(size = 3) +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.15) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  theme_bw() +
  xlab("") +
  ylab("") +
  labs(title = "Alert speed") +
  scale_y_discrete(labels = c(
    visual_noise_scale      = "Visual Noise",
    receiver_distance_scale = "Receiver Distance",
    ambient_light_scale     = "Ambient Light"
  )) +
  theme(
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 13.5),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )




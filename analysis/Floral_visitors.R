# dependencies
{
library(writexl)
library(dplyr)
library(plyr)
library(reshape2)
library(multcomp)
library(GLMMadaptive)
library(DHARMa)
library(car)
library(vegan)
library(tidyverse)
library(plyr)
library(broom)
library(knitr)
library(lme4)
library(emmeans)
library(indicspecies)
library(performance)
}
packageVersion("ggplot2")


###Start of analysis###
###sweep net data###
flv=read.csv("data_raw/Sweep_survey.csv") 
bloom = read.csv("data_raw/bloom_intensity.csv")
head(flv)
head(bloom)
flv$Urban=as.factor(flv$Urban)
flv$Tree=as.factor(flv$ID)
flv$Site=as.factor(flv$Site)


com2 = flv[,-(1:4)]

####Insect abundance boxplot###
plotdat1 =ddply(flv, .(Urban, Site), summarise,
                mean = mean(abd,na.rm=T),
                ci95   = sd(abd) / sqrt(length(abd))*1.96)

plotdat1
plotdat1$Urban <- factor(plotdat1$Urban,
                         levels = c("R", "S", "U"),
                         labels = c("Rural", "Suburban", "Urban"))

abplot <- ggplot(plotdat1, aes(x = Urban, y = mean)) + 
  geom_boxplot(fill = "steelblue", size = 1.3, col = "black") +
  xlab("Rural-urban gradient") +
  ylab("Floral visiting insect abundance") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(size = 10), 
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 10),
    aspect.ratio = 3/4
  )

# Individual trees plot used for manuscript
flv$Urban <- factor(flv$Urban,
                    levels = c("R", "S", "U"),
                    labels = c("Rural", "Suburban", "Urban"))
abplot <- ggplot(flv, aes(x = Urban, y = abd)) + 
  geom_boxplot(fill = "steelblue", size = 1.3, col = "black") +
  xlab("Rural-urban gradient") +
  ylab("Floral visiting insect abundance") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 14),
    axis.text.x = element_text(size = 10), 
    axis.title.y = element_text(size = 14),
    axis.text.y = element_text(size = 10),
    aspect.ratio = 3/4
  )


abplot

ggsave("outputs/Abundance.png", abplot, dpi = 600, width= 6, height = 5)
ggsave("outputs/Abundance.pdf", abplot, dpi = 600, width= 6, height = 5)


#####Differences in abundances between sites###

plot(abd~Site, data=flv)
x=lm(abd~Site, data=flv)
summary(x)

###Means of insect abundances###
tapply(flv$abd, flv$Urban, mean)

pwc=lsmeans(x,pairwise~Site,adjust="sidak")
lttrs=cld(pwc$lsmeans,alpha=.05,letters=letters,adjust="tukey")
summary(pwc)
exp(0.7911)


#############################
## Correct abundance model ##
# Used for reporting results#
#############################
flv$Urban = as.factor(flv$Urban)
flv$Urban = relevel(flv$Urban, ref = "U")
results2 = glmer(abd ~ Urban + (1|Site), family = poisson, data = flv)

# Model check
r2_results2 = r2(results2)
check_overdispersion(results2)
AIC(results2)

summary(results2)
exp(0.7943)
exp(confint(results2))
## Rural trees had 2.21 times as many floral visitors as urban trees
## Suburban vs. rural
exp(0.4282)

## Suburban vs. urban
exp(0.3660)

help(lsmeans)
###Differences between sites were mainly nested into differences between urbanization
###levels, with two of the rural sites having significantly greater abundances than one of the urban sites

###Bloom intensity does not differ between urbanization levels (p=0.6)***
w=lm(Rounded~Urban, data = bloom)
summary(w)



####PermANOVA to test for differences in community composition###
set.seed(999)
a=adonis2(com2~flv$Urban, method = "bray", permutations = 5000)
a
###Community composition of insect floral visitors to crape myrtle significantly differed between sites###
###(df=2, 24; F=2.13; P=0.024) and urbanization level explained 15% of variation in floral visitation###

head(flv)

####Pairwise comparisons for permANOVA###
library(RVAideMemoire)
library(devtools)
library(pairwiseAdonis)
devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
install.packages("RVAideMemoire")
install.packages("devtools")

# Custom function for pairwise PERMANOVA comparisons
pairwise_permanova <- function(data, grouping, method = "bray", permutations = 999) {
  levels_grouping <- unique(grouping)
  results <- list()
  
  for (i in 1:(length(levels_grouping)-1)) {
    for (j in (i+1):length(levels_grouping)) {
      subset_data <- data[grouping %in% c(levels_grouping[i], levels_grouping[j]),]
      subset_grouping <- grouping[grouping %in% c(levels_grouping[i], levels_grouping[j])]
      adonis_result <- adonis2(subset_data ~ subset_grouping, method = method, permutations = permutations)
      results[[paste(levels_grouping[i], "vs", levels_grouping[j])]] <- adonis_result
    }
  }
  
  return(results)
}

# Perform pairwise comparisons
pairwise_results_custom <- pairwise_permanova(com2, flv$Urban, method = "bray", permutations = 999)
print(pairwise_results_custom)



###Ordination pca for differences iN communities dependent on urbanization###
nm=rda(com2)
nm
plot.new()
ordiplot(nm, type="n", display="si", axes=F, cex.lab=1)
axis(1, lwd=3, cex.axis=1)
axis(2, lwd=3, cex.axis=1)
box(which="plot", bty="L", lwd=3)

# Add points for different groups
points(nm, "sites", cex=1.5, lwd=3, pch=19, col="#86a91b", select = flv$Urban == "R")
points(nm, "sites", cex=1.5, lwd=3, pch=19, col="black", select = flv$Urban == "S")
points(nm, "sites", cex=1.5, lwd=3, pch=19, col="magenta", select = flv$Urban == "U")

# Add convex hulls for each group without labels
ordihull(nm, groups = flv$Urban, show.groups = "R", col = "#86a91b", draw = "polygon", alpha = 50, lwd = 2, border = "#86a91b")
ordihull(nm, groups = flv$Urban, show.groups = "S", col = "black", draw = "polygon", alpha = 50, lwd = 2, border = "black")
ordihull(nm, groups = flv$Urban, show.groups = "U", col = "magenta", draw = "polygon", alpha = 50, lwd = 2, border = "magenta")

legend(x = -3.5, y = -1, legend = c("Rural", "Suburban", "Urban"),
       col = c("#86a91b", "black", "magenta"), pch = 19, pt.cex = 1.5, bty = "n")

### NMDS####
# Perform NMDS
nmds_result <- metaMDS(com2, distance = "bray")
envfit_result <- envfit(nmds_result~ com2, perm = 999)


# Plot NMDS results
plot(nmds_result, type = "t")
ordiplot(nmds_result, display = "sites", type = "n")

points(nmds_result, "sites", cex=1.5, lwd=3, pch=19, col="green",select = flv$Urban == "R")
points(nmds_result, "sites", cex=1.5, lwd=3, pch=19, col="black", select = flv$Urban == "S")
points(nmds_result, "sites", cex=1.5, lwd=3, pch=19, col="magenta", select = flv$Urban == "U")

# Add hulls or ellipses for groups if needed
ordihull(nmds_result, groups = flv$Urban, draw = "polygon", col = c("green", "black", "magenta"), label = FALSE)

# Remove grouping labels (if they are plotted as text)
text(nmds_result, display = "sites", labels = NULL)

# Add legend or annotations if needed
legend(x = 2, y = 1.25, legend = c("Rural", "Suburban", "Urban"),
       col = c("green", "black", "magenta"), pch = 19, pt.cex = 1.5, bty = "n")

legend("bottomleft", legend = levels(flv$Urban), col =c("green", "black", "magenta"), pch = 19, title = NULL)

# Extract and print the stress value
stress_value <- nmds_result$stress
print(paste("Stress value:", stress_value))

###Multipattern analysis###
set.seed(1000)
ind= multipatt(com2,cluster=flv$Urban,func = "r",
          duleg = FALSE,
          permutations = 1000)

summary(ind)             
args(multipatt) 
##Famiy-level differences between urbanization level###
plotdat1 =ddply(flv, .(Urban, Site), summarise,
                meanH = mean(Halictidae,na.rm=T),
                ci95H   = sd(Halictidae) / sqrt(length(Halictidae))*1.96)

plotdat1
abplot1=ggplot(plotdat1, aes(x=(Urban), y=meanH)) + 
  geom_boxplot(fill="steelblue",size=1.3, col="black")+
  xlab("Rural-urban gradient")+
  ylab("Halictidae Abundance")+theme_classic();

abplot1 + scale_y_continuous(breaks = c(0, 2, 4, 6, 8, 10)) 






Abplot1=ggplot(flv, aes(x=(Urban), y=Halictidae)) + 
  geom_bar(fill="blue", col="black")+
  xlab("Level of urbanization")+
  ylab(" Global mean (?SE) Halictidae abundance")
Abplot1



abplot1=ggplot(flv, aes(x=(Urban), y=Halictidae, scale_y_continuous(breaks = c(1:5)))) + 
  geom_boxplot(fill="steelblue",size=1.3, col="black")+
  ylab("Halictidae Abundance ? SE")+theme_classic()
abplot+theme(axis.title.x=element_blank(), axis.title.y = element_text(size = 20), axis.text.x = element_text(size=15), axis.text.y = element_text(size=15))
abplot1


Abplot2=ggplot(flv, aes(x=(Urban), y=Syrphidae)) + 
  geom_bar(fill="blue", col="black",
           stat = ("summary"))+
  stat_summary(geom = "errorbar")+
  xlab("Level of urbanization")+
  ylab(" Global mean (?SE) Syrphidae abundance")
Abplot2

Abplot3=ggplot(flv, aes(x=(Urban), y=Bombus)) + 
  geom_bar(fill="blue", col="black",
           stat = ("summary"))+
  stat_summary(geom = "errorbar")+
  xlab("Level of urbanization")+
  ylab(" Global mean (?SE) Bombus abundance")
Abplot3


sessionInfo()
# Load necessary libraries
library(ggplot2)
library(dplyr)

# Create the data frame
data <- data.frame(
  Site = c("Veterans", "Veterans", "Veterans", "Town creek", "Town creek", "Town creek", 
           "Resurrection", "Resurrection", "Resurrection", "Funchess", "Funchess", "Funchess", 
           "CASIC", "CASIC", "CASIC", "Magnolia", "Magnolia", "Magnolia", "280", "280", "280", 
           "Tigertown", "Tigertown", "Tigertown", "Turf unit", "Turf unit", "Turf unit"),
  Tree = c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3),
  Urban = c("R", "R", "R", "R", "R", "R", "R", "R", "R", "U", "U", "U", "U", "U", "U", "U", "U", "U", "S", "S", "S", "S", "S", "S", "S", "S", "S"),
  Halictidae = c(5, 2, 5, 5, 7, 14, 3, 0, 0, 2, 4, 3, 1, 0, 1, 0, 0, 1, 1, 0, 1, 1, 1, 5, 1, 1, 0)
)

# Convert Urban to factor to ensure proper grouping
data$Urban <- factor(data$Urban, levels = c("R", "S", "U"))

# Summarize the data by urbanization level
summary_data <- data %>%
  group_by(Urban) %>%
  summarize(
    mean_Halictidae = mean(Halictidae),
    se_Halictidae = sd(Halictidae) / sqrt(length(Halictidae))
  )

# Print the summarized data to ensure it is correct
print(summary_data)

# Create the barplot
ggplot(summary_data, aes(x = Urban, y = mean_Halictidae, fill = Urban)) +
  geom_bar(stat = "identity", color = "black", fill = "blue") +
  geom_errorbar(aes(ymin = mean_Halictidae - se_Halictidae, ymax = mean_Halictidae + se_Halictidae), width = 0.2) +
  labs(title = "Halictidae Abundance by Urbanization Level",
       x = "Urbanization Level",
       y = "Mean Halictidae Abundance") +
  theme_minimal()

print(flv)


library(dplyr)
library(ggplot2)
library(forcats)
library(grid)
library(patchwork)   # for stacking/aligning



# Read + quick clean
polResidue <- read.csv("data_raw/Tidy_data/Pollen_res.csv")
polResidue$concentration[is.na(polResidue$concentration)] <- 0

polResidue <- polResidue %>%
  mutate(
    year      = as.factor(year),
    timing    = as.factor(timing),
    treatment = factor(treatment, levels = c("Dinotefuran","Imidacloprid"))
  )

# Summary (mean ± SE)
sum_df <- polResidue %>%
  group_by(year, timing, treatment) %>%
  summarise(
    n    = dplyr::n(),
    mean = mean(concentration, na.rm = TRUE),
    se   = sd(concentration, na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  )

# Choose which facet is "top" and "bottom" by year order
yrs <- sort(unique(polResidue$year))
if (length(yrs) < 2) stop("I expected at least two years for two panels.")
top_year    <- yrs[1]
bottom_year <- yrs[2]

pd <- position_dodge(width = 0.75)
base_cols <- c("Imidacloprid" = "#0072B2", "Dinotefuran" = "#E69F00")

# ---- TOP PLOT (e.g., first year) ----
p_top <- ggplot(
  filter(polResidue, year == top_year),
  aes(x = timing, y = concentration, fill = treatment)
) +
  geom_boxplot(position = pd, width = 0.6, outlier.alpha = 0.5) +
  geom_point(
    data = filter(sum_df, year == top_year),
    inherit.aes = FALSE,
    aes(x = timing, y = mean, group = treatment),
    position = pd, shape = 21, size = 2.2, stroke = 0.7, fill = "white"
  ) +
  scale_y_continuous(limits = c(0, 5000), expand = c(0, 0)) +
  scale_fill_manual(values = base_cols, name = NULL) +
  labs(
    title = paste("Year:", top_year),
    x = "Application timing",
    y = "Concentration (ng/g) detected in pollen"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    plot.title = element_text(face = "bold", hjust = 0)
  )

# ---- BOTTOM PLOT (e.g., second year) ----
p_bottom <- ggplot(
  filter(polResidue, year == bottom_year),
  aes(x = timing, y = concentration, fill = treatment)
) +
  geom_boxplot(position = pd, width = 0.6, outlier.alpha = 0.5) +
  
  geom_point(
    data = filter(sum_df, year == bottom_year),
    inherit.aes = FALSE,
    aes(x = timing, y = mean, group = treatment),
    position = pd, shape = 21, size = 2.2, stroke = 0.7, fill = "white"
  ) +
  scale_y_continuous(limits = c(0, 150), expand = c(0, 0)) +
  scale_fill_manual(values = base_cols, name = NULL) +
  labs(
    title = paste("Year:", bottom_year),
    x = "Application timing",
    y = "Concentration (ng/g) detected in pollen"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none",        # hide duplicate legend below
    plot.title = element_text(face = "bold", hjust = 0)
  )

# ---- Stack & align (patchwork) ----
# Keeps the legend from the top plot and aligns widths
final_plot <- p_top / p_bottom +
  plot_layout(heights = c(1, 1))

final_plot

ggsave("polResidue_boxpanels.png", final_plot, width = 7.5, height = 6, dpi = 900)
ggsave("polResidue_boxpanels.pdf", final_plot, device = cairo_pdf, family = "Arial", width = 7, height = 8)

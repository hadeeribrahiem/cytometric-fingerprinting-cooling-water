# ============================================================
# Cytometric fingerprinting of a microbial community (cooling water)
# Self-directed learning project, public tutorial data
# Started: 16 Dec 2026
# Author: Hadeer Ibrahiem
#
# QUESTION
# Can a microbial community be described and compared over time
# using flow cytometry data alone, without sequencing?
#
# AIM
# Follow the Phenoflow tutorial: gate the cells, build a
# cytometric fingerprint per sample, compute diversity (D2) and
# compare samples (PCoA). Then test how sensitive the result is
# to the settings (bandwidth, sample size).
#
# DATA
# Built-in test data in Phenoflow (flowData, cooling water).
#
# HOW TO RUN
# Run from the project folder. The whole script takes a few minutes
# (999 bootstraps). Outputs are saved to results/ (section 8).
#
# ============================================================


## Install the package (run once, then keep these two lines commented out)
#library(devtools)
#devtools::install_github("CMET-UGent/Phenoflow_package")

# Load the package
library("Phenoflow")  # For fingerprinting and diversity
library("flowViz")    # For plotting flow cytometry Data
library("ggplot2")    # For plotting

# Set a fixed seed to ensure reproducible analysis
set.seed(777)

# ===== 1. Load and transform =====
## Load the test data
data(flowData)
# Type of data
class(flowData)
# Check number of samples, and their names
length(flowData)
sampleNames(flowData)
# Check the channels (which columns)
colnames(flowData)
# Look at the actual table of one sample
sample_1 <- exprs(flowData[[1]])
dim(sample_1)  # rows = cells, columns = channels
head(sample_1)
# Check how many cells per sample
fsApply(flowData, nrow)
# Summary of the values (to check them before asinh)
summary(flowData)

## Transform data
# Select phenotypic features of interest and transform parameter (their intensity values)
# Here, we choose the two fluorescent parameters and two scatter parameters in their height format (-H)
# For transparency we store the transformed data in a new object, called "flowData_transformed"
flowData_transformed <- transform(flowData,
                                  `FL1-H`=asinh(`FL1-H`),
                                  `SSC-H`=asinh(`SSC-H`),
                                  `FL3-H`=asinh(`FL3-H`),
                                  `FSC-H`=asinh(`FSC-H`))

# Extracting parameters (the four channels) in a list to be used later in the fingerprinting step
param <- c("FL1-H", "SSC-H", "FL3-H", "FSC-H")
# Remove the original FlowData
remove(flowData)

# ===== 2. Gate =====
# Creating a polygonGate for denoising the dataset (polygon around the dense cell cloud, leaving out the low-green background on the left)
# Define coordinate for gate in sqrcut1 (the gate shape, "the four corners") in format: c(x,x,x,x,y,y,y,y)
# The tutorial gives no derivation for these numbers (they are not computed in code)
sqrcut1 <- matrix(c(8.75,8.75,14,14,3,7.5,14,3),ncol=2, nrow=4)
# Set the colnames of sqrcut1 matrix
colnames(sqrcut1) <- c("FL1-H", "FL3-H")
# Build a gate in the shape of polygon (.gate = the corners of the polygon)
polyGate1 <- polygonGate(.gate = sqrcut1, filterId = "Total Cells")
# Gating quality check on several samples (early, middle, late in the dataset)
# Just drawing a gate, apply the gate will be done by Subset() next.
# stats = T prints the percentage of cells inside the gate; pos = c(0.9, 0.3) sets where the label goes.
gate_plot <- xyplot(`FL3-H`~ `FL1-H`, data = flowData_transformed[c(1, 10, 25, 41)],
                    filter=polyGate1,
                    scales=list(y=list(limits=c(0,14)),
                                x=list(limits=c(6,16))),
                    axis = axis.default, nbin=125, smooth= F,
                    xlab = "FL1-H (green)", ylab = "FL3-H (red)",
                    par.strip.text=list(col="white", font=2, cex=0.7),
                    stats = T,pos = c(0.9, 0.3),   # percentage of cells inside the gate; label position
                    layout = c(2, 2))
print(gate_plot)
# Keep a copy of the ungated data, to compare cell counts
flowData_ungated <- flowData_transformed
# Apply the gate (Keep only the cells inside the polyGate1 in every sample "remove noise and background")
flowData_transformed <- Subset(flowData_transformed, polyGate1)
# Check cells per sample before and after the gate
before <- fsApply(flowData_ungated, nrow)
after <- fsApply(flowData_transformed, nrow)
head(cbind(before, after))

# Extract the metadata from sample names
metadata <- data.frame(do.call(rbind,
                               lapply(strsplit(flowCore::sampleNames(flowData_transformed),
                                               "_"), rbind)))
# Set the column names
colnames(metadata) <- c("Cycle_nr", "Location", "day", "timepoint", "Staining",
                        "Reactor_phase", "replicate")
# Day comes from the file names as text; convert to a number once (needed for cut() and for plotting days in order)
metadata$day <- as.numeric(as.character(metadata$day))
# Check the metadata
dim(metadata)  # 41 rows, 7 Col
head(metadata)
# Check how many samples per phase
table(metadata$Reactor_phase) # 41 samples: 20 operation, 7 shutdown, 5 start, 5 postcycle, 4 precycle.
table(metadata$Reactor_phase, metadata$day) # phases as rows and days as columns, with counts in each cell.

# ===== 3. Normalize =====
# Normalize the phenotypic intensity values of each cell (0-1 range) based on max FL1-H intensity value
# Estimate the highest green value found in any cell (of each channel) of any samples
channel_max <- fsApply(x= flowData_transformed,
                       FUN = function(x) apply(x, 2, max),  # 2 means col, 1 means rows
                       use.exprs = T)  # rows = samples (41), columns = channels.

# One global number = the highest FL1-H value across ALL samples.
maxval <- max(channel_max[,"FL1-H"])  # column chosen by name (safer than a column number)

# Creating a function to divide any input by maxval
mytrans <- function(x) x/maxval

# Normalization (each of the four channels is replaced by its value divided by maxval)
flowData_transformed <- transform(flowData_transformed,
                                  `FL1-H` = mytrans(`FL1-H`),
                                  `FL3-H` = mytrans(`FL3-H`),
                                  `SSC-H` = mytrans(`SSC-H`),
                                  `FSC-H` = mytrans(`FSC-H`))

# Check the results of the normalization
# Highest value of each channel in each sample, after normalization (one row per sample)
channel_max_after <- fsApply(x = flowData_transformed,
                             FUN = function(x) apply(x, 2, max), use.exprs = TRUE)
# Highest FL1-H value across ALL samples
max(channel_max_after[, "FL1-H"])  # should print 1

# ===== 4. Fingerprints =====
# Check the cell counts first (the key number is the smallest sample)
cells_counts <- fsApply(flowData_transformed, nrow)
summary(cells_counts)    # Min = 9143

# Compute the fingerprint without resampling
fbasis <- flowBasis(flowData_transformed, param, nbin=128,
                    bw = 0.01, normalize = function(x) x)
# Look at the results
class(fbasis)

# Resampling (FCS_resample) is NOT applied here in the main run.
# Smallest sample after gating: 9,143 cells; median: ~29,000.
# Resampling all samples down to 9,143 would discard cells from the larger samples.
# The tutorial suggests >= 10,000 cells for a stable estimate, and
# 1,000 is enough for the mean D2.
# The smallest sample (9,143) is slightly below 10,000,
# so section 7b tests whether the number of cells matters.


# ===== 5. Alpha diversity (D2) =====
# Calculate diversity from normalized fingerprints (it reads each sample's fingerprint and computes its diversity)
# d = rounding factor: it removes tiny, meaningless density values from the fingerprint, so trends and comparisons stay the same
# R = number of bootstraps: the data are resampled R times, a diversity is computed each time,
#     and the spread of those values is the error (sd.D2)
diversity_fbasis <- Diversity(fbasis, plot = F,
                              d= 3,     # rounding factor
                              R = 999)  # number of bootstraps

# Check before plotting: the plot takes day and reactor phase from `metadata` and D2 from `diversity_fbasis`, and matches them by row position.
# This is only correct if both tables have the same samples in the same order.
all(diversity_fbasis$Sample_name == flowCore::sampleNames(flowData_transformed)) #TRUE

# Plotting
alpha_diversity_plot <- ggplot(data = diversity_fbasis,
                               aes(x = as.numeric(as.character(metadata$day)),
                                   y = D2, color = metadata$Reactor_phase))+
  geom_point(size = 8, alpha = 0.7)+
  geom_line()+
  scale_color_manual(values = c("#a65628", "red", "#ffae19", "#4daf4a",
                                "#1919ff", "darkorchid3", "magenta"))+
  theme_bw()+
  labs(color = "Reactor phase",
       y = "Phenotypic diversity (D2)",
       x = "Days")+
  geom_errorbar(aes(ymin=D2-sd.D2, ymax=D2+sd.D2), width=0.05,
                color="black")
print(alpha_diversity_plot)

# Get the exact numbers of D2
# Create one table combine the columns of metadata (day, phase, ..) and the diversity values (D2, sd.D2, ...)
results <- cbind(metadata, diversity_fbasis)
# Calculate mean D2 for each reactor phase, rounded to a whole number
# Split the table into groups and compute the mean D2 of each group
# (D2 ~ Reactor_phase: take the D2 column and split it by the phase column)
aggregate(D2 ~ Reactor_phase, data = results, function(x) round(mean(x)))


# ===== 6. Beta diversity (PCoA) =====
# Beta diversity assessment of fingerprint (computes the distances between all the fingerprints, then the PCoA map)
beta_div <- beta_div_fcm(fbasis, ord.type = "PCoA")

# PCoA coloured by reactor phase
pcoa_phase <- plot_beta_fcm(beta_div, color = metadata$Reactor_phase,
                            labels = "Reactor phase") +
  theme_bw() + # give white background
  geom_point(size = 8, alpha = 0.5)
print(pcoa_phase)
# Observation (Axis 1: 36%, Axis 2: 12.5%): precycle samples form a tight cluster; start samples are widely spread;
# operation samples fall into a left and a right group; shutdown and postcycle samples are split between left and right.
# Phases do not separate cleanly. Visual impression only, no statistical test.

# Extra exploration
## PCoA coloured by day range
# Question: does time explain the main axes of the ordination?
# Split days into 5 groups; "(a,b]" = more than a, up to and including b (so day 0 is in the first group, with precycle)
day_group <- cut(metadata$day, breaks = c(-8, 0, 7, 14, 21, 27))
# Check the 5 group labels that cut() made
levels(day_group)
# Plotting
pcoa_day <- plot_beta_fcm(beta_div, color = day_group, labels = "Day group") +
  theme_bw() +
  geom_point(size = 8, alpha = 0.5)
print(pcoa_day)
# Observation: Axis 2 appears to follow time (earlier days lower, later days higher).
# Axis 1 separates a left and a right group containing all day ranges.

## PCoA coloured by time point
# plot_beta_fcm has 7 built-in colours but timepoint has 8 values, so group it.
timepoint_group <- ifelse(metadata$timepoint == "A", "A (daily)", "other time points")
pcoa_timepoint <- plot_beta_fcm(beta_div, color = as.factor(timepoint_group),
                                labels = "Time point") +
  theme_bw() +
  geom_point(size = 8, alpha = 0.5)
print(pcoa_timepoint)
# Observation: both groups occur on the left and the right of Axis 1,
# so time point does not explain the left-right split. Cause not investigated.

# ===== 7. Sensitivity analysis  =====
## 7a. Effect of the kernel bandwidth on D2
# Question: does the choice of bandwidth (how much each fingerprint is smoothed) change the D2 pattern over time?
# Create a vector of the bw_values
bw_values <- c(0.005, 0.01, 0.02, 0.04) # the tutorial's value is 0.01

# Create an empty list to collect the results
sens <- list()

for (b in bw_values) {
  # fingerprint with this bandwidth
  fb <- flowBasis(flowData_transformed, param, nbin = 128,
                  bw = b, normalize = function(x) x)
  # diversity (few bootstraps: only the D2 values themselves are needed here)
  dv <- Diversity(fb, d = 3, plot = FALSE, R = 20)
  # keep day, phase and D2 for this bandwidth
  sens[[as.character(b)]] <- data.frame(bw = b,
                                        day = metadata$day,
                                        phase = metadata$Reactor_phase,
                                        D2 = dv$D2)
}

# Stack the four results into one table
sens_all <- do.call(rbind, sens)

## Comparing them
# Plotting D2 over time, one panel per bandwidth (free y-axis, since the scale changes)
sens_plot <- ggplot(sens_all, aes(x = day, y = D2, color = phase)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_line() +
  facet_wrap(~ bw, scales = "free_y", labeller = label_both) +
  theme_bw() +
  labs(x = "Days", y = "Phenotypic diversity (D2)", color = "Reactor phase")
print(sens_plot)
# Observation: the D2 pattern over time is the same at all four bandwidths
# (dip at days 2-3, rise to a peak around days 12-14, sharp fall at days 15-18, low during shutdown and postcycle);
# only the absolute D2 scale changes (it increases with bw).


# Check if the samples keep the same ranking ( using "spearman") across bandwidths
# Create a table that contain D2 of every sample at every bandwidths
d2_by_bw <- sapply(sens, function(d) d$D2)          # 41 samples x 4 bandwidths
# Compare every column with every other column
round(cor(d2_by_bw, method = "spearman"), 2)
# Observation: all the spearman correlations are 0.90 or higher (0.90-0.99, lowest between bw = 0.005 and 0.04),
# so the samples keep nearly the same order of D2 across bandwidths.


## 7b. Sensitivity: number of cells per sample
# Question: is D2 driven by how many cells were measured in each sample?
# Check the correlation between cell count and D2
# Count how many cells each sample has left after gating, and store the counts as a plain vector
cells_vec <- as.numeric(fsApply(flowData_transformed, nrow))
# Spearman correlation between cell count and D2 (negative = samples with more cells tend to have lower D2)
cor(cells_vec, diversity_fbasis$D2, method = "spearman") # about -0.46

## Resampling test: give every sample the same number of cells
set.seed(777)

# randomly draw cells (with replacement) until every sample has as many cells as the smallest one (9,143);
# stored as a new object, so flowData_transformed is not changed
flowData_resampled <- FCS_resample(flowData_transformed, replace = TRUE)  # by default: down to the smallest sample
# Check the length of resampled data
length(flowData_resampled)               # 41 (no samples dropped)

## Same fingerprint and diversity settings as the main analysis
# Build fingerprint of the resampled data
fb_resampled <- flowBasis(flowData_resampled, param, nbin = 128,
                          bw = 0.01, normalize = function(x) x)
# Compute D2 for each resampled fingerprint
div_resampled <- Diversity(fb_resampled, d = 3, plot = FALSE, R = 999)

## Do the samples keep the same order of D2 after resampling?
# Spearman correlation between the original and resampled D2 of all the samples (41)
cor(diversity_fbasis$D2, div_resampled$D2, method = "spearman")  # about 0.98

## Original vs resampled D2, one dot per sample (dashed line = identical values)
# Create a table with one row per sample (its original D2, its resampled D2) and its reactor phase (used for colour);
# assumes both diversity tables list the samples in the same order as `metadata`
resamp_df <- data.frame(original = diversity_fbasis$D2,
                        resampled = div_resampled$D2,
                        phase = metadata$Reactor_phase)

# Plotting original D2 on x, resampled D2 on y, dots coloured by phase
resamp_plot <- ggplot(resamp_df, aes(x = original, y = resampled, color = phase)) +
  geom_point(size = 3, alpha = 0.8) +                              # one slightly transparent dot per sample
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +     # dashed line y = x: dots on it were unchanged by resampling
  theme_bw() +                                                     # white background
  labs(x = "D2 (all cells)", y = "D2 (resampled to equal size)",   # axis labels
       color = "Reactor phase")                                    # legend title
print(resamp_plot)


# ===== 8. Save outputs =====
# Create the folders (does nothing if they already exist; run from the project folder)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Save the figures
ggsave("results/figures/D2_by_day.png", alpha_diversity_plot, width = 8, height = 4.5, dpi = 200)
ggsave("results/figures/PCoA_by_phase.png", pcoa_phase, width = 8, height = 4.5, dpi = 200)
ggsave("results/figures/PCoA_by_day_group.png", pcoa_day, width = 8, height = 4.5, dpi = 200)
ggsave("results/figures/PCoA_by_timepoint.png", pcoa_timepoint, width = 8, height = 4.5, dpi = 200)
ggsave("results/figures/sensitivity_bandwidth.png", sens_plot, width = 9, height = 5, dpi = 200)
ggsave("results/figures/sensitivity_sample_size.png", resamp_plot, width = 7, height = 5, dpi = 200)

# Save the tables (D2 per sample with metadata; D2 per bandwidth)
write.csv(results, "results/tables/diversity_metrics.csv", row.names = FALSE)
write.csv(sens_all, "results/tables/sensitivity_bandwidth.csv", row.names = FALSE)

# Save R and package versions
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
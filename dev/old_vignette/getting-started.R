## ----include = FALSE------------------------------------------------------------------------------
options(width = 100)
knitr::opts_chunk$set(
    collapse = TRUE,
    comment = "#>",
    eval = TRUE,
    fig.width = 8,
    fig.height = 5,
    out.width = "90%",
    dpi = 150,
    message = FALSE
)

## ----eval = FALSE---------------------------------------------------------------------------------
# # install.packages("devtools")
# devtools::install_github("vlyubchich/rarefun")

## -------------------------------------------------------------------------------------------------
# Load the package
library(rarefun)

# Load packages for data manipulation
library(dplyr)

# Load packages for plotting
library(ggplot2)
theme_set(theme_minimal())
library(patchwork)

## -------------------------------------------------------------------------------------------------
par(mfrow = c(1, 2))
plot(BJsales, 
     ylab = "BJsales", 
     xlab = "Time", 
     las = 1)
grid()
plot(BJsales.lead, 
     ylab = "BJsales.lead", 
     xlab = "Time", 
     las = 1)
grid()
par(mfrow = c(1, 1))

## -------------------------------------------------------------------------------------------------
# Set seed for reproducibility
set.seed(123)

# Detect anomalies in BJsales
res_sales <- rare_residuals(BJsales, 
                            loess_args = list(span = 0.1),
                            iforest_args = list(ntrees = 100))

# Detect anomalies in BJsales.lead
res_lead <- rare_residuals(BJsales.lead, 
                           loess_args = list(span = 0.1),
                           iforest_args = list(ntrees = 100))

## -------------------------------------------------------------------------------------------------
# Visualize time series and anomalies for BJsales
p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_iforest),
               aes(x = time, y = value), color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with isolation forest",
         x = "Time", y = "BJsales")

# Visualize time series and anomalies for BJsales.lead
p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_iforest),
               aes(x = time, y = value), color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with isolation forest",
         x = "Time", y = "BJsales.lead")

# Combine plots
print(p1 + p2 + plot_layout(ncol = 1, axes = "collect"))

## -------------------------------------------------------------------------------------------------
res0 <- mcc(res_sales$data$is_anomaly_iforest, 
            res_lead$data$is_anomaly_iforest,
            positive_class = "TRUE",
            ts = TRUE)
res0$mcc_bootstrap_pv
res0$chi_square_test$p.value

## -------------------------------------------------------------------------------------------------
mcc(res_sales$data$is_anomaly_iforest, 
    dplyr::lag(res_lead$data$is_anomaly_iforest, 3),
    positive_class = "TRUE",
    ts = TRUE)

## -------------------------------------------------------------------------------------------------
res_lead$data %>% 
    filter(is_anomaly_iforest) %>%
    mutate(type = ifelse(residual > 0, "positive", "negative")) %>%
    select(time, value, type)

## -------------------------------------------------------------------------------------------------
# Visualize time series and anomalies for BJsales
p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_dbscan),
               aes(x = time, y = value), color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with DBSCAN",
         x = "Time", y = "BJsales")

# Visualize time series and anomalies for BJsales.lead
p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_dbscan),
               aes(x = time, y = value), color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with DBSCAN",
         x = "Time", y = "BJsales.lead")

# Combine plots
print(p1 + p2 + plot_layout(ncol = 1, axes = "collect"))

## -------------------------------------------------------------------------------------------------
thresholds <- seq(0.4, 0.9, by = 0.1)
results_list <- sapply(thresholds, function(thresh)
    sum(res_sales$data$score_iforest > thresh)
)
names(results_list) <- paste0("Threshold_", thresholds)
results_list

## -------------------------------------------------------------------------------------------------
# Visualize trend for BJsales
p1 <- ggplot(res_sales$data, aes(x = time, y = value - residual)) +
    geom_line() +
    labs(title = "BJsales trend",
         x = "Time", y = "BJsales")

# Visualize residuals for BJsales
p2 <- ggplot(res_sales$data, aes(x = time, y = residual)) +
    geom_line() +
    labs(title = "BJsales trend residuals",
         x = "Time", y = "BJsales")

# Combine plots
print(p1 + p2 + plot_layout(ncol = 1, axes = "collect"))

## -------------------------------------------------------------------------------------------------
# Load the Annapolis dataset
data(Annapolis)

# Quick summaries
head(Annapolis)
summary(Annapolis)

## -------------------------------------------------------------------------------------------------
ggplot(Annapolis, aes(x = date, y = tmax)) +
    geom_line(color = "gray50", linewidth = 0.3) +
    labs(x = "Date", y = "Maximum temperature (°C)")

## -------------------------------------------------------------------------------------------------
# Convert to ts object (frequency = 365 for daily data)
tmax_ts <- ts(Annapolis$tmax, 
              start = c(1995, 1, 1), 
              frequency = 365)

# Set seed for reproducibility
set.seed(456)

# Detect anomalies in monthly temperature
res_tmax <- rare_residuals(tmax_ts, 
                           seasonal = TRUE, 
                           period = frequency(tmax_ts),
                           stl_args = list(l.window = 365 * 2 + 1),
                           method = "iforest",
                           iforest_args = list(ntrees = 100, threshold = 0.6))

## -------------------------------------------------------------------------------------------------
res_tmax$data %>%
  mutate(type = ifelse(residual > 0, "positive", "negative")) %>%
  ggplot(aes(x = time, y = value)) +
  geom_line(color = "gray50") +
  geom_point(data = . %>% filter(is_anomaly_iforest),
             aes(x = time, y = value, color = type), size = 2) +
  labs(x = "Date", y = "Temperature (°C)",
       color = "Anomaly type") +
  scale_color_manual(values = c("positive" = "tomato", "negative" = "cornflowerblue"))

## -------------------------------------------------------------------------------------------------
# Extract anomalous months
anomalous_tmax <- res_tmax$data %>%
  # Replace time with the Date format (instead of decimal year)
  mutate(time = Annapolis$date) %>%
  filter(is_anomaly_iforest) %>%
  mutate(type = ifelse(residual > 0, "positive", "negative")) %>%
  select(time, value, residual, type)

head(anomalous_tmax, 10)

## -------------------------------------------------------------------------------------------------
# Create a data frame with STL components
p1 <- ggplot(res_tmax$data, aes(x = time, y = value - residual)) +
    geom_line() +
    labs(title = "Trend + Seasonal components",
         x = "Year", y = "Temperature (°C)")

p2 <- ggplot(res_tmax$data, aes(x = time, y = residual)) +
    geom_line() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    labs(title = "Residuals after STL",
         x = "Date", y = "Residual (°C)")

print(p1 + p2 + plot_layout(ncol = 1, axes = "collect"))

## -------------------------------------------------------------------------------------------------


## -------------------------------------------------------------------------------------------------
# Calculate long-term monthly climatology
monthly_clim <- Annapolis %>%
    mutate(month = as.integer(format(date, "%m"))) %>%
    group_by(month) %>%
    summarize(tmax_clim = mean(tmax, na.rm = TRUE),
              .groups = "drop")

# Calculate anomalies for each day
Annapolis_anom <- Annapolis %>%
    mutate(month = as.integer(format(date, "%m")),
           year = as.integer(format(date, "%Y"))) %>%
    left_join(monthly_clim, by = "month") %>%
    mutate(tmax_anomaly = tmax - tmax_clim)

# Calculate annual mean anomalies
annual_anom <- Annapolis_anom %>%
    group_by(year) %>%
    summarize(mean_anomaly = mean(tmax_anomaly, na.rm = TRUE),
              .groups = "drop")

## -------------------------------------------------------------------------------------------------
ggplot(annual_anom, aes(x = year, y = mean_anomaly)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = TRUE, color = "red", linewidth = 0.5) +
    labs(title = "Annual temperature anomalies with trend",
         x = "Year", y = "Temperature anomaly (°C)")

## -------------------------------------------------------------------------------------------------
# Calculate seasonal anomalies
seasonal_anom <- Annapolis_anom %>%
    mutate(season = case_when(
        month %in% c(12, 1, 2) ~ "Winter",
        month %in% c(3, 4, 5) ~ "Spring",
        month %in% c(6, 7, 8) ~ "Summer",
        month %in% c(9, 10, 11) ~ "Fall"
    )) %>%
    group_by(year, season) %>%
    summarize(mean_anomaly = mean(tmax_anomaly, na.rm = TRUE),
              .groups = "drop")

# Visualize seasonal anomalies
ggplot(seasonal_anom, aes(x = year, y = mean_anomaly, color = season)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.5) +
    facet_wrap(~season, ncol = 2) +
    labs(title = "Seasonal temperature anomalies",
         x = "Year", y = "Temperature anomaly (°C)",
         color = "Season") +
    theme(legend.position = "none")

## -------------------------------------------------------------------------------------------------
# Detect heatwaves using default settings
# (90th percentile threshold, 5-day minimum duration)
hw <- rare_heatwaves(Annapolis, 
                     date_col = "date", 
                     value_col = "tmax",
                     climatology_period = c("1995-01-01", "2024-12-30"),
                     pctile = 90,
                     min_duration = 5)

# Summary of detected events
cat("Number of heatwaves detected:", nrow(hw$events), "\n")

## -------------------------------------------------------------------------------------------------
# Display information about detected heatwaves
if (nrow(hw$events) > 0) {
    hw$events %>%
        select(event_no, date_start, date_end, duration, 
               intensity_max, intensity_cumulative) %>%
        head(10)
}

## -------------------------------------------------------------------------------------------------
# Plot the last 3 years for clarity
hw$data %>% 
    filter(date >= as.Date("2022-01-01")) %>% 
    ggplot(aes(x = date, y = tmax)) +
    heatwaveR::geom_flame(aes(y2 = thresh), n = 5, fill = "salmon") +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    labs(x = "Date", y = "Temperature (°C)")

## -------------------------------------------------------------------------------------------------
# Detect cold spells (below 10th percentile for 5+ days)
cs <- rare_heatwaves(Annapolis, 
                     date_col = "date", 
                     value_col = "tmax",
                     climatology_period = c("1995-01-01", "2024-12-30"),
                     pctile = 10,
                     min_duration = 5,
                     cold_spells = TRUE)

# Summary of detected cold-spells
cat("Number of cold spell events detected:", nrow(cs$events), "\n")

# Display the first few cold spells
if (nrow(cs$events) > 0) {
    cs$events %>%
        select(event_no, date_start, date_end, duration, 
               intensity_max, intensity_cumulative) %>%
        head(10)
}

## -------------------------------------------------------------------------------------------------
# Plot the last 3 years for clarity
cs$data %>% 
    filter(date >= as.Date("2022-01-01")) %>% 
    ggplot(aes(x = date, y = tmax)) +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    geom_ribbon(data = cs$data %>% filter(date >= as.Date("2022-01-01"), event),
        aes(x = date, ymin = tmax, ymax = thresh), fill = "cornflowerblue", color = NA) +
    labs(x = "Date", y = "Temperature (°C)")

## -------------------------------------------------------------------------------------------------
x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_iforest(x, ntrees = 100)

## -------------------------------------------------------------------------------------------------
table(res_diffsales$is_anomaly)

## -------------------------------------------------------------------------------------------------
time(diff(BJsales))[res_diffsales$is_anomaly] 

## -------------------------------------------------------------------------------------------------
x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_iforest(x, ntrees = 100)
table(res_diffsales2$is_anomaly)

## -------------------------------------------------------------------------------------------------
x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_dbscan(x)

## -------------------------------------------------------------------------------------------------
table(res_diffsales$is_anomaly)

## -------------------------------------------------------------------------------------------------
time(diff(BJsales))[res_diffsales$is_anomaly] 

## -------------------------------------------------------------------------------------------------
x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_dbscan(x)
table(res_diffsales2$is_anomaly)

## -------------------------------------------------------------------------------------------------
x %>% 
  as.data.frame() %>% 
  mutate(cluster = res_diffsales2$cluster) %>%
  ggplot(aes(x = `diff(BJsales)`, 
             y = `diff(BJsales.lead)`, 
             color = as.factor(cluster))) +
  geom_point(size = 2) +
  labs(color = "Cluster")

## -------------------------------------------------------------------------------------------------
# Perform PCA on mtcars dataset
pca_result <- prcomp(mtcars, scale. = TRUE)

# Extract variance explained by each component
variance_explained <- pca_result$sdev^2
pc_number <- seq_along(variance_explained)

# Find the knee point coordinates
(knee <- kneedle(pc_number, variance_explained))

# The x-value is the optimal number of components
n_components <- knee["x"]

## -------------------------------------------------------------------------------------------------
# Visualize scree plot with knee point
plot(pc_number, variance_explained, type = "b", lwd = 2,
     xlab = "Principal component",
     ylab = "Variance explained",
     las = 1)
grid()
points(knee["x"], knee["y"], col = "red", pch = 19, cex = 1.5)
legend("topright", 
       legend = paste("Knee at PC", n_components),
       col = "red", pch = 19)

## ----spatial-example------------------------------------------------------------------------------
# Create two sets of spatial points, with sample sizes n1 and n2
n1 <- 50
n2 <- 30

set.seed(123)
pointsA <- data.frame(
    lon = runif(n1, -80, -70),
    lat = runif(n1, 35, 40),
    id = paste0("A_", 1:n1)
)
pointsB <- data.frame(
    lon = runif(n2, -80, -70),
    lat = runif(n2, 35, 40),
    id = paste0("B_", 1:n2)
)

# Match points within the distance threshold 50 km
matches <- match_spatial_points(pointsA, pointsB, max_dist = 50000)
head(matches)

## -------------------------------------------------------------------------------------------------
nrow(matches) == nrow(pointsA)

## ----eval = FALSE---------------------------------------------------------------------------------
# ?rare_iforest
# ?rare_dbscan
# ?rare_residuals
# # etc.


source('script.R')
library(ggplot2)
library(tidyr)
library(dplyr)

# hist.csv contains 5 years worth of data (24 oct 19 - 24 oct 24)
# now = 1 aug 24
USDTWC = read.csv('hist_data.csv', header = TRUE)
USDTWC = USDTWC[USDTWC$Date>='2022-10-24 00:00:00+00:0',] 
# Identify dates where some underlying data is missing
na_rows = apply(USDTWC, 1, function(row) any(is.na(row)))
# Only get dates beyond 1 Aug 2024 (which we will be testing on)
dates = USDTWC$Date[na_rows & USDTWC$Date>='2024-08-01 00:00:00+00:0'] 
print(paste("Dates with missing data:", dates))
# These dates are 1 Aug 2024 and 2 Sep 2024

USDTWC = na.omit(USDTWC)

# Historical data keep rows before 1 Aug 2024
USDTWC_hist = USDTWC[USDTWC$Date<'2024-08-01 00:00:00+00:0',]
dt=1/252
USDTWCprices = as.matrix(sapply(USDTWC_hist[, 2:4], as.numeric))

# Risk-free rate for back testing (deterministic r)
r_values_data = read.csv('r_values.csv', header = FALSE)
r_values = r_values_data[[2]]
r_values = r_values/100

# Next day initial price data for SPX, STOXX50E, and SSMI
USDTWC_next = USDTWC[USDTWC$Date>='2024-08-01 00:00:00+00:0',]
USDTWC_next = as.matrix(sapply(USDTWC_next[, 2:4], as.numeric))
days = nrow(USDTWC_next)

n0=nrow(USDTWCprices)
USDTWClogprices<-log(USDTWCprices)
USDTWClogreturns<-USDTWClogprices[2:n0,]-USDTWClogprices[1:(n0-1),]
v=apply(USDTWClogreturns,2,mean)/dt
Sigma=cov(USDTWClogreturns)/dt # big sigma

# ========== Note Path function for RISK NEUTRAL VALUATION ============
print("Generating Note Paths for RISK NEUTRAL VALUATION")

# Last day of historical data in hist_csv is 1 August 2024
# We want to simulate note values from 1 August 2024 to 24 October 2024

# Define simulation parameters
tDay = (days) / 252  # Time period in years (based on non_na rows in USDTWC_next)
Nsim = 100  # Total number of simulations

# Simulate note value paths
print("Simulating note value paths without variance reduction")
no_vrt = simulate_note_path(tDay, dt, 'no', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
no_vrt_path = no_vrt$note_value_path
no_vrt_var = no_vrt$var/Nsim

print("Simulating note value paths with antithetic variate variance reduction")
av = simulate_note_path(tDay, dt, 'AV', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
av_path = av$note_value_path
av_var = av$var/Nsim

print("Simulating note value paths with control variate variance reduction")
cv = simulate_note_path(tDay, dt, 'CV', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
cv_path = cv$note_value_path
cv_var = cv$var/(Nsim/2)

print("Simulating note value paths with Empirical Martingale Correction on no variance reduction")
emc = simulate_note_path(tDay, dt, 'EMC', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
emc_path = emc$note_value_path
emc_var = emc$var/Nsim

print("Simulating note value paths with Empirical Martingale Correction on antithetic variate variance reduction")
eav = simulate_note_path(tDay, dt, 'EAV', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
eav_path = eav$note_value_path
eav_var = eav$var/Nsim

print("Simulating note value path with Empirical Martingale Correction on control variate variance reduction")
ecv = simulate_note_path(tDay, dt, 'ECV', Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values)
ecv_path = ecv$note_value_path
ecv_var = ecv$var/(Nsim/2)

# Read product price data from CSV file
pdt = read.csv('product_price.csv', header = FALSE)
colnames(pdt) = c("Date", "Price")
pdt$Date <- as.Date(pdt$Date, format = "%d/%m/%Y")
# # Only keep rows between 1 Aug 2024 and 24 Oct 2024
pdt = pdt[pdt$Date>='2024-08-01',]
# Remove 1 Aug 2024 and 2 Sep 2024 from product price data 
pdt = pdt[pdt$Date!='2024-08-01' & pdt$Date!='2024-09-02',]


# ==========COMPUTE RMSE VALUES BETWEEN PATHS AND ACTUAL ============
# compute RMSE between cv_path and pdt
cv_rmse = sqrt(mean((cv_path - pdt$Price)^2))
# compute RMSE between av_path and pdt
av_rmse = sqrt(mean((av_path - pdt$Price)^2))
# compute RMSE between no_vrt_path and pdt
no_vrt_rmse = sqrt(mean((no_vrt_path - pdt$Price)^2))
# compute RMSE between emc_path and pdt
emc_rmse = sqrt(mean((emc_path - pdt$Price)^2))
# compute RMSE between eav_path and pdt
eav_rmse = sqrt(mean((eav_path - pdt$Price)^2))
# compute RMSE between ecv_path and pdt
ecv_rmse = sqrt(mean((ecv_path - pdt$Price)^2))
# rank the paths in terms of RMSE
rmse_list = c(av_rmse, no_vrt_rmse, emc_rmse, cv_rmse, eav_rmse, ecv_rmse)
rmse_list.col = c("AV", "No Variance Reduction", "EMC", "CV", "EAV", "ECV")
ranked_paths = rmse_list.col[order(rmse_list)]
for (i in 1:length(ranked_paths)) {
  rmse_value <- rmse_list[which(rmse_list.col == ranked_paths[i])]
  formatted_rmse <- sprintf("%.2f", rmse_value)
  print(paste("Rank", i, ":", ranked_paths[i], "RMSE:", formatted_rmse))
}

# ========== PRINT FINAL VALUE OF BEST PATH ============
# Print final value of best path
best_path = ranked_paths[1]
final_value = switch(best_path,
                     "AV" = av_path[length(av_path)],
                     "No Variance Reduction" = no_vrt_path[length(no_vrt_path)],
                     "EMC" = emc_path[length(emc_path)],
                     "CV" = cv_path[length(cv_path)],
                     "EAV" = eav_path[length(eav_path)],
                     "ECV" = ecv_path[length(ecv_path)])
formatted_final_value <- sprintf("%.2f", final_value)
print(paste("Final value of best path (", best_path, "):", formatted_final_value))

# ========== PLOT VARIANCE OF DIFFERENT PATHS ============
# Create a data frame with the necessary data
start_date <- as.Date("2024-08-01")
dates <- seq(start_date, by = "day", length.out = (tDay / dt))

var_data <- data.frame(
  Date = dates,
  NoVR = no_vrt_var,
  AV = av_var,
  EMC = emc_var,
  CV = cv_var,
  EAV = eav_var,
  ECV = ecv_var
)

# Reshape the data frame to long format for easier plotting with ggplot2
var_data_long <- var_data %>%
  pivot_longer(cols = -Date, names_to = "Path", values_to = "Variance")

# Create the plot using ggplot2
ggplot(var_data_long, aes(x = Date, y = Variance, color = Path)) +
  geom_line(alpha = 0.8) +
  labs(title = "Variance of Note Price Paths",
       x = "Date",
       y = "Variance") +
  scale_color_manual(values = c(
    "NoVR" = "blue", 
    "AV" = "green", 
    "CV" = "black", 
    "EMC" = "purple", 
    "EAV" = "#fff541", 
    "ECV" = "#00b3ff"
  )) +
  theme_minimal()

# Save the plot as a PNG file
ggsave("note_price_variance.png")

# ========== COMPUTE MEAN VARIANCE OF VARIATES  =============
# Compute mean variance of each variance reduction technique
no_vrt_mean_var = mean(no_vrt_var)
av_mean_var = mean(av_var)
cv_mean_var = mean(cv_var)
emc_mean_var = mean(emc_var)
eav_mean_var = mean(eav_var)
ecv_mean_var = mean(ecv_var)
# Identify path with least variance
mean_var_list = c(av_mean_var, no_vrt_mean_var, emc_mean_var, cv_mean_var, eav_mean_var, ecv_mean_var)
mean_var_list.col = c("AV", "No Variance Reduction", "EMC", "CV", "EAV", "ECV")
# Rank variance reduction techniques based on variance
ranked_var_paths = mean_var_list.col[order(mean_var_list)]
for (i in 1:length(ranked_var_paths)) {
  mean_var_value <- mean_var_list[which(mean_var_list.col == ranked_var_paths[i])]
  formatted_mean_var <- sprintf("%.5f", mean_var_value)
  print(paste("Rank", i, ":", ranked_var_paths[i], "Mean Variance:", formatted_mean_var))
}

# ========== PLOT PATHS AND PRODUCT PRICE ============
# Create a data frame with the necessary data

start_date <- as.Date("2024-08-01")

data = data.frame(
  Date = seq(start_date, by = "day", length.out = (tDay / dt)),
  NoVR = no_vrt_path,
  AV = av_path,
  EMC = emc_path,
  CV = cv_path,
  EAV = eav_path,
  ECV = ecv_path,
  ProductPrice = pdt$Price
)

# Create the plot using ggplot2
ggplot(data, aes(x = Date)) +
  geom_line(aes(y = NoVR, color = "No Variance Reduction Path"), alpha = 0.8) +
  geom_line(aes(y = AV, color = "Antithetic Variate Path"), alpha = 0.8) +
  geom_line(aes(y = CV, color = "Control Variate Path"), alpha = 0.8) +
  geom_line(aes(y = EMC, color = "Empirical Martingale Path on MC"), alpha = 0.8) +
  geom_line(aes(y = EAV, color = "Empirical Martingale Path on AV"), alpha = 0.8) +
  geom_line(aes(y = ECV, color = "Empirical Martingale Path on CV"), alpha = 0.8) +
  geom_line(aes(y = ProductPrice, color = "Product Price"), alpha = 1) +
  labs(title = "Note Price Paths",
       x = "Date",
       y = "Value") +
  scale_color_manual(values = c("Product Price" = "red", "No Variance Reduction Path" = "blue", "Control Variate Path" = "black" ,"Antithetic Variate Path" = "green", "Empirical Martingale Path on MC" = "purple", "Empirical Martingale Path on AV"= "#fff541", "Empirical Martingale Path on CV"="#00b3ff")) +
  theme_minimal() 

# Save the plot as a PNG file
ggsave("note_price_paths.png")



# single plot with multiple panels

data_long <- data %>%
  pivot_longer(cols = c(NoVR, AV, CV, EMC, EAV, ECV), 
               names_to = "Path", 
               values_to = "Value") %>%
  mutate(PathLabel = case_when(
    Path == "NoVR" ~ "No Variance Reduction Path",
    Path == "AV" ~ "Antithetic Variate Path",
    Path == "CV" ~ "Control Variate Path",
    Path == "EMC" ~ "Empirical Martingale Path on MC",
    Path == "EAV" ~ "Empirical Martingale Path on AV",
    Path == "ECV" ~ "Empirical Martingale Path on CV"
  ))

ggplot(data_long, aes(x = Date)) +
  geom_line(aes(y = ProductPrice, color = "Product Price"), alpha = 1) +
  geom_line(aes(y = Value, color = PathLabel), alpha = 0.8) +
  labs(title = "Product Price vs Various Paths",
       x = "Date",
       y = "Value") +
  scale_color_manual(values = c("Product Price" = "red", 
                                "No Variance Reduction Path" = "blue",
                                "Control Variate Path" = "black",
                                "Antithetic Variate Path" = "green",
                                "Empirical Martingale Path on MC" = "purple",
                                "Empirical Martingale Path on AV" = "#fff541",
                                "Empirical Martingale Path on CV" = "#00b3ff")) +
  theme_minimal() +
  facet_wrap(~ PathLabel, ncol = 2)

ggsave("product_price_vs_all_paths.png", width = 12, height = 8)




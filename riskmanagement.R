source("script.R")
library(ggplot2)

# hist.csv contains 5 years worth of data (24 oct 19 - 24 oct 24)
# now = 24 oct 24


USDTWC = read.csv('hist_data.csv', header = TRUE)
USDTWC = na.omit(USDTWC)
dt=1/252
USDTWCprices <- as.matrix(sapply(USDTWC[, 2:4], as.numeric))

# create new column which is sum of other columns divide 3
combined <- rowMeans(USDTWCprices[, 1:3])
USDTWCprices <- cbind(USDTWCprices, combined)

####FIND CORRELATION#######
correlation_matrix <- cor(USDTWC[, c("X.SPX", "X.STOXX50E", "X.SSMI")])
print(correlation_matrix)

# X.SPX         X.STOXX50E    X.SSMI
# X.SPX         1.0000000     0.9213044 0.8053342
# X.STOXX50E    0.9213044     1.0000000 0.7417556
# X.SSMI        0.8053342     0.7417556 1.0000000

# strong correlation but we decided not to go ahead with a multivariate simulation to reduce complexity of the project

# =========SIMULATIONS==========

Nsim = 10000

r = 0.0425

# for stratified sampling
StratraNo = 5
NsimS = Nsim / StratraNo

# ==========SPX============


# Estimating v and sigma from historical data

SPXprices = USDTWCprices[, "X.SPX"]
n0 = length(SPXprices)
SPX_logprices = log(SPXprices)
SPX_logreturns = SPX_logprices[2:n0] - SPX_logprices[1:(n0 - 1)]

v_SPX = mean(SPX_logreturns) / dt
sigma_SPX = sd(SPX_logreturns) / sqrt(dt)
# v_SPX = r - sigma_SPX^2/2

# ==========STOXX============

# Estimating v and sigma from historical data

STOXXprices = USDTWCprices[, "X.STOXX50E"]
n0 = length(STOXXprices)
STOXX_logprices = log(STOXXprices)
STOXX_logreturns = STOXX_logprices[2:n0] - STOXX_logprices[1:(n0 - 1)]

v_STOXX = mean(STOXX_logreturns) / dt
sigma_STOXX = sd(STOXX_logreturns) / sqrt(dt)

# Simulation of stock prices under risk-neutral measure

# St = STOXXprices[n0]

# v_STOXX = r - sigma_STOXX^2/2


# ==========SSMI============

# Estimating v and sigma from historical data

SSMIprices = USDTWCprices[, "X.SSMI"]
n0 = length(SSMIprices)
SSMI_logprices = log(SSMIprices)
SSMI_logreturns = SSMI_logprices[2:n0] - SSMI_logprices[1:(n0 - 1)]

v_SSMI = mean(SSMI_logreturns) / dt
sigma_SSMI = sd(SSMI_logreturns) / sqrt(dt)

# Simulation of stock prices under risk-neutral measure

# v_SSMI = r - sigma_SSMI^2/2

# ====== Calculating Deltas =========


PdtHist = read.csv('product_price.csv', header = F)
colnames(PdtHist) <- c('date', 'price')
PdtHist$dateObj <- as.Date(PdtHist$date, format = "%d/%m/%Y")

# nDays <- 252 # from 1 aug to 24 oct try figuring out how to simulate for longer than 62 days? but then would
nDays <- 62 # from 1 aug to 24 oct

hFactor <- 0.1

tailSPXHist <- tail(SPXprices, nDays)
tailSTOXXHist = tail(STOXXprices, nDays)
tailSSMIHist = tail(SSMIprices, nDays)

# ==== SPX ====

SPX_deltas <- SimDeltas(SPXprices, STOXXprices, SSMIprices, v_SPX, sigma_SPX, dt, nDays, hFactor, Nsim, r)
VGraphSPX <- PdtHist$price - SPX_deltas*tailSPXHist

SPXdata <- data.frame(
  date = rep(PdtHist$dateObj, 2),
  y = c(VGraphSPX, tailSPXHist),
  line = rep(c("V_t", "S_t"), each = nDays)
)

ggplot(SPXdata, aes(x = date, y = y, color = line)) +
  geom_line(size = 0.6) +
  labs(title = "Delta Hedging - SPX", x = "Index (Date)", y = "Value") +
  scale_color_manual(
    values = c("blue", "red"),
    labels = c(expression(S[t]), expression(V[t]))
  ) +
  theme_minimal()



# ==== STOXX ====

STOXX_deltas <- SimDeltas(STOXXprices, SPXprices, SSMIprices, v_STOXX, sigma_STOXX, dt, nDays, hFactor, Nsim, r)
VGraphSTOXX <- PdtHist$price - STOXX_deltas*tailSTOXXHist

STOXXdata <- data.frame(
  date = rep(PdtHist$dateObj, 2),
  y = c(VGraphSTOXX, tailSTOXXHist),
  line = rep(c("V_t", "S_t"), each = nDays)
)

ggplot(STOXXdata, aes(x = date, y = y, color = line)) +
  geom_line(size = 0.6) +
  labs(title = "Delta Hedging - STOXX", x = "Index (Date)", y = "Value") +
  scale_color_manual(
    values = c("blue", "red"),
    labels = c(expression(S[t]), expression(V[t]))
  ) +
  theme_minimal()



# ==== SSMI ====

SSMI_deltas <- SimDeltas(SSMIprices, STOXXprices, SPXprices, v_SSMI, sigma_SSMI, dt, nDays, hFactor, Nsim, r)
VGraphSSMI <- PdtHist$price - SSMI_deltas*tailSSMIHist

SSMIDB = matrix(c(VGraphSSMI, tailSSMIHist), ncol = nDays, byrow = T)

SSMIdata <- data.frame(
  date = rep(PdtHist$dateObj, 2),
  y = c(VGraphSSMI, tailSSMIHist),
  line = rep(c("V_t", "S_t"), each = nDays)
)

ggplot(SSMIdata, aes(x = date, y = y, color = line)) +
  geom_line(size = 0.6) +
  labs(title = "Delta Hedging - SSMI", x = "Index (Date)", y = "Value") +
  scale_color_manual(
    values = c("blue", "red"),
    labels = c(expression(S[t]), expression(V[t]))
  ) +
  theme_minimal()



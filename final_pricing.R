source('script.R') # or source('script_deter_r_new.R'), no diff cos r is same
library(ggplot2)
library(tidyr)
library(dplyr)
library(corrplot)
library(psych)

USDTWC = read.csv('hist_data.csv', header = TRUE)
USDTWC = USDTWC[USDTWC$Date>='2022-10-24 00:00:00+00:0',] 
USDTWC = na.omit(USDTWC)

####FIND CORRELATION#######
correlation_matrix <- cor(USDTWC[, c("X.SPX", "X.STOXX50E", "X.SSMI")])
print(correlation_matrix)

library(psych)

pairs.panels(
  USDTWC[, c("X.SPX", "X.STOXX50E", "X.SSMI")],
  method='pearson',
  hist.col="steelblue",
  pch=21,
  density=T,
  ellipse=F
)

# X.SPX         X.STOXX50E    X.SSMI
# X.SPX         1.0000000     0.9213044 0.8053342
# X.STOXX50E    0.9213044     1.0000000 0.7417556
# X.SSMI        0.8053342     0.7417556 1.0000000

# strong correlation but we decided not to go ahead with a multivariate simulation to reduce complexity of the project


dt=1/252
USDTWCprices = as.matrix(sapply(USDTWC[, 2:4], as.numeric))
n0=nrow(USDTWCprices)
USDTWClogprices<-log(USDTWCprices)
USDTWClogreturns<-USDTWClogprices[2:n0,]-USDTWClogprices[1:(n0-1),]
v=apply(USDTWClogreturns,2,mean)/dt
Sigma=cov(USDTWClogreturns)/dt 


# =========SIMULATIONS==========

Nsim = 100
Tminust = 178/252 # 178 trading days in Hong Kong between 24 Oct 2024 and 14 July 2025
r = 0.0425
S0=USDTWCprices[n0,]

Sim <- simulate_underlying_paths("EMC", Nsim, S0, v, Sigma, dt, Tminust, r)
SimSPX <- Sim$S1
SimSTOXX <- Sim$S2
SimSSMI <- Sim$S3

SPX_price_past <- USDTWC[USDTWC$Date >= "2023-07-14 00:00:00+00:0", "X.SPX"]
STOXX_price_past <- USDTWC[USDTWC$Date >= "2023-07-14 00:00:00+00:0", "X.STOXX50E"]
SSMI_price_past <- USDTWC[USDTWC$Date >= "2023-07-14 00:00:00+00:0", "X.SSMI"]

s1path <- matrix(rep(SPX_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)
s2path <- matrix(rep(STOXX_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)
s3path <- matrix(rep(SSMI_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)



wholeS1<-cbind(s1path, SimSPX[, 2:ncol(SimSPX)])
wholeS2<-cbind(s2path, SimSTOXX[, 2:ncol(SimSTOXX)])
wholeS3<-cbind(s3path, SimSSMI[, 2:ncol(SimSSMI)])

# ==========RISK NEUTRAL VALUATION (ECV)============

output <- sapply(1:Nsim, function(i)
  USDTWCNotePayoff(wholeS1[i, ], wholeS2[i, ], wholeS3[i, ])
  )

SimNotes = exp(-r * Tminust) * output
CV <- lm(SimNotes[1:(Nsim / 2)] ~ SimSPX[1:(Nsim / 2), ncol(SimSPX)] + SimSTOXX[1:(Nsim / 2), ncol(SimSTOXX)] + SimSSMI[1:(Nsim / 2), ncol(SimSSMI)])
mu1 <- S0[1] * exp(r * Tminust)
mu2 <- S0[2] * exp(r * Tminust)
mu3 <- S0[3] * exp(r * Tminust)
SimNotes <- SimNotes[-(1:Nsim / 2)] - coef(CV)[2] * (SimSPX[-(1:(Nsim / 2)), ncol(SimSPX)] - mu1) - coef(CV)[3] * (SimSTOXX[-(1:(Nsim / 2)), ncol(SimSTOXX)] - mu2) - coef(CV)[4] * (SimSSMI[-(1:(Nsim / 2)), ncol(SimSSMI)] - mu3)



NoteValue = mean(SimNotes)
NoteValueVar = var(SimNotes) / Nsim

c(NoteValue,
  NoteValueVar,
  NoteValue - 1.96 * sqrt(NoteValueVar),
  NoteValue + 1.96 * sqrt(NoteValueVar))





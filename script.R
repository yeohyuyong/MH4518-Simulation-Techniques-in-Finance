library(progress)
library(MASS)

# Note Payoff Function
USDTWCNotePayoff <- function(Spath1, Spath2, Spath3, Initial1 = 11110.19, Initial2 = 4505.42, Initial3 = 4400.11, Parti = 1, Denom = 1000, Count = FALSE) {
  Barrier1 <- Initial1 * 0.5
  Barrier2 <- Initial2 * 0.5
  Barrier3 <- Initial3 * 0.5
  T <- length(Spath1)

  S_1_T <- Spath1[T]
  S_2_T <- Spath2[T]
  S_3_T <- Spath3[T]

  S_1_0 <- Spath1[1] # in R, arrays indices start from 1
  S_2_0 <- Spath2[1]
  S_3_0 <- Spath3[1]

  Initial_Basket_Level <- (S_1_0 + S_2_0 + S_3_0) / 3
  Final_Basket_Level <- (S_1_T + S_2_T + S_3_T) / 3

  # Scenario 1
  if ((min(Spath1) > Barrier1) && (min(Spath2) > Barrier2) && (min(Spath3) > Barrier3) && (Final_Basket_Level >= Initial_Basket_Level)) {
    NotePay <- Denom * (1 + Parti * ((S_1_T + S_2_T + S_3_T) / (S_1_0 + S_2_0 + S_3_0) - 1))
    Scenario <- 1
  }

  # Scenario 2
  else if ((min(Spath1) > Barrier1 && min(Spath2) > Barrier2) && (min(Spath3) > Barrier3) && (Final_Basket_Level < Initial_Basket_Level)) {
    NotePay <- Denom * (1 + Parti * (abs((S_1_T + S_2_T + S_3_T) / (S_1_0 + S_2_0 + S_3_0) - 1)))
    Scenario <- 2
  }

  # Scenario 3
  else if (min(Spath1) <= Barrier1 || min(Spath2) <= Barrier2 || min(Spath3) <= Barrier3) {
    NotePay <- Denom * (1 + Parti * (min((S_1_T / S_1_0) - 1, (S_2_T / S_2_0) - 1, (S_3_T / S_3_0) - 1)))
    Scenario <- 3
  }

  # Scenario 4
  else if (Spath1[T] == 0 || Spath2[T] == 0 || Spath3[T] == 0) {
    NotePay <- 0
    Scenario <- 4
  }

  if (Count) {
    list(NotePay = NotePay, Scenario = Scenario)
  } else {
    NotePay
  }
}

# Vanilla Monte Carlo Method
SimMultiGBMexact <- function(Nsim, S0, r, sigma, dt, T) {
  set.seed(4518)
  m <- T / dt
  S1 <- matrix(0, Nsim, m + 1)
  S2 <- matrix(0, Nsim, m + 1)
  S3 <- matrix(0, Nsim, m + 1)
  A <- chol(sigma)
  for (i in 1:Nsim) {
    m <- T / dt
    p <- length(S0)
    S <- matrix(0, nrow = p, ncol = m + 1)
    S[, 1] <- S0
    
    Z <- matrix(rnorm(m * p), ncol = p)
    
    for (j in 2:(m + 1)) {
      
      S[, j] <- S[, 1] * exp((r - 0.5 * diag(sigma)) * dt + sqrt(dt) * A %*% Z[j - 1, ])
    }
    S1[i, ] <- S[1, ]
    S2[i, ] <- S[2, ]
    S3[i, ] <- S[3, ]
  }
  return(list(S1 = S1, S2 = S2, S3 = S3))
}

# Antithetic Variate Version
SimMultiGBMExactAV <- function(Nsim, S0, r, sigma, dt, T, collate = FALSE) {
  set.seed(4518)
  m <- T / dt
  S1 <- matrix(0, Nsim, m + 1)
  S2 <- matrix(0, Nsim, m + 1)
  S3 <- matrix(0, Nsim, m + 1)
  A <- chol(sigma)
  Stilde1 <- matrix(0, Nsim, m + 1)
  Stilde2 <- matrix(0, Nsim, m + 1)
  Stilde3 <- matrix(0, Nsim, m + 1)
  
  for (i in 1:Nsim) {
    p <- length(S0)
    S <- matrix(0, nrow = p, ncol = m + 1)
    Stilde <- matrix(0, nrow = p, ncol = m + 1)
    S[, 1] <- S0
    Stilde[, 1] <- S0
    
    Z <- matrix(rnorm(m * p), ncol = p)
    
    for (j in 2:(m + 1)) {
      if (m == 1) {
        
        S[, j] <- S[, 1] * exp((r - 0.5 * diag(sigma)) * dt + sqrt(dt) * A %*% Z[j - 1])
        Stilde[, j] <- Stilde[, 1] * exp((r - 0.5 * diag(sigma)) * dt - sqrt(dt) * A %*% Z[j - 1])
      } else {
        S[, j] <- S[, 1] * exp((r - 0.5 * diag(sigma)) * dt + sqrt(dt) * A %*% Z[j - 1,])
        Stilde[, j] <- Stilde[, 1] * exp((r - 0.5 * diag(sigma)) * dt - sqrt(dt) * A %*% Z[j - 1,])
      }
    }
    S1[i, ] <- S[1, ]
    S2[i, ] <- S[2, ]
    S3[i, ] <- S[3, ]
    Stilde1[i, ] <- Stilde[1, ]
    Stilde2[i, ] <- Stilde[2, ]
    Stilde3[i, ] <- Stilde[3, ]
  }
  out1=matrix(0,2*Nsim,ncol=m+1)
  out2=matrix(0,2*Nsim,ncol=m+1)
  out3=matrix(0,2*Nsim,ncol=m+1)
  for(i in 1:Nsim){
    out1[(2*i-1),]=S1[i,]
    out1[2*i,]=Stilde1[i,]
    out2[(2*i-1),]=S2[i,]
    out2[2*i,]=Stilde2[i,]
    out3[(2*i-1),]=S3[i,]
    out3[2*i,]=Stilde3[i,]
  }
  return(list(S1 = out1, S2 = out2, S3 = out3))
}

EMS <- function(SimPaths, dt, r) {
  set.seed(4518)
  Nsim <- nrow(SimPaths)
  m <- ncol(SimPaths) - 1
  S <- matrix(0, Nsim, m + 1)
  Z <- matrix(0, Nsim + 1, m)
  S[, 1] <- SimPaths[, 1]
  for (j in 2:(m + 1)) {
    Z[1:Nsim, j - 1] <- S[, j - 1] * SimPaths[, j] / SimPaths[, j - 1]
    Z[Nsim + 1, j - 1] <- exp(-r * ((j - 1) * dt)) * mean(Z[1:Nsim, j - 1])
    S[, j] <- SimPaths[, 1] * Z[1:Nsim, j - 1] / Z[Nsim + 1, j - 1]
  }
  return(S)
}

# Function to simulate underlying paths using different variance reduction techniques
simulate_underlying_paths <- function(var_red_tech, Nsim, St, v_S, sigma_S, dt, Tminust, r) {
  # Set seed for reproducibility
  set.seed(4518)

  # Simulate paths based on the specified variance reduction technique
  if (var_red_tech == "no") {
    # No variance reduction
    Sim <- SimMultiGBMexact(Nsim, St, r, sigma_S, dt, Tminust)
  } else if (var_red_tech == "AV") {
    # Antithetic Variance Reduction
    Sim <- SimMultiGBMExactAV(Nsim, St, r, sigma_S, dt, Tminust)
    S1 = Sim$S1
    S2 = Sim$S2
    S3 = Sim$S3
    new1 = matrix(0, Nsim, ncol(S1))
    new2 = matrix(0, Nsim, ncol(S2))
    new3 = matrix(0, Nsim, ncol(S3))
    for (i in 1:Nsim){
      new1[i,]= (S1[(2*i-1),]+S1[2*i,])/2
      new2[i,]= (S2[(2*i-1),]+S2[2*i,])/2
      new3[i,]= (S3[(2*i-1),]+S3[2*i,])/2
    }
    Sim = list(S1 = new1, S2 = new2, S3 = new3)

  } else if (var_red_tech == "EMC") {
    # Empirical Martingale Simulation on noVR
    Sim <- SimMultiGBMexact(Nsim, St, r, sigma_S, dt, Tminust)
    SimSPX <- EMS(Sim$S1, dt, r)
    SimSTOXX <- EMS(Sim$S2, dt, r)
    SimSSMI <- EMS(Sim$S3, dt, r)
    Sim <- list(S1 = SimSPX, S2 = SimSTOXX, S3 = SimSSMI)
  } else if (var_red_tech == "EAV") {
    # Empirical Martingale Simulation on AV
    Sim <- SimMultiGBMExactAV(Nsim, St, r, sigma_S, dt, Tminust)
    S1 = Sim$S1
    S2 = Sim$S2
    S3 = Sim$S3
    new1 = matrix(0, Nsim, ncol(S1))
    new2 = matrix(0, Nsim, ncol(S2))
    new3 = matrix(0, Nsim, ncol(S3))
    for (i in 1:Nsim){
      new1[i,]= (S1[(2*i-1),]+S1[2*i,])/2
      new2[i,]= (S2[(2*i-1),]+S2[2*i,])/2
      new3[i,]= (S3[(2*i-1),]+S3[2*i,])/2
    }
    SimSPX <- EMS(new1, dt, r)
    SimSTOXX <- EMS(new2, dt, r)
    SimSSMI <- EMS(new3, dt, r)
    Sim <- list(S1 = SimSPX, S2 = SimSTOXX, S3 = SimSSMI)
  } else {
    stop("Invalid variance reduction technique")
  }
  # Return the simulated paths as a list
  return(Sim)
}

simulate_note_path <- function(tDay, dt, var_red_tech, Nsim, USDTWC_hist, USDTWC_next, v, Sigma, r_values) {
  # Set seed for reproducibility
  set.seed(4518)

  # Initialise list to record variance
  var <- numeric(((tDay / dt)))

  # Underlying prices for SPX, STOXX50E, and SSMI from 14 July 2023 to 1 August 2024
  SPX_price_past <- USDTWC_hist[USDTWC_hist$Date >= "2023-07-14 00:00:00+00:0", "X.SPX"]
  STOXX_price_past <- USDTWC_hist[USDTWC_hist$Date >= "2023-07-14 00:00:00+00:0", "X.STOXX50E"]
  SSMI_price_past <- USDTWC_hist[USDTWC_hist$Date >= "2023-07-14 00:00:00+00:0", "X.SSMI"]

  # Initialize vector to store note values for each day
  note_value_path <- numeric(((tDay / dt)))

  # Initialize matrics to store paths of each underlying from 14 July 2023 to simulation date
  s1path <- matrix(rep(SPX_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)
  s2path <- matrix(rep(STOXX_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)
  s3path <- matrix(rep(SSMI_price_past, times = Nsim), nrow = Nsim, byrow = TRUE)

  # Create a progress bar
  pb <- progress_bar$new(
    format = "Simulating note prices[:bar] :percent in :elapsed",
    total = (tDay / dt), clear = FALSE, width = 60
  )

  # Simulate price paths and calculate note values for each day
  for (t in 0:((tDay / dt) - 1)) {
    Tminust <- 238/252 - t * dt
    r = r_values[t+1]
    # Initialize vector to store the underlying prices for the current day
    initial_SPX <- USDTWC_next[, "X.SPX"][t + 1]
    initial_STOXX <- USDTWC_next[, "X.STOXX50E"][t + 1]
    initial_SSMI <- USDTWC_next[, "X.SSMI"][t + 1]
    S0 <- c(initial_SPX, initial_STOXX, initial_SSMI)

    # Append an entire column of current day prices for underlying paths
    s1path <- cbind(s1path, rep(initial_SPX, times = Nsim))
    s2path <- cbind(s2path, rep(initial_STOXX, times = Nsim))
    s3path <- cbind(s3path, rep(initial_SSMI, times = Nsim))

    # Simulate underlying paths based on the variance reduction technique
    if (var_red_tech == "CV") {
      Sim <- simulate_underlying_paths("no", Nsim, S0, v, Sigma, dt, Tminust, r)
    } else if (var_red_tech == "ECV") {
      Sim <- simulate_underlying_paths("EMC", Nsim, S0, v, Sigma, dt, Tminust, r)
    } else {
      Sim <- simulate_underlying_paths(var_red_tech, Nsim, S0, v, Sigma, dt, Tminust, r)
    }
    SimSPX <- Sim$S1
    SimSTOXX <- Sim$S2
    SimSSMI <- Sim$S3

    # Append the simulated values to each underlying path
    temp_s1path <- cbind(s1path, SimSPX[, 2:ncol(SimSPX)])
    temp_s2path <- cbind(s2path, SimSTOXX[, 2:ncol(SimSTOXX)])
    temp_s3path <- cbind(s3path, SimSSMI[, 2:ncol(SimSSMI)])

    # Calculate the payoff for each simulation
    output <- sapply(1:Nsim, function(i) USDTWCNotePayoff(temp_s1path[i, ], temp_s2path[i, ], temp_s3path[i, ]))
    # Discount the payoff to present value
    SimNotes <- exp(-r * (tDay - t * dt)) * output
    if (var_red_tech == "CV" || var_red_tech == "ECV") {
      CV <- lm(SimNotes[1:(Nsim / 2)] ~ SimSPX[1:(Nsim / 2), ncol(SimSPX)] + SimSTOXX[1:(Nsim / 2), ncol(SimSTOXX)] + SimSSMI[1:(Nsim / 2), ncol(SimSSMI)])
      mu1 <- initial_SPX * exp(r * Tminust)
      mu2 <- initial_STOXX * exp(r * Tminust)
      mu3 <- initial_SSMI * exp(r * Tminust)
      SimNotes <- SimNotes[-(1:Nsim / 2)] - coef(CV)[2] * (SimSPX[-(1:(Nsim / 2)), ncol(SimSPX)] - mu1) - coef(CV)[3] * (SimSTOXX[-(1:(Nsim / 2)), ncol(SimSTOXX)] - mu2) - coef(CV)[4] * (SimSSMI[-(1:(Nsim / 2)), ncol(SimSSMI)] - mu3)
    }
    # Add current day variance to var list
    var[t + 1] <- var(SimNotes)
    NoteValue <- mean(SimNotes)
    note_value_path[t + 1] <- NoteValue

    # Update the progress bar
    pb$tick()
  }

  return(list(note_value_path=note_value_path, var=var))
}



###### FOR RISK MANAGEMENT ############



SimGBM1shootpmh<-function(Nsim,S0,v,sigma,Deltat,T,h) {
  m=T/Deltat # number of periods
  Splush=matrix(S0+h,nrow=Nsim,ncol=m+1)
  S=matrix(S0,nrow=Nsim,ncol=m+1)
  Sminush=matrix(S0-h,nrow=Nsim,ncol=m+1)
  for(i in 1:Nsim){
    Z<-rnorm(m)
    for(j in 2:(m+1)){
      Splush[i,j]=Splush[i,j-1]*exp(v*Deltat+sigma*sqrt(Deltat)*Z[j-1])
      S[i,j]=S[i,j-1]*exp(v*Deltat+sigma*sqrt(Deltat)*Z[j-1])
      Sminush[i,j]=Sminush[i,j-1]*exp(v*Deltat+sigma*sqrt(Deltat)*Z[j-1])
    }
  }
  # Perform Empirical Martingale Correction on the Paths
  Splush=EMS(Splush,Deltat,v)
  S=EMS(S,Deltat,v)
  Sminush=EMS(Sminush,Deltat,v)

  list(S=S, Splush=Splush,S=S,Sminush=Sminush)
}

# r & Nsim hasnt been declared, maybe it should be passed into the function as arguments (?)
SimDeltas <- function(SpathMain, Spath2, Spath3, v ,sigma, dt, days) {
  Main_deltas <- 0
  for (i in 1:days) {
    # break
    T_min_t <- (days + 1 - i) / 252
    
    tailMain = tail(SpathMain, (days + 2) - i)
    S_t <- tailMain[1]
    h=S_t*0.0001
    
    SimMainpmh<-SimGBM1shootpmh(Nsim,S_t,v,sigma,dt,T_min_t,h)
    SimMain_Splush<-SimMainpmh$Splush
    SimMain_S<-SimMainpmh$S
    SimMain_Sminush<-SimMainpmh$Sminush
    
    tail2 = tail(Spath2, (days + 2) - i)
    tail3 = tail(Spath3, (days + 2) - i)
    
    SimNotesplush<-apply(SimMain_Splush,1,function(Spath1) {
      # cat(length(Spath1), length(tail2), length(tail3))
      USDTWCNotePayoff(Spath1, Spath2 = tail2, Spath3 = tail3)
    })
    SimNotes<-apply(SimMain_S,1,function(Spath1) {
      USDTWCNotePayoff(Spath1, Spath2 = tail2, Spath3 = tail3)
    })
    SimNotesminush<-apply(SimMain_Sminush,1,function(Spath1) {
      USDTWCNotePayoff(Spath1, Spath2 = tail2, Spath3 = tail3)
    })
    NoteValueplush=exp(-r*T_min_t)*mean(SimNotesplush)
    NoteValue=exp(-r*T_min_t)*mean(SimNotes)
    NoteValueminush=exp(-r*T_min_t)*mean(SimNotesminush)
    NoteDelta_Main=(NoteValueplush-NoteValueminush)/(2*h); # using the finite-diff method
    Main_deltas[i] <- NoteDelta_Main
    
  }
  Main_deltas
}

Visualize<-function(S){
  
  # endindex=ncol(S) 
  
  minS=min(S);maxS=max(S) # the y-limits of the plot 
  noS<-nrow(S) 
  cl<-rainbow(noS) # vector of rainbow colors 
  plot(S[1,],type="l",ylim=c(minS,maxS),col=cl[1]) 
  if(noS>1){
    for(i in 2:noS){
      lines(S[i,],col=cl[i])
    }
  }
  
} 
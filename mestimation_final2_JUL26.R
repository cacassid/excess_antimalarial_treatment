library(rootSolve)
library(tidyverse)
library(splines)
library(readr)

#' m-estimator engine with convergence tracking
#' @param ef an estimating function
#' @param init initial parameter values

mestimator <- function(ef, init, ...){
  
  require(rootSolve)
  require(tidyverse)
  
  # get estimated coefficients
  ef_colsums <- function(...) {
    return(colSums(ef(...)))
  }
  
  # Capture warnings as well as errors
  warning_msg <- NULL
  
  fit_result <- tryCatch({
    withCallingHandlers({
      fit <- multiroot(ef_colsums, start = init,
                       rtol = 1e-6, atol = 1e-8, ctol = 1e-8, ...  )
      list(root = fit$root, converged = TRUE, error_msg = NA, warning_msg = warning_msg)
    }, warning = function(w) {
      warning_msg <<- w$message
      message("WARNING CAUGHT: ", w$message)
      invokeRestart("muffleWarning")
    })
  }, error = function(e) {
    # Print the error message for debugging
    message("ERROR CAUGHT: ", e$message)
    # Return NA estimates and convergence info
    list(root = rep(NA, length(init)), 
         converged = FALSE, 
         error_msg = as.character(e$message),
         warning_msg = warning_msg)
  })
  
  betahat <- fit_result$root
  converged <- fit_result$converged
  error_msg <- fit_result$error_msg
  warn_msg <- fit_result$warning_msg
  
  # Check for diagonal zero in both error and warning messages
  full_msg <- paste(c(error_msg, warn_msg), collapse = " ")
  diagonal_zero_detected <- grepl("diagonal.*zero|zero.*diagonal", full_msg, ignore.case = TRUE)
  
  results <- list(
    data.frame(estimates = betahat),
    convergence_info = list(
      converged = converged,
      error_msg = error_msg,
      warning_msg = warn_msg,
      diagonal_zero = diagonal_zero_detected
    )
  )
  
  return(results)
}


## estimating function ----

ef <- function(params, y, ystar, covs, wt){ #params = beta, se, sp, alpha
  # set up parameters
  beta <- params[1] # observed prev
  alpha <- params[2] # true prev
  theta <- matrix(params[3: (3 + ncol(covs))], ncol = 1) # params of sensitivity model 
  eta <- matrix(params[(4 + ncol(covs)): (4 + 2*ncol(covs))], ncol = 1) # params of specificity model
  
  # set up data
  r <- ifelse(is.na(y), 0, ifelse(y == 1, 1, 2)) # r=0 for main study, r=1 for val data with y=1, r=2 for val data with y = 0
  y <- ifelse(!is.na(y), y, 0)
  w <- matrix(cbind(rep(1, nrow(covs)), covs), ncol = ncol(covs) + 1) # covariates + intercept
  
  sei <- plogis(w %*% theta) # person-specific sensitivity
  spi <- plogis(w %*% eta)   # person-specific specificity
  
  # estimating functions
  ef1 <- as.numeric(r == 0) * (ystar - beta) * wt  # observed prevalence
  ef2 <- (w * as.vector(as.numeric(r == 1) * (ystar - sei) * wt)) # parameters of se model (weighted)
  ef3 <- (w * as.vector(as.numeric(r == 2) * ((1 - ystar) - spi) * wt)) # parameters of sp model (weighted)
  ef4 <- (as.numeric(r == 0) * (alpha * sei + (1 - alpha) * (1 - spi) - ystar)) # alpha = corrected prevalence
  stacked_ef <- cbind(ef1, ef2, ef3, ef4)
  
  return(stacked_ef)
}

#' m-estimation for a single imputation
#' @param input_dat input data frame
#' @param cov_names list of covariate names
#' @param init initial parameter values
m_est <- function(input_dat, cov_names, init) {
  input_dat <- as.data.frame(input_dat)
  
  y <- as.numeric(input_dat$y)
  ystar <- as.numeric(as.character(input_dat$ystar))
  wt <- input_dat$weight / 1000000
  covs <- as.matrix(input_dat[, cov_names, drop = FALSE])
  #browser()
  results <- mestimator(ef, init = init, y = y, ystar = ystar, 
                        covs = covs, wt = wt)
  return(results)
}

#' m-estimation for all imputations
#' @param input_dat input data frame
#' @param cov_names list of covariate names
#' @param init initial parameter values
m_est_mi <- function(input_dat, cov_names, init) {
  imputation_results <- list()
  convergence_flags <- list()
  
  # Get unique imputations from the actual data
  available_imps <- sort(unique(input_dat$.imp))
  M <- length(available_imps)
  
  input_dat <- as.data.frame(input_dat)
  
  for(i in seq_along(available_imps)) {
    imp_num <- available_imps[i]
    message("Fitting imputation ", imp_num, " (", i, " of ", M, ")")
    
    imp_i <- input_dat %>% filter(.imp == imp_num)
    results <- m_est(imp_i, cov_names = cov_names, init = init)
    
    #imputation_results[[i]] <- results[[1]]$estimates
    
    
        coefs <- results[[1]]$estimates
    
    # rebuild design matrix
    covs <- as.matrix(imp_i[, cov_names, drop = FALSE])
    w <- cbind(1, covs)
    
    # extract specificity coefficients
    npar <- ncol(covs) + 1
    
    eta_hat <- coefs[(4 + ncol(covs)):(4 + 2*ncol(covs))]
    
    # predicted specificity for each observation
    spi_hat <- plogis(w %*% eta_hat)
    
    # average specificity
    avg_sp <- mean(spi_hat)
    
    # save corrected prevalence and average specificity
    imputation_results[[i]] <- data.frame(
      X2 = coefs[2],      # corrected prevalence
      avg_sp = avg_sp
    )

    convergence_flags[[i]] <- results$convergence_info
  }
  
  # Convert to data frame with all parameters
    results_df <- do.call(rbind, imputation_results)
    
    results_df <- data.frame(
      imputation = available_imps,
      results_df,
      converged = sapply(convergence_flags, function(x) x$converged),
      diagonal_zero_error = sapply(convergence_flags, function(x) x$diagonal_zero),
      error_message = sapply(convergence_flags, function(x)
        ifelse(is.na(x$error_msg), "", as.character(x$error_msg))),
      warning_message = sapply(convergence_flags, function(x)
        ifelse(is.null(x$warning_msg) || is.na(x$warning_msg), "",
               as.character(x$warning_msg)))
    )
  
  return(results_df)
}




stacked_boots <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/stacked_boots03JAN26.csv")

stacked_boots <- stacked_boots %>% filter(Replicate<=100)


stacked_boots <- stacked_boots %>%
  mutate(elevation2 = scale(elevation)) %>% #standardize elevation
  mutate(age2 = scale(age)) %>%  #standardize age
  mutate(elev_bin=ifelse(elevation<1250,0,1)) %>% #binary elevation at median
  mutate(
    #Antimalarial*age spline
    antim_age = antimalarial * age2,
    #Antibiotic*age
    antib_age = antibiotic * age2,
    antim_elev_bin = antimalarial * elev_bin,
  )


##sample size across imputation
ss <- stacked_boots %>% 
  filter(extval==1) %>%
  group_by(.imp, Replicate) %>%
  summarize(n=n())

#round 1
nboot <- max(stacked_boots$Replicate)
results <- NULL

for(j in unique(stacked_boots$Replicate)){
  stacked_boots_j<- stacked_boots %>% filter(Replicate==j)
  
  message("Fitting bootstrap  (", j, " of ", nboot, ")")
  
  results_j<- m_est_mi(stacked_boots_j, 
                       cov_names = c("antibiotic", "antimalarial", "careseek", 
                                     "antim_antib", "antim_care", "antib_care",
                                     "age2", "antim_age", "antib_age",
                                     "elev_bin"), 
                       init = c(0.5, 0.4, 
                                0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1)) %>% 
    select(X2, avg_sp, imputation, warning_message) %>%
    mutate(Replicate=j)
  
  results <- rbind(results, results_j)
  
}

head(results)


converged <- results %>% filter(warning_message=="")


#try to resolve some convergence issues - functions
getProblems <- function(results){
  problems <- results %>% filter(warning_message!="") %>% select(imputation, Replicate)%>%
    rename(.imp=imputation)
  return(problems)
}

getStack <- function(problems){
  stacked_boots_new <- stacked_boots %>% 
    semi_join(problems, by=c(".imp", "Replicate"))
  
  return(stacked_boots_new)
}

attempt <- function(stacked_boots_new, inits){
  results <- NULL
  
  for(j in unique(stacked_boots_new$Replicate)){
    stacked_boots_j<- stacked_boots_new %>% filter(Replicate==j)
    
    message("Fitting bootstrap  (", j, " of ", nboot, ")")
    
    results_j<- m_est_mi(stacked_boots_j, 
                         cov_names = c("antibiotic", "antimalarial", "careseek", 
                                       "antim_antib", "antim_care", "antib_care",
                                       "age2", "antim_age", "antib_age",
                                       "elev_bin"), 
                         init = inits) %>% 
      select(X2, avg_sp, imputation, warning_message) %>%
      mutate(Replicate=j)
    
    results <- rbind(results, results_j)
    
  }
  
  return(results)
}



#### round 2
problems <- getProblems(results) #data sets that did not converge
stacked_boots2 <- getStack(problems) #new data set
results2 <- attempt(stacked_boots2, c(0.5, 0.4, 
                                      3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1)) #new init values
converged2 <- results2 %>% filter(warning_message=="") #save results that converged this round

### round 3
problems2 <- getProblems(results2)
stacked_boots3 <- getStack(problems2) 
results3 <- attempt(stacked_boots3,
                    c(0.5, 0.4, 
                      3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1,
                      1, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1))
converged3 <- results3 %>% filter(warning_message=="")


### round 4
problems3 <- getProblems(results3)
stacked_boots4 <- getStack(problems3) 
results4 <- attempt(stacked_boots4, c(0.5, 0.4, 
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.1,
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.1)) 

converged4 <- results4 %>% filter(warning_message=="")

### round 5
problems4 <- getProblems(results4)
stacked_boots5 <- getStack(problems4) 
results5 <- attempt(stacked_boots5, c(0.5, 0.4, 
                                      3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.01,
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.01))
converged5 <- results5 %>% filter(warning_message=="")

### round 6
problems5 <- getProblems(results5)
stacked_boots6 <- getStack(problems5) 
results6 <- attempt(stacked_boots6, c(0.5, 0.4, 
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.01,
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.01))
converged6 <- results6 %>% filter(warning_message=="")

### round 7
problems6 <- getProblems(results6)
stacked_boots7 <- getStack(problems6) 
results7 <- attempt(stacked_boots7, c(0.5, 0.4, 
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.01, 0.01, 0.01, 0.1,
                                      0, 0.1, 0.1, 0.1, 0, 0, 0, 0.01, 0.01, 0.01, 0.1))
converged7 <- results7 %>% filter(warning_message=="")

### round 8
problems7 <- getProblems(results7)
stacked_boots8 <- getStack(problems7) 
results8 <- attempt(stacked_boots8, c(0.5, 0.4, 
                                      3, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                      0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged8 <- results8 %>% filter(warning_message=="")

### round 9
problems8 <- getProblems(results8)
stacked_boots9 <- getStack(problems8) 
results9 <- attempt(stacked_boots9, c(0.5, 0.4, 
                                      3, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                      1, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged9 <- results9 %>% filter(warning_message=="")

### round 10
problems9 <- getProblems(results9)
stacked_boots10 <- getStack(problems9) 
results10 <- attempt(stacked_boots10, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged10 <- results10 %>% filter(warning_message=="")

#round 11
problems10 <- getProblems(results10)
stacked_boots11 <- getStack(problems10) 
results11 <- attempt(stacked_boots11, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.001, 0.01, 0.01, 0.01,
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.001, 0.01, 0.01, 0.01))
converged11 <- results11 %>% filter(warning_message=="")

#round 12
problems11 <- getProblems(results11)
stacked_boots12 <- getStack(problems11) 
results12 <- attempt(stacked_boots12, c(0.5, 0.4, 
                                        0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged12 <- results12 %>% filter(warning_message=="")

#round 13
problems12 <- getProblems(results12)
stacked_boots13 <- getStack(problems12) 
results13 <- attempt(stacked_boots13, c(0.5, 0.4, 
                                        3, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged13 <- results13 %>% filter(warning_message=="")

#round 14
problems13 <- getProblems(results13)
stacked_boots14 <- getStack(problems13) 
results14 <- attempt(stacked_boots14, c(0.5, 0.4, 
                                        3, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001))
converged14 <- results14 %>% filter(warning_message=="")

#round 15
problems14 <- getProblems(results14)
stacked_boots15 <- getStack(problems14) 
results15 <- attempt(stacked_boots15, c(0.5, 0.4, 
                                        0, 0.001, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.001, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged15 <- results15 %>% filter(warning_message=="")


#round 16
problems15 <- getProblems(results15)
stacked_boots16 <- getStack(problems15) 
results16 <- attempt(stacked_boots16, c(0.5, 0.4, 
                                        0, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged16 <- results16 %>% filter(warning_message=="")

#round 17
problems16 <- getProblems(results16)
stacked_boots17 <- getStack(problems16) 
results17 <- attempt(stacked_boots17, c(0.5, 0.4, 
                                        3, 0.001, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.001, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01))
converged17 <- results17 %>% filter(warning_message=="")

#round 18
problems17 <- getProblems(results17)
stacked_boots18 <- getStack(problems17) 
results18 <- attempt(stacked_boots18, c(0.5, 0.4, 
                                        3, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001))
converged18 <- results18 %>% filter(warning_message=="")

#round 19
problems18 <- getProblems(results18)
stacked_boots19 <- getStack(problems18) 
results19 <- attempt(stacked_boots19, c(0.5, 0.4, 
                                        0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001))
converged19 <- results19 %>% filter(warning_message=="")

#round 20
problems19 <- getProblems(results19)
stacked_boots20 <- getStack(problems19) 
results20 <- attempt(stacked_boots20, c(0.5, 0.4, 
                                        0, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001))
converged20 <- results20 %>% filter(warning_message=="")

#round 21
problems20 <- getProblems(results20)
stacked_boots21 <- getStack(problems20) 
results21 <- attempt(stacked_boots21, c(0.5, 0.4, 
                                        0, 0.001, 0.01, 0.01, 0.001, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.001, 0.01, 0.01, 0.001, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001))
converged21 <- results21 %>% filter(warning_message=="")

#round 22
problems21 <- getProblems(results21)
stacked_boots22 <- getStack(problems21) 
results22 <- attempt(stacked_boots22, c(0.5, 0.4, 
                                        3, 0.05, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0001, 0.0001, 0.0001, 0.0001,
                                        1, 0.05, 0.001, 0.001, 0.001, 0.001, 0.001, 0.0001, 0.0001, 0.0001, 0.0001))
converged22 <- results22 %>% filter(warning_message=="")


#round 23
problems22 <- getProblems(results22)
stacked_boots23 <- getStack(problems22) 
results23 <- attempt(stacked_boots23, c(0.5, 0.4, 
                                        1, 0.0001, 0.001, 0.01, 0.0001, 0.001, 0.01, 0.0001, 0.001, 0.0001, 0.0001,
                                        0, 0.0001, 0.001, 0.01, 0.0001, 0.001, 0.01, 0.0001, 0.001, 0.0001, 0.0001))
converged23 <- results23 %>% filter(warning_message=="")

#round 24
problems23 <- getProblems(results23)
stacked_boots24 <- getStack(problems23) 
results24 <- attempt(stacked_boots24, c(0.5, 0.4, 
                                        3, 0.05, 0.0001, 0.0001, 0.001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001,
                                        1, 0.05, 0.0001, 0.0001, 0.001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001))
converged24 <- results24 %>% filter(warning_message=="")

#round 25
problems24 <- getProblems(results24)
stacked_boots25 <- getStack(problems24) 
results25 <- attempt(stacked_boots25, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0.000001, 0.000001, 0.000001, 0.0001, 0.0001, 0.0001, 0.1,
                                        0, 0.1, 0.1, 0.1, 0.000001, 0.000001, 0.000001, 0.0001, 0.0001, 0.0001, 0.1))
converged25 <- results25 %>% filter(warning_message=="")

# Round 26 - Small values for interaction terms, larger for main effects
problems25 <- getProblems(results25)
stacked_boots26 <- getStack(problems25) 
results26 <- attempt(stacked_boots26, c(0.5, 0.4, 
                                        0, 0.5, 0.5, 0.5, 0.0001, 0.0001, 0.0001, 0.001, 0.001, 0.001, 0.1,
                                        0, 0.5, 0.5, 0.5, 0.0001, 0.0001, 0.0001, 0.001, 0.001, 0.001, 0.1))
converged26 <- results26 %>% filter(warning_message=="")

# Round 27 - All very small except first two parameters
problems26 <- getProblems(results26)
stacked_boots27 <- getStack(problems26) 
results27 <- attempt(stacked_boots27, c(0.5, 0.4, 
                                        0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001,
                                        0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001))
converged27 <- results27 %>% filter(warning_message=="")

# Round 28 - Moderate values across the board
problems27 <- getProblems(results27)
stacked_boots28 <- getStack(problems27) 
results28 <- attempt(stacked_boots28, c(0.5, 0.4, 
                                        1, 0.05, 0.05, 0.05, 0.005, 0.005, 0.005, 0.005, 0.005, 0.005, 0.05,
                                        1, 0.05, 0.05, 0.05, 0.005, 0.005, 0.005, 0.005, 0.005, 0.005, 0.05))
converged28 <- results28 %>% filter(warning_message=="")

# Round 29 - Alternating between 0 and 0.01
problems28 <- getProblems(results28)
stacked_boots29 <- getStack(problems28) 
results29 <- attempt(stacked_boots29, c(0.5, 0.4, 
                                        0, 0.01, 0, 0.01, 0, 0.01, 0, 0.01, 0, 0.01, 0.01,
                                        0, 0.01, 0, 0.01, 0, 0.01, 0, 0.01, 0, 0.01, 0.01))
converged29 <- results29 %>% filter(warning_message=="")

# Round 30 - Second parameter at 1, vary third parameter
problems29 <- getProblems(results29)
stacked_boots30 <- getStack(problems29) 
results30 <- attempt(stacked_boots30, c(0.5, 0.4, 
                                        2, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01,
                                        1, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.01))
converged30 <- results30 %>% filter(warning_message=="")

# Round 31 - Mixed scale approach
problems30 <- getProblems(results30)
stacked_boots31 <- getStack(problems30) 
results31 <- attempt(stacked_boots31, c(0.5, 0.4, 
                                        1.5, 0.001, 0.05, 0.001, 0.0001, 0.05, 0.0001, 0.001, 0.01, 0.001, 0.05,
                                        0.5, 0.001, 0.05, 0.001, 0.0001, 0.05, 0.0001, 0.001, 0.01, 0.001, 0.05))
converged31 <- results31 %>% filter(warning_message=="")

# Round 32 - Higher values for treatment variables, tiny for interactions
problems31 <- getProblems(results31)
stacked_boots32 <- getStack(problems31) 
results32 <- attempt(stacked_boots32, c(0.5, 0.4, 
                                        2, 0.2, 0.2, 0.2, 0.00001, 0.00001, 0.00001, 0.0001, 0.0001, 0.0001, 0.01,
                                        0, 0.2, 0.2, 0.2, 0.00001, 0.00001, 0.00001, 0.0001, 0.0001, 0.0001, 0.01))
converged32 <- results32 %>% filter(warning_message=="")




# Round 33 - All zeros except first two and last parameter
problems32 <- getProblems(results32)
stacked_boots33 <- getStack(problems32) 
results33 <- attempt(stacked_boots33, c(0.5, 0.4, 
                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.1,
                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.1))
converged33 <- results33 %>% filter(warning_message=="")

# Round 34 - Third parameter negative, rest small positive
problems33 <- getProblems(results33)
stacked_boots34 <- getStack(problems33) 
results34 <- attempt(stacked_boots34, c(0.5, 0.4, 
                                        -1, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.01,
                                        0, 0.01, 0.01, 0.01, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.01))
converged34 <- results34 %>% filter(warning_message=="")

# Round 35 - Exponentially decreasing values
problems34 <- getProblems(results34)
stacked_boots35 <- getStack(problems34) 
results35 <- attempt(stacked_boots35, c(0.5, 0.4, 
                                        1, 0.1, 0.01, 0.001, 0.0001, 0.00001, 0.000001, 0.0001, 0.001, 0.01, 0.1,
                                        1, 0.1, 0.01, 0.001, 0.0001, 0.00001, 0.000001, 0.0001, 0.001, 0.01, 0.1))
converged35 <- results35 %>% filter(warning_message=="")

# Round 36 - Only treatment variables non-zero, all interactions zero
problems35 <- getProblems(results35)
stacked_boots36 <- getStack(problems35) 
results36 <- attempt(stacked_boots36, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0, 0, 0, 0.01,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0, 0, 0, 0.01))
converged36 <- results36 %>% filter(warning_message=="")

# Round 37 - High variance: some 1, some 0.00001
problems36 <- getProblems(results36)
stacked_boots37 <- getStack(problems36) 
results37 <- attempt(stacked_boots37, c(0.5, 0.4, 
                                        1, 0.00001, 1, 0.00001, 1, 0.00001, 1, 0.00001, 1, 0.00001, 0.00001,
                                        0, 0.00001, 1, 0.00001, 1, 0.00001, 1, 0.00001, 1, 0.00001, 0.00001))
converged37 <- results37 %>% filter(warning_message=="")

# Round 38 - Third parameter at 0.5, rest scaled down from 26
problems37 <- getProblems(results37)
stacked_boots38 <- getStack(problems37) 
results38 <- attempt(stacked_boots38, c(0.5, 0.4, 
                                        0.5, 0.25, 0.25, 0.25, 0.00005, 0.00005, 0.00005, 0.0005, 0.0005, 0.0005, 0.05,
                                        0, 0.25, 0.25, 0.25, 0.00005, 0.00005, 0.00005, 0.0005, 0.0005, 0.0005, 0.05))
converged38 <- results38 %>% filter(warning_message=="")

# Round 39 - Scale up from 27
problems38 <- getProblems(results38)
stacked_boots39 <- getStack(problems38) 
results39 <- attempt(stacked_boots39, c(0.5, 0.4, 
                                        0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001,
                                        0, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.001))
converged39 <- results39 %>% filter(warning_message=="")

# Round 40 - Two sets different: first set larger
problems39 <- getProblems(results39)
stacked_boots40 <- getStack(problems39) 
results40 <- attempt(stacked_boots40, c(0.5, 0.4, 
                                        2, 0.5, 0.5, 0.5, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.1,
                                        0, 0.01, 0.01, 0.01, 0.0001, 0.0001, 0.0001, 0.001, 0.001, 0.001, 0.01))
converged40 <- results40 %>% filter(warning_message=="")

# Round 41 - Interactions larger than main effects
problems40 <- getProblems(results40)
stacked_boots41 <- getStack(problems40) 
results41 <- attempt(stacked_boots41, c(0.5, 0.4, 
                                        0, 0.01, 0.01, 0.01, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01,
                                        0, 0.01, 0.01, 0.01, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.01))
converged41 <- results41 %>% filter(warning_message=="")

# Round 42 - Only age terms non-zero besides treatments
problems41 <- getProblems(results41)
stacked_boots42 <- getStack(problems41) 
results42 <- attempt(stacked_boots42, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.1, 0.1, 0.1, 0.01,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.1, 0.1, 0.1, 0.01))
converged42 <- results42 %>% filter(warning_message=="")

# Round 43 - Third param negative, second set different
problems42 <- getProblems(results42)
stacked_boots43 <- getStack(problems42) 
results43 <- attempt(stacked_boots43, c(0.5, 0.4, 
                                        -0.5, 0.1, 0.1, 0.1, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.05,
                                        0, 0.1, 0.1, 0.1, 0.001, 0.001, 0.001, 0.01, 0.01, 0.01, 0.05))
converged43 <- results43 %>% filter(warning_message=="")

# Round 44 - Pattern 32 but scale everything by 0.5
problems43 <- getProblems(results43)
stacked_boots44 <- getStack(problems43) 
results44 <- attempt(stacked_boots44, c(0.5, 0.4, 
                                        1, 0.1, 0.1, 0.1, 0.000005, 0.000005, 0.000005, 0.00005, 0.00005, 0.00005, 0.005,
                                        0, 0.1, 0.1, 0.1, 0.000005, 0.000005, 0.000005, 0.00005, 0.00005, 0.00005, 0.005))
converged44 <- results44 %>% filter(warning_message=="")

# Round 45 - Random-ish but structured pattern
problems44 <- getProblems(results44)
stacked_boots45 <- getStack(problems44) 
results45 <- attempt(stacked_boots45, c(0.5, 0.4, 
                                        0.1, 0.3, 0.05, 0.2, 0.002, 0.008, 0.001, 0.015, 0.003, 0.007, 0.04,
                                        0, 0.3, 0.05, 0.2, 0.002, 0.008, 0.001, 0.015, 0.003, 0.007, 0.04))
converged45 <- results45 %>% filter(warning_message=="")

# Round 46 - Third param 3, but everything else very different from successful rounds
problems45 <- getProblems(results45)
stacked_boots46 <- getStack(problems45) 
results46 <- attempt(stacked_boots46, c(0.5, 0.4, 
                                        3, 0.5, 0.01, 0.5, 0.0001, 0.01, 0.0001, 0.001, 0.1, 0.001, 0.2,
                                        1, 0.5, 0.01, 0.5, 0.0001, 0.01, 0.0001, 0.001, 0.1, 0.001, 0.2))
converged46 <- results46 %>% filter(warning_message=="")

# Round 47 - All 0.05 uniform
problems46 <- getProblems(results46)
stacked_boots47 <- getStack(problems46) 
results47 <- attempt(stacked_boots47, c(0.5, 0.4, 
                                        0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05,
                                        0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05))
converged47 <- results47 %>% filter(warning_message=="")

# Round 48 - Similar to your round 3 but with smaller interaction terms
problems47 <- getProblems(results47)
stacked_boots48 <- getStack(problems47) 
results48 <- attempt(stacked_boots48, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1))
converged48 <- results48 %>% filter(warning_message=="")

# Round 49 - Like your round 5 but with second set at 1 instead of 0
problems48 <- getProblems(results48)
stacked_boots49 <- getStack(problems48) 
results49 <- attempt(stacked_boots49, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.01,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.1, 0.1, 0.01))
converged49 <- results49 %>% filter(warning_message=="")


# Round 50 - Like your round 1 but with different interaction values
problems49 <- getProblems(results49)
stacked_boots50 <- getStack(problems49) 
results50 <- attempt(stacked_boots50, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.0001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0.01, 0.01, 0.01, 0.0001, 0.01, 0.01, 0.1))
converged50 <- results50 %>% filter(warning_message=="")

# Round 51 - Like round 2 with smaller first 3 interactions
problems50 <- getProblems(results50)
stacked_boots51 <- getStack(problems50) 
results51 <- attempt(stacked_boots51, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0.001, 0.001, 0.001, 0.0001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0.001, 0.001, 0.001, 0.0001, 0.01, 0.01, 0.1))
converged51 <- results51 %>% filter(warning_message=="")

# Round 52 - Like round 3 but with 0.05 treatments
problems51 <- getProblems(results51)
stacked_boots52 <- getStack(problems51) 
results52 <- attempt(stacked_boots52, c(0.5, 0.4, 
                                        3, 0.05, 0.05, 0.05, 0, 0, 0, 0.001, 0.01, 0.01, 0.1,
                                        1, 0.05, 0.05, 0.05, 0, 0, 0, 0.001, 0.01, 0.01, 0.1))
converged52 <- results52 %>% filter(warning_message=="")

# Round 53 - Like round 1 with 0.001 elev term
problems52 <- getProblems(results52)
stacked_boots53 <- getStack(problems52) 
results53 <- attempt(stacked_boots53, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1))
converged53 <- results53 %>% filter(warning_message=="")

# Round 54 - Like round 2 with 0.001 elev term
problems53 <- getProblems(results53)
stacked_boots54 <- getStack(problems53) 
results54 <- attempt(stacked_boots54, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1))
converged54 <- results54 %>% filter(warning_message=="")

# Round 55 - Like round 3 with 0.0001 elev term
problems54 <- getProblems(results54)
stacked_boots55 <- getStack(problems54) 
results55 <- attempt(stacked_boots55, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1))
converged55 <- results55 %>% filter(warning_message=="")

# Round 56 - Like round 4 with 0.0001 elev term
problems55 <- getProblems(results55)
stacked_boots56 <- getStack(problems55) 
results56 <- attempt(stacked_boots56, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.1, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.1, 0.1))
converged56 <- results56 %>% filter(warning_message=="")

# Round 57 - Like round 1 with 0.005 elev term
problems56 <- getProblems(results56)
stacked_boots57 <- getStack(problems56) 
results57 <- attempt(stacked_boots57, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.01, 0.01, 0.1))
converged57 <- results57 %>% filter(warning_message=="")

# Round 58 - Like round 2 with 0.005 elev term
problems57 <- getProblems(results57)
stacked_boots58 <- getStack(problems57) 
results58 <- attempt(stacked_boots58, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.01, 0.01, 0.1))
converged58 <- results58 %>% filter(warning_message=="")

# Round 59 - Like round 3 with 0.00001 elev term
problems58 <- getProblems(results58)
stacked_boots59 <- getStack(problems58) 
results59 <- attempt(stacked_boots59, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.00001, 0.01, 0.01, 0.1,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.00001, 0.01, 0.01, 0.1))
converged59 <- results59 %>% filter(warning_message=="")

# Round 60 - Like round 1 with 0.05 age and 0.05 last param
problems59 <- getProblems(results59)
stacked_boots60 <- getStack(problems59) 
results60 <- attempt(stacked_boots60, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged60 <- results60 %>% filter(warning_message=="")

# Round 61 - Like round 2 with 0.05 age and 0.05 last param
problems60 <- getProblems(results60)
stacked_boots61 <- getStack(problems60) 
results61 <- attempt(stacked_boots61, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged61 <- results61 %>% filter(warning_message=="")

# Round 62 - Like round 3 with 0.05 age and 0.05 last param
problems61 <- getProblems(results61)
stacked_boots62 <- getStack(problems61) 
results62 <- attempt(stacked_boots62, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05))
converged62 <- results62 %>% filter(warning_message=="")

# Round 63 - Like round 4 with 0.05 age and 0.05 last param
problems62 <- getProblems(results62)
stacked_boots63 <- getStack(problems62) 
results63 <- attempt(stacked_boots63, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05))
converged63 <- results63 %>% filter(warning_message=="")

# Round 64 - Like round 1 with 0.2 age terms
problems63 <- getProblems(results63)
stacked_boots64 <- getStack(problems63) 
results64 <- attempt(stacked_boots64, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.2, 0.2, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.2, 0.2, 0.1))
converged64 <- results64 %>% filter(warning_message=="")

# Round 65 - Like round 2 with 0.2 age terms
problems64 <- getProblems(results64)
stacked_boots65 <- getStack(problems64) 
results65 <- attempt(stacked_boots65, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.2, 0.2, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.2, 0.2, 0.1))
converged65 <- results65 %>% filter(warning_message=="")

# Round 66 - Like round 3 with 0.2 age terms
problems65 <- getProblems(results65)
stacked_boots66 <- getStack(problems65) 
results66 <- attempt(stacked_boots66, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.2, 0.2, 0.1,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.2, 0.2, 0.1))
converged66 <- results66 %>% filter(warning_message=="")

# Round 67 - Like round 4 with 0.2 age terms
problems66 <- getProblems(results66)
stacked_boots67 <- getStack(problems66) 
results67 <- attempt(stacked_boots67, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.2, 0.2, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.2, 0.2, 0.1))
converged67 <- results67 %>% filter(warning_message=="")

# Round 68 - Like round 1 with third param at 2
problems67 <- getProblems(results67)
stacked_boots68 <- getStack(problems67) 
results68 <- attempt(stacked_boots68, c(0.5, 0.4, 
                                        2, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1))
converged68 <- results68 %>% filter(warning_message=="")

# Round 69 - Like round 2 with third param at 2
problems68 <- getProblems(results68)
stacked_boots69 <- getStack(problems68) 
results69 <- attempt(stacked_boots69, c(0.5, 0.4, 
                                        2, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.1))
converged69 <- results69 %>% filter(warning_message=="")

# Round 70 - Like round 3 with both third params at 2
problems69 <- getProblems(results69)
stacked_boots70 <- getStack(problems69) 
results70 <- attempt(stacked_boots70, c(0.5, 0.4, 
                                        2, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1,
                                        2, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.01, 0.01, 0.1))
converged70 <- results70 %>% filter(warning_message=="")

# Round 71 - Like 60 but with 0.001 elev term
problems70 <- getProblems(results70)
stacked_boots71 <- getStack(problems70) 
results71 <- attempt(stacked_boots71, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.001, 0.05, 0.05, 0.05))
converged71 <- results71 %>% filter(warning_message=="")

# Round 72 - Like 60 but with 0.005 elev term
problems71 <- getProblems(results71)
stacked_boots72 <- getStack(problems71) 
results72 <- attempt(stacked_boots72, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.005, 0.05, 0.05, 0.05))
converged72 <- results72 %>% filter(warning_message=="")

# Round 73 - Like 60 but with 0.00001 elev term
problems72 <- getProblems(results72)
stacked_boots73 <- getStack(problems72) 
results73 <- attempt(stacked_boots73, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.00001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.00001, 0.05, 0.05, 0.05))
converged73 <- results73 %>% filter(warning_message=="")

# Round 74 - Like 60 but with third param at 1
problems73 <- getProblems(results73)
stacked_boots74 <- getStack(problems73) 
results74 <- attempt(stacked_boots74, c(0.5, 0.4, 
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged74 <- results74 %>% filter(warning_message=="")

# Round 75 - Like 60 but with third param at 2
problems74 <- getProblems(results74)
stacked_boots75 <- getStack(problems74) 
results75 <- attempt(stacked_boots75, c(0.5, 0.4, 
                                        2, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged75 <- results75 %>% filter(warning_message=="")

# Round 76 - Like 60 but with third param at 3
problems75 <- getProblems(results75)
stacked_boots76 <- getStack(problems75) 
results76 <- attempt(stacked_boots76, c(0.5, 0.4, 
                                        3, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged76 <- results76 %>% filter(warning_message=="")

# Round 77 - Like 60 but with 0.02 for age and last param
problems76 <- getProblems(results76)
stacked_boots77 <- getStack(problems76) 
results77 <- attempt(stacked_boots77, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.02, 0.02, 0.02,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.02, 0.02, 0.02))
converged77 <- results77 %>% filter(warning_message=="")

# Round 78 - Like 60 but with 0.1 for age and last param
problems77 <- getProblems(results77)
stacked_boots78 <- getStack(problems77) 
results78 <- attempt(stacked_boots78, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.1, 0.1,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.1, 0.1))
converged78 <- results78 %>% filter(warning_message=="")

# Round 79 - Like 60 but with 0.01 for age and last param
problems78 <- getProblems(results78)
stacked_boots79 <- getStack(problems78) 
results79 <- attempt(stacked_boots79, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.01,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.01, 0.01, 0.01))
converged79 <- results79 %>% filter(warning_message=="")

# Round 80 - Like 60 but with 0.2 treatments
problems79 <- getProblems(results79)
stacked_boots80 <- getStack(problems79) 
results80 <- attempt(stacked_boots80, c(0.5, 0.4, 
                                        0, 0.2, 0.2, 0.2, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.2, 0.2, 0.2, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged80 <- results80 %>% filter(warning_message=="")

# Round 81 - Like 60 but with 0.05 treatments
problems80 <- getProblems(results80)
stacked_boots81 <- getStack(problems80) 
results81 <- attempt(stacked_boots81, c(0.5, 0.4, 
                                        0, 0.05, 0.05, 0.05, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.05, 0.05, 0.05, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged81 <- results81 %>% filter(warning_message=="")

# Round 82 - Like 60 but with 0.15 treatments
problems81 <- getProblems(results81)
stacked_boots82 <- getStack(problems81) 
results82 <- attempt(stacked_boots82, c(0.5, 0.4, 
                                        0, 0.15, 0.15, 0.15, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.15, 0.15, 0.15, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged82 <- results82 %>% filter(warning_message=="")

# Round 83 - Like 60 with second set third param at 1
problems82 <- getProblems(results82)
stacked_boots83 <- getStack(problems82) 
results83 <- attempt(stacked_boots83, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged83 <- results83 %>% filter(warning_message=="")

# Round 84 - Like 60 with both third params at 1
problems83 <- getProblems(results83)
stacked_boots84 <- getStack(problems83) 
results84 <- attempt(stacked_boots84, c(0.5, 0.4, 
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        1, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged84 <- results84 %>% filter(warning_message=="")

# Round 85 - Like 60 but asymmetric age terms
problems84 <- getProblems(results84)
stacked_boots85 <- getStack(problems84) 
results85 <- attempt(stacked_boots85, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.05, 0.05,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.1, 0.05, 0.05))
converged85 <- results85 %>% filter(warning_message=="")

# Round 86 - Like 60 with 0.03 for age and last param
problems85 <- getProblems(results85)
stacked_boots86 <- getStack(problems85) 
results86 <- attempt(stacked_boots86, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.03, 0.03, 0.03,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.03, 0.03, 0.03))
converged86 <- results86 %>% filter(warning_message=="")

# Round 87 - Like 60 with 0.07 for age and last param
problems86 <- getProblems(results86)
stacked_boots87 <- getStack(problems86) 
results87 <- attempt(stacked_boots87, c(0.5, 0.4, 
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.07, 0.07, 0.07,
                                        0, 0.1, 0.1, 0.1, 0, 0, 0, 0.0001, 0.07, 0.07, 0.07))
converged87 <- results87 %>% filter(warning_message=="")

# Round 88 - Like 60 with asymmetric treatments
problems87 <- getProblems(results87)
stacked_boots88 <- getStack(problems87) 
results88 <- attempt(stacked_boots88, c(0.5, 0.4, 
                                        0, 0.05, 0.1, 0.15, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05,
                                        0, 0.05, 0.1, 0.15, 0, 0, 0, 0.0001, 0.05, 0.05, 0.05))
converged88 <- results88 %>% filter(warning_message=="")




############### combine all converged M, B combinations

converged_names <- paste0("converged", c("", 2:88))
converged_all <- do.call(rbind, mget(converged_names))

write.csv(converged_all, "/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/converged_all16JUL26_1.csv")


nrow(converged_all) 

################# Corrected prevalence

pointest <- mean(converged_all$X2)
pointest

avg_spec <- mean(converged_all$avg_sp)
avg_spec


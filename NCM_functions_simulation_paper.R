# This file contains all of the functions used in the fitting of the neutral community model (NCM) to abundance data

# required packages 
library(sads)
library(tidyr) # for tidyr::crossing 
library(phyloseq)
library(vegan)
library(gtools)
library(dplyr)
library(Hmisc)
library(reshape2)
library(ggplot2)
library(svglite)
library(patchwork)
library(pracma)
library(scales)
library(smplot2)

# Preparing abundance data to be analyzed via NCM. 
NCM_sample_prep <- function(samplesize, target, source, correction = T, verbose = T, meta = F){
  # inputs # 
  # samplesize: sample size (# of reads in each sample) used to normalize the abundance tables
  # target: abundance table for the local/island community as a subsetted phyloseq object
  # source: abundance table for the source/mainland community as a subsetted phyloseq object
  # correction: averaging the abundances for very rare taxa can result in average relative abundances below  
  #             detection limit (1/sample size), this may add noise to NCM inference. Setting to TRUE 
  #             removes those noisy OTUs/ASVs from the analysis. 
  # verbose: if TRUE, prints summary of sample prep methods to console
  # meta: Setting to TRUE, the metacommunity (local community) is considered to be the source community of the system
  
  # outputs # 
  # a list consisting of the following elements: 
  # $Neutral_df: a table containing the means and variances of relative abundances, and their occurrence
  #                   frequences for the shared species between input source and target communities
  # $summary: summary of the sample prep process 
  # $source_only: OTUs/ASVs only seen in the source community
  # $target_only: OTUs/ASVs only seen in the target communty
  # $df: data for all species
  # $df_c: data for all species with relative abundance above detection limit d (d = 1/sample size)
  
  # convert data to relative abundance
  ra_target <- transform_sample_counts(target, function(x) x/sum(x))#t(apply(target, 1, function(x) x/sum(x)))
  ra_source <- transform_sample_counts(source, function(x) x/sum(x))#t(apply(source, 1, function(x) x/sum(x)))
  
  # get abundance tables from phyloseq object
  targettable <- as.matrix(otu_table(ra_target))#as.data.frame(ra_target)
  sourcetable <- as.matrix(otu_table(ra_source))#as.data.frame(ra_source)
  
  if(meta){
    sourcetable <- targettable #rbind(targettable, sourcetable)
  }
  
  # determine average relative abundances, variances in RA, sample occurrence frequencies for each taxa in each sample
  allOTUs      <- colnames(targettable) 
  
  t_freq <- apply((1 * (targettable > 0)), 2, mean) # frequency in target
  # t_abun <- apply(targettable, 2, function(x) mean(x, trim = 0.1)) # mean relative abundance in target
  t_abun <- apply(targettable, 2, mean) # mean relative abundance in target
  t_var  <- apply(targettable, 2, var) # observed variance in target community relative abundances

  
  s_freq <- apply((1 * (sourcetable > 0)), 2, mean) # frequency in source
  # s_abun <- apply(sourcetable, 2, function(x) mean(x, trim = 0.1)) # mean relative abundance in source
  s_abun <- apply(sourcetable, 2, mean) # mean relative abundance in source
  s_var  <- apply(sourcetable, 2, var) # observed variance in source community relative abundances
  
  col_ind <- seq(1:ncol(targettable))
  
  # Make a dataframe out of the whole thing 
  df <- data.frame(column_index = col_ind,
                   otu_name = allOTUs,
                   target_frequency = t_freq,
                   target_abundance = t_abun,
                   target_variance = t_var,
                   source_frequency = s_freq,
                   source_abundance = s_abun,
                   source_variance = s_var)
  
  shared <- df[which(df$source_frequency > 0 & df$target_frequency > 0), ]
  s_only <- df[which(df$source_frequency > 0 & df$target_frequency == 0), ]
  t_only <- df[which(df$source_frequency == 0 & df$target_frequency > 0), ]
  
  
  if(correction){
    shared_low <- shared[shared$source_abundance < 1/samplesize, ]
    shared <- shared[shared$source_abundance >= 1/samplesize, ]
  }

  
  if(verbose){
    if(correction){
      print("taxa below detection limit (1/sample size) are not considered for analysis")
      print(paste("# of shared taxa:", dim(shared)[1] + dim(shared_low)[1]))
    } else {
      print("no abundance correction is being used")
      print(paste("# of shared taxa:", dim(shared)[1]))}
    
    print(paste("number of shared taxa above detection limit:", dim(shared)[1]))
    print(paste("Abundance in shared community (%)", round(sum(shared$target_abundance) * 100, 2)))
    print(paste("number of source-only taxa:", dim(s_only)[1]))
    print(paste("number of target-only taxa:", dim(t_only)[1]))
    }
  
  summ <- setNames(c(ifelse(correction, dim(shared)[1] + dim(shared_low)[1], dim(shared)[1]), 
                     dim(shared)[1], 
                     round(sum(shared$target_abundance) * 100, 2), 
                     dim(s_only)[1], 
                     dim(t_only)[1]),
                   c("all shared taxa", 
                     "shared taxa corrected", 
                     "abundance shared", 
                     "source only taxa", 
                     "target only taxa"))
  
  out <- list(shared, summ, s_only, t_only, df, targettable, sourcetable)
  
  names(out) <- c("neutral_df", "summary", "source_only", "target_only", "all_data")
  
  return(out)
}

# neutral dataframe for simulation 
NCM_sample_prep_sim <- function(samplesize, target, source, correction = T, verbose = T, meta = F, cutoff = 1){
  # inputs # 
  # samplesize: sample size (# of reads in each sample) used to normalize the abundance tables
  # target: abundance table for the target/island community
  # source: abundance table for the source/mainland community
  # correction: averaging the abundances for very rare taxa can result in average relative abundances below  
  #             detection limit (1/sample size), this may add noise to NCM inference. Setting to TRUE 
  #             removes those noisy OTUs/ASVs from the analysis. 
  # verbose: if TRUE, prints summary of sample prep to console, steps like rarefaction are also verbose
  # meta: the metacommunity is considered to be the source community of the system
  
  # outputs # 
  # a list consisting of the following elements: 
  # $Neutral_df: a table containing the means and variances of relative abundances, and their occurrence
  #                   frequences for the shared species between input source and target communities
  # $summary: summary of the sample prep process 
  # $source_only: OTUs/ASVs only seen in the source community
  # $target_only: OTUs/ASVs only seen in the target communty
  # $df: data for all species
  # $df_c: data for all species with relative abundance above detection limit d (d = 1/sample size)
  
  # convert data to relative abundance
  ra_target <- t(apply(target, 1, function(x) x/sum(x)))
  ra_source <- t(apply(source, 1, function(x) x/sum(x)))
  
  # get abundance tables from phyloseq object
  targettable <- as.data.frame(ra_target)
  sourcetable <- as.data.frame(ra_source)
  
  if(meta){
    sourcetable <- targettable #rbind(targettable, sourcetable)
  }
  
  # determine average relative abundances, variances in RA, sample occurrence frequencies for each taxa in each sample
  allOTUs      <- colnames(targettable) 
  
  t_freq <- apply((1 * (targettable > 0)), 2, mean) # frequency in target
  # t_abun <- apply(targettable, 2, function(x) mean(x, trim = 0.1)) # mean relative abundance in target
  t_abun <- apply(targettable, 2, mean) # mean relative abundance in target
  t_var  <- apply(targettable, 2, var) # observed variance in target community relative abundances
  
  
  s_freq <- apply((1 * (sourcetable > 0)), 2, mean) # frequency in source
  # s_abun <- apply(sourcetable, 2, function(x) mean(x, trim = 0.1)) # mean relative abundance in source
  s_abun <- apply(sourcetable, 2, mean) # mean relative abundance in source
  s_var  <- apply(sourcetable, 2, var) # observed variance in source community relative abundances
  
  col_ind <- seq(1:ncol(targettable))
  
  # Make a dataframe out of the whole thing 
  df <- data.frame(column_index = col_ind,
                   otu_name = allOTUs,
                   target_frequency = t_freq,
                   target_abundance = t_abun,
                   target_variance = t_var,
                   source_frequency = s_freq,
                   source_abundance = s_abun,
                   source_variance = s_var,
                   alpha = t_abun - s_abun)
  
  shared <- df[which(df$source_frequency > 0 & df$target_frequency > 0), ]
  s_only <- df[which(df$source_frequency > 0 & df$target_frequency == 0), ]
  t_only <- df[which(df$source_frequency == 0 & df$target_frequency > 0), ]
  
  
  if(correction){
    # shared_low <- shared[shared$source_abundance < 10/samplesize, ]
    # shared <- shared[shared$source_abundance >= 10/samplesize, ]
    shared_low <- shared[shared$source_abundance < cutoff/samplesize, ]
    shared <- shared[shared$source_abundance >= cutoff/samplesize, ]
  }
  
  
  if(verbose){
    if(correction){
      print("taxa below detection limit (1/sample size) are not considered for analysis")
      print(paste("# of shared taxa:", dim(shared)[1] + dim(shared_low)[1]))
    } else {
      print("no abundance correction is being used")
      print(paste("# of shared taxa:", dim(shared)[1]))}
    
    print(paste("number of shared taxa above detection limit:", dim(shared)[1]))
    print(paste("Abundance in shared community (%)", round(sum(shared$target_abundance) * 100, 2)))
    print(paste("number of source-only taxa:", dim(s_only)[1]))
    print(paste("number of target-only taxa:", dim(t_only)[1]))
  }
  
  summ <- setNames(c(ifelse(correction, dim(shared)[1] + dim(shared_low)[1], dim(shared)[1]), 
                     dim(shared)[1], 
                     round(sum(shared$target_abundance) * 100, 2), 
                     dim(s_only)[1], 
                     dim(t_only)[1]),
                   c("all shared taxa", 
                     "shared taxa corrected", 
                     "abundance shared", 
                     "source only taxa", 
                     "target only taxa"))
  
  out <- list(shared, summ, s_only, t_only, df)
  
  names(out) <- c("neutral_df", "summary", "source_only", "target_only", "all_data")
  
  return(out)
}

# Functions used to fit NCM # 
# Occupancy fitting method
fit_occ <- function(samplesize, neutral_data, m_only = F, remove_ones = T){
  ## Inputs ##
  # samplesize: otherwise called Ns in this code, sample size (# of reads in each sample) used to normalize the abundance tables
  # neutral_data: the list output from NCM_sample_prep
  # m_only: If TRUE, fit "m"; otherwise fit "NT.m"/"Ns.m" as a compound parameter
  
  ## output ##
  # $fitting_results: fitted coefficients with confidence intervals
  # $ndf_w_preds: neutral dataframe with fitted, upper and lower limit predictions for expected sample occurrence frequencies 
  require(minpack.lm)
  require(Hmisc)
  require(stats4)
  require(boot)
  
  ndf <- neutral_data$neutral_df
 
   # correction for species that occupy all samples 
  if(remove_ones){
    ndf <- ndf[ndf$target_frequency < 1, ]
  }
  
  Ns <- samplesize
  d <- 1/Ns
  freq <- ndf$target_frequency
  p <- ndf$source_abundance
  
  if(m_only){
    print(paste("fitting params: sample size =", Ns, ", d =", d))
    m.fit <- nlsLM(freq ~ pbeta(d, shape1 = Ns*m*p, shape2 = Ns*m*(1-p), lower.tail = F), 
                   upper = 1, lower = 0, start = list(m = 1/Ns))
    
    reg <- coef(m.fit)
    conf <- confint(m.fit)
    
    pred <- pbeta(d, shape1 = Ns*coef(m.fit)*p, shape2 = Ns*coef(m.fit)*(1-p), lower.tail = F)
    pred_LL <- pbeta(d, shape1 = Ns*conf[1]*p, shape2 = Ns*conf[1]*(1-p), lower.tail = F)
    pred_UL <- pbeta(d, shape1 = Ns*conf[2]*p, shape2 = Ns*conf[2]*(1-p), lower.tail = F)
    } else {
      print(paste("fitting params: sample size =", Ns, ", d =", d))
      m.fit <- nlsLM(freq ~ pbeta(d, shape1 = Nsm*p, shape2 = Nsm*(1-p), lower.tail = F), 
                     lower = 0, start = list(Nsm = 1))
      
      reg <- coef(m.fit)
      
    
      conf <- tryCatch({confint(m.fit)}, 
                       error = function(e) {c(coef(m.fit), coef(m.fit))})
      
      pred <- pbeta(d, shape1 = coef(m.fit)*p, shape2 = coef(m.fit)*(1-p), lower.tail = F)
      pred_LL <- pbeta(d, shape1 = conf[1]*p, shape2 = conf[1]*(1-p), lower.tail = F)
      pred_UL <- pbeta(d, shape1 = conf[2]*p, shape2 = conf[2]*(1-p), lower.tail = F)
    }
  
 
  ndf$predicted_freq <- pred
  ndf$pred_LL <- pred_LL
  ndf$pred_UL <- pred_UL 
  
  Rsq <- 1 - (sum((ndf$predicted_freq - ndf$target_frequency)^2) /
                sum((mean(ndf$target_frequency) - ndf$target_frequency)^2))
  
  shared_abund <- neutral_data$summary["abundance shared"]
  
  results <- setNames(c(reg, conf, Rsq, Ns, d, shared_abund),
                      c("fit", "LL", "UL", "Rsq", "sample size", "detection limit", "shared abundance"))

  out <- list(results, ndf, m.fit) 
  names(out) <- c("fitting_results", "ndf_w_preds", "model_fit")
  
  return(out)
  }

# Variance fitting method 
fit_var <- function(samplesize, neutral_data, m_only = F, log = F){
  # Inputs #
  # samplesize: otherwise called Ns in this code, sample size (# of reads in each sample) used to normalize the abundance tables
  # neutral_data: the list output from NCM_sample_prep
  # m_only: If TRUE, fit "m"; otherwise fit "NTm"/"Nsm" as a compound parameter
  
  # output #
  # $fitting_results: fitted coefficients with confidence intervals 
  # $ndf_w_preds: neutral dataframe with fitted, upper and lower limit predictions for expected variance in relative abundance 
  
  require(minpack.lm)
  require(Hmisc)
  require(stats4)
  require(boot)
  
  ndf <- neutral_data$neutral_df
  
  Ns <- samplesize
  d <- 1/Ns
  var <- ndf$target_variance
  p <- ndf$source_abundance
  
  if(m_only){
    print(paste("fitting params: sample size =", Ns, ", d =", d))
    m.fit <- nlsLM(var ~ (p*(1-p)/((Ns*m) + 1)),
                   upper = 1, lower = 0, start = list(m = 1/Ns))
    # m.fit <- nlsLM(var ~ (p*(1-p)/((Ns*m) + 1)), 
    #                upper = 1, lower = 0, start = list(m = 1/Ns), weights = 1/var)
    
    reg <- coef(m.fit)
    conf <- confint(m.fit)
    
    pred <- (p*(1-p)/((Ns*reg) + 1))
    pred_LL <- (p*(1-p)/((Ns*conf[1]) + 1))
    pred_UL <- (p*(1-p)/((Ns*conf[2]) + 1))
    } else {
      print(paste("fitting params: sample size =", Ns, ", d =", d))
     
      # m.fit <- nlsLM(sqrt(var) ~ sqrt((p*(1-p)/(Nsm + 1))),
      #                lower = 0, start = list(Nsm = 1))
      # m.fit <- nlsLM(var ~ (p*(1-p)/((Nsm + 1))),
      #                lower = 0, start = list(Nsm = 1), weights = 1/(var))
      if(log){
        m.fit <- nlsLM(log(var) ~ log((p*(1-p)/(Nsm + 1))),
                       lower = 0, start = list(Nsm = 1))
      } else {
        m.fit <- nlsLM(var ~ (p*(1-p)/(Nsm + 1)) + (p*(1-p)/(Ns)),
                       lower = 0, start = list(Nsm = 1))
      }
      
      reg <- coef(m.fit)
      conf <- tryCatch(confint(m.fit),
                       error = function(e) c(NA, NA))
      
      pred <- (p*(1-p)/((reg) + 1)) + (p*(1-p)/(Ns))
      pred_LL <- (p*(1-p)/((conf[1]) + 1)) + (p*(1-p)/(Ns))
      pred_UL <- (p*(1-p)/((conf[2]) + 1)) + (p*(1-p)/(Ns))
    }

  
  ndf$predicted_var <- pred
  ndf$predvar_LL <- pred_LL
  ndf$predvar_UL <- pred_UL 
  
  
  Rsq <- 1 - (sum((ndf$predicted_var - ndf$target_variance)^2) /
                sum((mean(ndf$target_variance) - ndf$target_variance)^2))
  
  shared_abund <- neutral_data$summary["abundance shared"]
  
  results <- setNames(c(reg, conf, Rsq, Ns, d, shared_abund),
                      c("fit", "LL", "UL", "Rsq", "sample size", "detection limit", "shared abundance"))
  
  #results <- as.numeric(format(results, scientific = F)) # prevent scientific notation on numbers, for readability 
  
  out <- list(results, ndf, m.fit) 
  names(out) <- c("fitting_results", "ndf_w_preds", "model_fit")
  
  return(out)
}

# Dirichlet Multinomial Loglikelihood fitting
fit_DMLL <- function(neutral_data, target, N, plot = F, maxNTm = 1E5){
  # Fitting via multinomial-dirichlet log likelihood method
  # search over LL space to determine Ntm that maximizes LL
  fit_DMLL <- optimize(loglik_ntm, interval = c(1, 1E5),
                       neutral_data = neutral_data, target = target, N = N,
                       upper = maxNTm, maximum = T, tol = 0.01) 
  
  if(plot){
    Ntms <- 10 ^ seq(1, log10(maxNTm), length.out = 100)
    LLs <- sapply(Ntms, loglik_ntm, target = target, neutral_data = neutral_data, N = N)
    plot(x = Ntms, y = LLs, log = 'x')
    abline(v = fit_DMLL$maximum, col = "purple3")
  }
  
  
  return(fit_DMLL)
}


loglik_ntm <- function(Ntm, neutral_data, target, N) {
  ndf <- neutral_data$neutral_df
  
  # Precompute constants
  constant <- log(N) + lgamma(Ntm) + lgamma(N) - lgamma(Ntm + N)

  # Function to compute log-likelihood for a single row
  compute_row_LL <- function(tar_row) {
    xi <- tar_row[ndf$column_index] # already puts abundances in correct order as pi in ndf 
    pi <- ndf$source_abundance
    
    # Filter out zero entries in xi
    non_zero_mask <- xi > 0
    xi <- xi[non_zero_mask]
    pi <- pi[non_zero_mask]
    
    if (length(xi) == 0) return(0)  # Skip if no non-zero entries
    
    # Compute LL summation for this row
    summand <- constant - sum(log(xi) + lgamma(Ntm * pi) + lgamma(xi) - lgamma((Ntm * pi) + xi))
    
    return(summand)
  }
  
  # Apply the row-wise computation
  LL <- sum(apply(target, 1, compute_row_LL))
  return(LL)
}


depth_profile_ncm <- function(ps_target, ps_source, samplesizes, reps, metacommunity = F, correction = T){
  results <- data.frame(fit = numeric(0), upper = numeric(0), lower = numeric(0),
                        shared_species = numeric(0), sample_size = numeric(0), source_samples = numeric(0), 
                        target_samples = numeric(0), method = character(0))
  
  for(R in 1:length(samplesizes)){
    for(i in 1:reps){
      target_rare <- rarefy_even_depth(ps_target, sample.size = samplesizes[R], trimOTUs = F)
      source_rare <- rarefy_even_depth(ps_source, sample.size = samplesizes[R], trimOTUs = F)
      
      neutral_data <- NCM_sample_prep(samplesize = samplesizes[R], target = target_rare, source = source_rare, correction = correction,
                                      verbose = F, meta = metacommunity)
      ncm_occ <- fit_occ(samplesize = samplesizes[R], neutral_data = neutral_data, m_only = F)
      results <- rbind(results, list(fit = ncm_occ$fitting_results[1], upper = ncm_occ$fitting_results[3], 
                                     lower = ncm_occ$fitting_results[2], shared_species = neutral_data$summary[1], 
                                     sample_size = samplesizes[R], source_samples = nsamples(source_rare),
                                     target_samples = nsamples(target_rare), method = "occupancy"))
      ncm_var <- fit_var(samplesize = samplesizes[R], neutral_data = neutral_data, m_only = F)
      results <- rbind(results, list(fit = ncm_var$fitting_results[1], upper = ncm_var$fitting_results[3], 
                                     lower = ncm_var$fitting_results[2], shared_species = neutral_data$summary[1], 
                                     sample_size = samplesizes[R], source_samples = nsamples(source_rare),
                                     target_samples = nsamples(target_rare), method = "variance"))
      ncm_LL  <- fit_DMLL(neutral_data = neutral_data, target = as.matrix(otu_table(target_rare)), N = samplesizes[R], plot = F)
      results <- rbind(results, list(fit = ncm_LL$maximum, upper = NA, 
                                     lower = NA, shared_species = neutral_data$summary[1], 
                                     sample_size = samplesizes[R], source_samples = nsamples(source_rare), 
                                     target_samples = nsamples(target_rare), method = "DM-LL"))
    }
  }
  return(results)
}

fit_pertaxa_occupancy <- function(ndf, samplesize) {
  d <- 1/samplesize
  data <- ndf$neutral_df
  
  freq <- data$target_frequency
  pi <- data$source_abundance
  var <- data$target_variance
  
  fitted_NTm_values <- numeric(length(freq))
  fit_errors <- numeric(length(freq))
  
  for (i in 1:length(freq)){
    current_freq <- freq[i]
    current_p <- pi[i]
    current_v <- var[i]
    d = 1/samplesize
    
    # Create a data frame for the current iteration
    dat <- data.frame(f = current_freq, p = current_p, d = d, v = current_v)
    
    fit <- tryCatch({
      optimize(f = function(NTm) (dat$f - pbeta(dat$d, NTm * dat$p, NTm*(1 - dat$p), lower.tail = F))^2, 
               interval = c(0, samplesize))
    }, error = function(e) {
      return(NA)
    })
    # Store the estimated value of 'm' for the current element
    if(is.list(fit)){
      fitted_NTm_values[i] <- fit$minimum
      fit_errors[i] <- fit$objective
    } else {
      fitted_NTm_values[i] <- NA
      fit_errors[i] <- NA
    }
  }
  
  data$NTm <- fitted_NTm_values
  data$fitting_error <- fit_errors
  
  return(data)
}

fit_pertaxa_variance <- function(ndf, samplesize) {
  d <- 1/samplesize
  data <- ndf$neutral_df
  
  freq <- data$target_frequency
  pi <- data$source_abundance
  var <- data$target_variance
  
  fitted_NTm_values <- numeric(length(freq))
  fit_errors <- numeric(length(freq))
  
  for (i in 1:length(freq)){
    current_freq <- freq[i]
    current_p <- pi[i]
    current_v <- var[i]
    d = 1/samplesize
    
    # Create a data frame for the current iteration
    dat <- data.frame(f = current_freq, p = current_p, d = d, v = current_v)
    
    fit <- tryCatch({
      optimize(f = function(NTm) (dat$v - (dat$p*(1-dat$p)/(NTm + 1)))^2,
               interval = c(0, samplesize))
    }, error = function(e) {
      return(NA)
    })
    # Store the estimated value of 'm' for the current element
    if(is.list(fit)){
      fitted_NTm_values[i] <- fit$minimum
      fit_errors[i] <- fit$objective
    } else {
      fitted_NTm_values[i] <- NA
      fit_errors[i] <- NA
    }
  }
  
  data$NTm <- fitted_NTm_values
  data$fitting_error <- fit_errors
  data$NTm_var_analytical <- (data$source_abundance*(1-data$source_abundance)/(data$target_variance))-1
  
  return(data)
}


# Mass balance method
mbm <- function(ncm_results, srt, hrt, X_inf, X_as){
  # this function estimates growth rates of each taxa using a mass balance method (MBM)
  # See Supplementary for details and derivation, 
  # or see Dottorini et al 2021 (10.1073/pnas.2021589118) page 9 and 10.
  
  # inputs # 
  # ncm_results: results from ncm fitting (see fit_occ or fit_var depending on was used)
  # srt: Solid Retention Time (in days)
  # hrt: Hydraulic Retention Time (in hours)
  # X_inf: Estimated cell concentration/L in influent wastewater
  # X_as: Estimated cell concentration/L in activated sludge
  
  # outputs #
  # A list containing the following elements:
  # $fitting_results: initial ncm fitting results
  # $ndf_w_preds: dataframe containing predicted values from first fit, and taxa growth rates
  # $ndf_nongrowing: subsetted ndf_w_preds containing only non-growing taxa
  # $ndf_growing: subsetted ndf_w_preds containing only growing taxa
  # $params: input values used to calculate growth rates via MBM
  params <- setNames(c(srt, hrt, X_inf, X_as),
                     c("SRT", "HRT", "X_inf", "X_as"))
  
  if(any(is.na(params))){
    stop("some/all mbm parameters are missing")
    }
  
  ndf <- ncm_results$ndf_w_preds
  ndf$pi_ratio <- ndf$source_abundance/ndf$target_abundance
  ndf$growth_rate <- 1/srt - ((24/hrt) * (X_inf/X_as) *(ndf$pi_ratio))
  ndf$growth_category <- ifelse(ndf$growth_rate > 0, yes = "growing", no = "non-growing") |> as.factor()
  
  ncm_results$ndf_w_preds <- ndf
  ncm_results$ndf_nongrowing <- ndf[ndf$growth_rate <= 0, ]
  ncm_results$ndf_growing <- ndf[ndf$growth_rate > 0, ]
  ncm_results$mbm_params <- params
  
  return(ncm_results)
  }

# plotting functions # 
plot_occupancy <- function(ndf_w_preds, post_mbm, title){
  require(ggplot2)
  
  if(post_mbm){
    category_colours <- c("growing" = "#1b9e7790", "non-growing" = "#7570b390")
    p <-  ggplot(ndf_w_preds) + aes(x = source_abundance * 100) +
          geom_point(aes(y = target_frequency * 100, colour = growth_category)) + 
          geom_line(aes(y = predicted_freq * 100), colour = "#000000") +
          geom_line(aes(y = pred_LL * 100), color = "#00000070", linetype = "dashed") +
          geom_line(aes(y = pred_UL * 100), color = "#00000070", linetype = "dashed") + 
          coord_trans(x = "log") + scale_x_continuous(breaks = c(1E-5, 1E-4, 1E-3, 1E-2, 1E-1, 1, 10), 
                                                      labels = c("0.00001", "0.0001", "0.001", "0.01", "0.1", "1", "10")) + 
          xlab("Mean Relative Abundance (%)") + ylab("Sample Occupancy (%)") + ylim(c(0, 100)) + 
          theme_bw() + ggtitle(title) + scale_color_manual(values = category_colours)
  } else {
    ndf_w_preds$pred_category <- rep("neutral", dim(ndf_w_preds)[1])
    ndf_w_preds$pred_category[ndf_w_preds$target_frequency < ndf_w_preds$pred_LL] <- "selected against"
    ndf_w_preds$pred_category[ndf_w_preds$target_frequency > ndf_w_preds$pred_UL] <- "selected for"
    pred_colours <- c("neutral" = "#858383CC", "selected against" = "#440154CC", "selected for" = "#55C667CC")
    p <-  ggplot(ndf_w_preds) + aes(x = source_abundance * 100) +
      geom_point(aes(y = target_frequency * 100), colour = "#85838380") + 
      geom_line(aes(y = predicted_freq * 100), colour = "#000000") +
      geom_line(aes(y = pred_LL * 100), color = "#00000070", linetype = "dashed") +
      geom_line(aes(y = pred_UL * 100), color = "#00000070", linetype = "dashed") + 
      coord_trans(x = "log") + scale_x_continuous(breaks = c(1E-5, 1E-4, 1E-3, 1E-2, 1E-1, 1, 10), 
                                                  labels = c("0.00001", "0.0001", "0.001", "0.01", "0.1", "1", "10")) + 
      xlab("Mean Relative Abundance (%)") + ylab("Sample Occupancy (%)") + ylim(c(0, 100)) +
      #scale_color_manual(values = pred_colours) + 
      theme_bw() + ggtitle(title)
    } 
  
  return(p)
}

plot_variance <- function(ndf_w_preds, post_mbm, title){
  require(ggplot2)
  
  if(post_mbm){
    category_colours <- c("growing" = "#1b9e7790", "non-growing" = "#7570b390")
    p <-  ggplot(ndf_w_preds) + aes(x = source_abundance) +
      geom_point(aes(y = target_variance, colour = growth_category)) + 
      geom_line(aes(y = predicted_var), colour = "#000000") +
      geom_line(aes(y = predvar_LL), color = "#000000BB", linetype = "dashed") +
      geom_line(aes(y = predvar_UL), color = "#000000BB", linetype = "dashed") +
      scale_y_log10() + 
      coord_trans(x = "log") + scale_x_continuous(breaks = c(1E-5, 1E-4, 1E-3, 1E-2, 1E-1, 1, 10), 
                                                  labels = c("0.00001", "0.0001", "0.001", "0.01", "0.1", "1", "10")) + 
      xlab("Mean Relative Abundance (%)") + ylab("Relative Abundance Variance") + 
      theme_bw() + ggtitle(title) + scale_color_manual(values = category_colours)
  } else {
    ndf_w_preds$pred_category <- rep("neutral", dim(ndf_w_preds)[1])
    ndf_w_preds$pred_category[ndf_w_preds$target_variance < ndf_w_preds$predvar_UL] <- "selected against"
    ndf_w_preds$pred_category[ndf_w_preds$target_variance > ndf_w_preds$predvar_LL] <- "selected for"
    pred_colours <- c("neutral" = "#858383CC", "selected against" = "#440154CC", "selected for" = "#55C667CC")
    
    p <-  ggplot(ndf_w_preds) + aes(x = source_abundance) +
      geom_point(aes(y = target_variance), color = "#858383CC") + #, colour = pred_category)) +
      #scale_color_manual(values = pred_colours) + 
      geom_line(aes(y = predicted_var), colour = "#000000") +
      geom_line(aes(y = predvar_LL), color = "#000000BB", linetype = "dashed") +
      geom_line(aes(y = predvar_UL), color = "#000000BB", linetype = "dashed") +
      scale_y_log10(limits = c(1E-9, 1E-2), n.breaks = 8) + 
      coord_trans(x = "log") + scale_x_continuous(breaks = c(1E-5, 1E-4, 1E-3, 1E-2, 1E-1, 1, 10), 
                                                  labels = c("0.00001", "0.0001", "0.001", "0.01", "0.1", "1", "10")) + 
      xlab("Mean Relative Abundance in source (%)") + ylab("Relative Abundance Variance") + 
      theme_bw() + ggtitle(title)
  } 
  
  return(p)
}
  
# Quadrant plot for ncm predictions of growth rate vs estimated growth rates via MBM 
plot_mbm_ncm_quadrant <- function(post_mbm, title){
  library(scales)
  
  sym_log_scaling <- function(base = 10) {
    trans_new(
      name = paste0("symmetric-log-", format(base)),
      transform = function(x) sign(x) * log(abs(x) + 1, base = base),
      inverse = function(x) sign(x) * (base^abs(x) - 1),
      domain = c(-Inf, Inf)
    )
  }
  
  a <- post_mbm$ndf_w_preds
  a$ncm_pred_error <- a$target_frequency - a$predicted_freq
  a$ncm_category <- ifelse(a$ncm_pred_error > 0, "selected for", "selected against") |> as.factor()
  a <- a %>% mutate(quadrant = case_when(
    a$growth_category == "growing" & a$ncm_category == "selected for" ~ "true positive",
    a$growth_category == "growing" & a$ncm_category == "selected against" ~ "false negative",
    a$growth_category == "non-growing" & a$ncm_category == "selected against" ~ "true negative",
    a$growth_category == "non-growing" & a$ncm_category == "selected for" ~ "false positive",
  ))
  
  a$quadrant <- as.factor(a$quadrant)
  
  manual_colours <- c("false positive" = "#EE6000", 
                      "false negative" = "#56B4E9", 
                      "true positive" = "#009E73", 
                      "true negative" = "#8D60DD")
  
  a_labels <- a |> 
    count(quadrant) |> 
    mutate(x = if_else(quadrant %in% c("true positive", "false negative"), Inf, -Inf),
           hjust = if_else(quadrant %in% c("true positive", "false negative"), 1, 0),
           y = if_else(quadrant %in% c("true positive", "false positive"), Inf, -Inf),
           vjust = if_else(quadrant %in% c("true positive", "false positive"), 1, 0))
  a_labels$total <- rep(dim(a)[1], dim(a_labels)[1])
  
  p <- ggplot(a) +
    geom_point(aes(x = growth_rate, y = ncm_pred_error, color = quadrant)) +
    scale_color_manual(values = manual_colours) +
    geom_hline(yintercept = 0, color = "#000000") + 
    geom_vline(xintercept = 0, color = "#000000") + 
    scale_x_continuous(trans = sym_log_scaling()) + 
    geom_label(data = a_labels,
               aes(label = paste0(n, "/", total),
                   x = x, y = y, hjust = hjust, vjust = vjust),
                   fill = NA, label.size = 0, show.legend = F, size = 2) +
    labs(title = title,
         x = paste("MBM growth rate (1/d)"),
         y = paste("NCM prediction (observed - predicted frequency) \n",
                   "Selected Against              Selected For")) +
    theme_bw() + theme(legend.title = element_blank())
  
  return(p)
}

plot_ncm_profile <- function(results, Rlim = c(5E2, 1E5)){
  library(ggplot2)
  library(smplot2)
  
  ggplot(results, aes(x = sample_size, y = fit)) + 
    #geom_line(aes(color = method), size = 0.75, alpha = 0.7) +
    geom_point(aes(color = method, fill = method), size = 2, shape = 21) + 
    # geom_smooth(aes(color = method), se = F) + 
    # geom_errorbar(aes(ymax = upper, ymin = lower, color = method), width = 0) +
    scale_color_manual(values = c("occupancy" = "#C00000", "variance" = "#156082", "DM-LL" = "#CE4ABE")) +
    scale_fill_manual(values = c("occupancy" = "#C0000050", "variance" = "#15608250", "DM-LL" = "#CE4ABE50")) +
    scale_x_continuous(trans = "log10",
                       breaks = breaks_log(base = 10),
                       labels = label_log(base = 10),
                       limits = Rlim) + 
    scale_y_continuous(trans = "log10",
                       breaks = breaks_log(base = 10, n = 6),
                       labels = label_log(base = 10),
                       limits = c(1E1, 1E20)) +
    coord_cartesian(ylim = c(1e1, 1e6)) + 
    annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
                        short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
                        long = unit(0.1, "cm")) +
    labs(y = expression(inferred~N[T]*'m'),
         x = "read depth") +
    guides(fill = "none",
           color = "none") +
    sm_minimal()
      #theme(axis.title.x = element_blank()) + 
    #theme_bw()
}
# 
# # Define function for running simulations over parameter space ####
# # Permute over parameter space, simulate and fit NCM #
# sample_and_fit_NCMs <- function(params, true_source, s = 1, method = "occupancy", sample_source = T, scale_island = F, island_NT = 1E7){
#   # inputs: parameter set as data frame (see above), 'true' source community abundances
#   # s = start position (for debugging/partial runs)
#   # method (ie what method to use for fitting?): 
#   # "occupancy" - sample occupancy-based fitting;
#   # "variance" - beta dist variance-based fitting;
#   # "loglikelihood" - likelihood based fitting
#   # sample_source: T if sampling the source community, F if using the true source community for inference
#   # outputs: data frame of fitted effective and true m values, parameters used for simulation case.
#   
#   
#   set.seed(NULL)
#   require(sads) # loaded for sads::rsad
#   require(LaplacesDemon) # loaded for LaplacesDemon::rdirichlet
#   
#   # source community
#   iww_rel <- true_source/sum(true_source)
#   
#   # Create results data frame
#   nsims <- dim(params)[1]
#   
#   #nsims = 100 # override for debugging/partial runs only 
#   
#   if(method == "loglikelihood"){
#     outputs <- c("f_NTm", "f_NTm_sd", 
#                  "sample_size", "Input_NTm", "target_samples", "source_samples", "shared species")
#   } else {
#     outputs <- c("f_NTm", "f_NTm_LL", "f_NTm_UL", "Rsq", "f_NTm_sd", "f_NTm_LL_sd", "f_NTm_UL_sd", "Rsq_sd", 
#                  "sample_size", "Input_NTm", "target_samples", "source_samples", "shared species")
#   }
#   
#   sim_ncm_results <- data.frame(matrix(nrow = nsims, ncol = length(outputs)))
#   rownames(sim_ncm_results) <- seq(1, nsims)
#   colnames(sim_ncm_results) <- outputs 
#   
#   # sim_sds <- ifelse(method == "loglikelihood", sim_ncm_results[1, ], sim_ncm_results[1:4, ])
#   
#   # if(method == "occupancy" | method == "variance"){
#   #   pertaxa_fitting <- vector("list", length(nsims))
#   # }
#   
#   # seeds <- 1:nsims*reps 
#   
#   # main routine
#   for(i in s:nsims){
#     print(paste("simulation progress (#): ", i, "of", nsims))
#     
#     ## 1. Select values for params
#     Ns            <- round(params$samplesize[i])
#     if(sample_source) source_samps <- round(params$n_source[i]) else source_samps <- NA
#     target_samps  <- round(params$n_target[i])
#     #m_true_sim  <- calc_true_m(m_hat_sim, NT, Ns) # in case m is modelled instead of Ntm
#     NTm_sim       <- params$sim_ntm[i]
#     
#     for(rep in 1:10){
#       # 2. Neutral assembly for true target community
#       assemblies <- if(sample_source) max(params$n_source) else 100 # source community assemblies to make
#       AS_sim  <- rdirichlet(n = assemblies, alpha = NTm_sim*iww_rel) # generate assembly
#       
#       ## 3. Draw samples from IWW and AS communities
#       # Source
#       if(sample_source){
#         iww_sample <- rmultinom(n = source_samps, size = Ns, prob = iww_rel)
#         
#         iww_species <- 1:nrow(iww_sample)
#         iww_otu     <- data.frame(matrix(nrow = source_samps, ncol = length(iww_species)))
#         
#         if(source_samps == 1){
#           iww_otu[1, ] <- iww_sample
#         } else {
#           for(k in 1:source_samps){
#             iww_otu[k, ] <- iww_sample[, k]
#           }
#         }
#       } else {
#         iww_otu <- data.frame(matrix(nrow = 1, ncol = length(iww_rel)))
#         iww_otu[1, ] <- iww_rel
#       }
#       
#       # Target
#       inds <- sample(1:assemblies, target_samps, replace = F) # randomly pick from instances of assemblies
#       as_otu <- data.frame(matrix(nrow = target_samps, ncol = ncol(AS_sim)))
#       
#       for(j in 1:target_samps){
#         ind <- inds[j] # pick assembly instance to sample from
#         AS_comm <- AS_sim[ind, ] # pick one of the assemblies
#         
#         if(scale_island){
#           cutoff <- 1/island_NT
#           AS_comm[which(AS_comm < cutoff)] <- 0 
#         }
#         
#         as_samp <- rmultinom(n = 1, size = Ns, prob = AS_comm) # draw abundance data
#         as_otu[j, ] <- as_samp
#       }
#       
#       # as_species  <- 1:ncol(as_otu)
#       
#       ## 5. Create NCM input data frame
#       neutral_data <- NCM_sample_prep_sim(samplesize = Ns, target = as_otu, source = iww_otu, 
#                                           correction = F, verbose = F, meta = F)
#       
#       ## 6. Fit NCM 
#       if(method == "occupancy"){
#         ncm_res <- fit_occ(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fits    <- ncm_res$fitting_results[1:4]
#         #pertaxa_fitting[[i]] <- fit_pertaxa_occupancy(ndf = neutral_data, samplesize = Ns)
#         
#         # Visualize some points
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100) & rep == 1){
#           print(plot_occupancy(ndf_w_preds = ncm_res$ndf_w_preds, post_mbm = F, title = paste("Ns =", Ns, 
#                                                                                               ", # target =", target_samps, 
#                                                                                               "set NTm =", NTm_sim,
#                                                                                               ", fitted NTm =", fits[1])))
#         }
#         
#       } else if(method == "variance"){
#         ncm_res <- fit_var(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fits    <- ncm_res$fitting_results[1:4]
#         #pertaxa_fitting[[i]] <- fit_pertaxa_variance(ndf = neutral_data, samplesize = Ns)
#         
#         # Visualize some points
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100) & rep == 1){
#           print(plot_variance(ndf_w_preds = ncm_res$ndf_w_preds, post_mbm = F, title = paste("Ns =", Ns, 
#                                                                                              ", # target =", target_samps, 
#                                                                                              "set NTm =", NTm_sim,
#                                                                                              ", fitted NTm =", fits[1])))
#         }
#         
#       } else if(method == "loglikelihood"){
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100 & rep == 1)){
#           ncm_res <- fit_DMLL(neutral_data = neutral_data, target = as_otu, 
#                               N = Ns, plot = T)
#         } else {
#           ncm_res <- fit_DMLL(neutral_data = neutral_data, target = as_otu, 
#                               N = Ns, plot = F)
#         }
#         fits <- ncm_res$maximum 
#       }
#       
#       if(rep == 1){
#         inferences <- data.frame(matrix(ncol = length(fits), nrow = 10))
#         inferences[1, ] <- fits
#       } else {
#         inferences[rep, ] <- fits
#       }
#     }
#     
#     ## 7. compile results
#     inference_means <- apply(inferences, MARGIN = 2, mean)
#     inference_sds   <- apply(inferences, MARGIN = 2, sd)
#     
#     if(method == "loglikelihood"){
#       res <- c(inference_means, inference_sds, Ns, NTm_sim, target_samps,
#                source_samps, dim(neutral_data$neutral_df)[1]) |> unlist()
#     } else {
#       res <- c(unname(inference_means), unname(inference_sds), Ns, NTm_sim, target_samps,
#                source_samps, dim(neutral_data$neutral_df)[1]) |> unlist()
#     }
#     
#     ## 8. Save results 
#     sim_ncm_results[i, ] <- res
#     
#     # to save interim progress # 
#     # if(i%%100 == 0) saveRDS(sim_ncm_results, 
#     #                         file = paste0(i, "_of_", nsims, "_sim_results.RDS"))
#   }
#   
#   # all_results <- list(results = sim_ncm_results, pertaxa = pertaxa_fitting)
#   
#   
#   return(sim_ncm_results)
# }
# 
# # Permute over parameter space, simulate and fit NCM, fixing local samples and size, and varying source community #
# sample_and_fit_NCMs_corr <- function(params, true_source, s = 1, method = "occupancy", sample_source = T){
#   # inputs: parameter set as data frame (see above), 'true' source community abundances
#   # s = start position (for debugging/partial runs)
#   # method (ie what method to use for fitting?): 
#   # "occupancy" - sample occupancy-based fitting;
#   # "variance" - beta dist variance-based fitting;
#   # "loglikelihood" - likelihood based fitting
#   # sample_source: T if sampling the source community, F if using the true source community for inference
#   # outputs: data frame of fitted effective and true m values, parameters used for simulation case.
#   
#   
#   set.seed(NULL)
#   require(sads) # loaded for sads::rsad
#   require(LaplacesDemon) # loaded for LaplacesDemon::rdirichlet
#   
#   # source community
#   iww_rel <- true_source/sum(true_source)
#   
#   # Create results data frame
#   nsims <- dim(params)[1]
#   
#   #nsims = 100 # override for debugging/partial runs only 
#   
#   if(method == "loglikelihood"){
#     outputs <- c("f_NTm", "f_NTm_sd", 
#                  "sample_size", "Input_NTm", "target_samples", "source_samples", "shared species")
#   } else {
#     outputs <- c("f_NTm", "f_NTm_LL", "f_NTm_UL", "Rsq", "f_NTm_sd", "f_NTm_LL_sd", "f_NTm_UL_sd", "Rsq_sd", 
#                  "sample_size", "Input_NTm", "target_samples", "source_samples", "shared species")
#   }
#   
#   sim_ncm_results <- data.frame(matrix(nrow = nsims, ncol = length(outputs)))
#   rownames(sim_ncm_results) <- seq(1, nsims)
#   colnames(sim_ncm_results) <- outputs 
#   
#   # sim_sds <- ifelse(method == "loglikelihood", sim_ncm_results[1, ], sim_ncm_results[1:4, ])
#   
#   # if(method == "occupancy" | method == "variance"){
#   #   pertaxa_fitting <- vector("list", length(nsims))
#   # }
#   
#   # seeds <- 1:nsims*reps 
#   
#   # main routine
#   for(i in s:nsims){
#     print(paste("simulation progress (#): ", i, "of", nsims))
#     
#     ## 1. Select values for params
#     Ns            <- round(params$samplesize[i])
#     if(sample_source) source_samps <- round(params$n_source[i]) else source_samps <- NA
#     target_samps  <- round(params$n_target[i])
#     #m_true_sim  <- calc_true_m(m_hat_sim, NT, Ns) # in case m is modelled instead of Ntm
#     NTm_sim       <- params$sim_ntm[i]
#     
#     for(rep in 1:10){
#       # 2. Neutral assembly for true target community
#       assemblies <- if(sample_source) max(params$n_source) else 100 # source community assemblies to make
#       AS_sim  <- rdirichlet(n = assemblies, alpha = NTm_sim*iww_rel) # generate assembly
#       
#       ## 3. Draw samples from IWW and AS communities
#       # Source
#       if(sample_source){
#         iww_sample <- rmultinom(n = source_samps, size = Ns, prob = iww_rel)
#         
#         iww_species <- 1:nrow(iww_sample)
#         iww_otu     <- data.frame(matrix(nrow = source_samps, ncol = length(iww_species)))
#         
#         if(source_samps == 1){
#           iww_otu[1, ] <- iww_sample
#         } else {
#           for(k in 1:source_samps){
#             iww_otu[k, ] <- iww_sample[, k]
#           }
#         }
#       } else {
#         iww_otu <- data.frame(matrix(nrow = 1, ncol = length(iww_rel)))
#         iww_otu[1, ] <- iww_rel
#       }
#       
#       # Target
#       inds <- sample(1:assemblies, target_samps, replace = F) # randomly pick from instances of assemblies
#       as_otu <- data.frame(matrix(nrow = target_samps, ncol = ncol(AS_sim)))
#       
#       for(j in 1:target_samps){
#         ind <- inds[j] # pick assembly instance to sample from
#         AS_comm <- AS_sim[ind, ] # pick one of the assemblies
#         
#         as_samp <- rmultinom(n = 1, size = Ns, prob = AS_comm) # draw abundance data
#         as_otu[j, ] <- as_samp
#       }
#       
#       # as_species  <- 1:ncol(as_otu)
#       
#       ## 5. Create NCM input data frame
#       neutral_data <- NCM_sample_prep_sim(samplesize = Ns, target = as_otu, source = iww_otu, 
#                                           correction = T, verbose = F, meta = F, cutoff = 1)
#       
#       ## 6. Fit NCM 
#       if(method == "occupancy"){
#         ncm_res <- fit_occ(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fits    <- ncm_res$fitting_results[1:4]
#         #pertaxa_fitting[[i]] <- fit_pertaxa_occupancy(ndf = neutral_data, samplesize = Ns)
#         
#         # Visualize some points
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100) & rep == 1){
#           print(plot_occupancy(ndf_w_preds = ncm_res$ndf_w_preds, post_mbm = F, title = paste("Ns =", Ns, 
#                                                                                               ", # target =", target_samps, 
#                                                                                               "set NTm =", NTm_sim,
#                                                                                               ", fitted NTm =", fits[1])))
#         }
#         
#       } else if(method == "variance"){
#         ncm_res <- fit_var(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fits    <- ncm_res$fitting_results[1:4]
#         #pertaxa_fitting[[i]] <- fit_pertaxa_variance(ndf = neutral_data, samplesize = Ns)
#         
#         # Visualize some points
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100) & rep == 1){
#           print(plot_variance(ndf_w_preds = ncm_res$ndf_w_preds, post_mbm = F, title = paste("Ns =", Ns, 
#                                                                                              ", # target =", target_samps, 
#                                                                                              "set NTm =", NTm_sim,
#                                                                                              ", fitted NTm =", fits[1])))
#         }
#         
#       } else if(method == "loglikelihood"){
#         if((Ns == 1E2 | Ns == 1E5) & (target_samps == 2 | target_samps == 100 & rep == 1)){
#           ncm_res <- fit_DMLL(neutral_data = neutral_data, target = as_otu, 
#                               N = Ns, plot = T)
#         } else {
#           ncm_res <- fit_DMLL(neutral_data = neutral_data, target = as_otu, 
#                               N = Ns, plot = F)
#         }
#         fits <- ncm_res$maximum 
#       }
#       
#       if(rep == 1){
#         inferences <- data.frame(matrix(ncol = length(fits), nrow = 10))
#         inferences[1, ] <- fits
#       } else {
#         inferences[rep, ] <- fits
#       }
#     }
#     
#     ## 7. compile results
#     inference_means <- apply(inferences, MARGIN = 2, mean)
#     inference_sds   <- apply(inferences, MARGIN = 2, sd)
#     
#     if(method == "loglikelihood"){
#       res <- c(inference_means, inference_sds, Ns, NTm_sim, target_samps,
#                source_samps, dim(neutral_data$neutral_df)[1]) |> unlist()
#     } else {
#       res <- c(unname(inference_means), unname(inference_sds), Ns, NTm_sim, target_samps,
#                source_samps, dim(neutral_data$neutral_df)[1]) |> unlist()
#     }
#     
#     ## 8. Save results 
#     sim_ncm_results[i, ] <- res
#     
#     # to save interim progress # 
#     # if(i%%100 == 0) saveRDS(sim_ncm_results, 
#     #                         file = paste0(i, "_of_", nsims, "_sim_results.RDS"))
#   }
#   
#   # all_results <- list(results = sim_ncm_results, pertaxa = pertaxa_fitting)
#   
#   
#   return(sim_ncm_results)
# }
# 
# 
# # Generate advantage terms for each species on the island 
# make_alphas <- function(size, deviation, seed){
#   set.seed(seed)
#   
#   # Generates noisy alpha parameters based on the normal distribution
#   if(size%%2 == 0){
#     a <- rnorm(size/2, 0, deviation) # this is adding random noise proportional to selection strength 
#     a_sym <- c(a, -a) # makes them sum to 0
#   } else {
#     a <- rnorm((size-1)/2, 0, deviation)
#     a_sym <- c(a, -a, 0, 0) # makes them sum to 0
#   }
#   
#   alphas <- sample(a_sym, size, replace = T)
#   
#   set.seed(NULL) 
#   
#   return(alphas)
# } 
# 
# apply_advantages <- function(neutral_assembly, alphas){
#   non_neutral_assembly <- sweep(neutral_assembly, 2, alphas, "+") # add alpha terms to abundances 
#   non_neutral_assembly <- apply(non_neutral_assembly, 2, function(x) ifelse(x < 0, 0, x)) # remove taxa with <0 abundance
#   non_neutral_assembly <- apply(non_neutral_assembly, 1, function(x) x/sum(x)) # re-scale relative abundances
#   
#   return(t(non_neutral_assembly))
# }

# NCM_fitting_scenario3 <- function(params, true_source, s = 1, sample_source = T, scale_island = F, island_NT = 1E10,
#                                   alpha_deviation = 0, remove_violations = F, reps){
#   # inputs: parameter set as data frame (see above), 'true' source community abundances
#   # s = start position (for debugging/partial runs)
#   # method (ie what method to use for fitting?): 
#   # "occupancy" - sample occupancy-based fitting;
#   # "variance" - beta dist variance-based fitting;
#   # "loglikelihood" - likelihood based fitting
#   # sample_source: T if sampling the source community, F if using the true source community for inference
#   # outputs: data frame of fitted effective and true m values, parameters used for simulation case.
#   # alpha_deviation: standard devation for advantage term (mean is 0)
#   # alpha_sparsity: what fraction of species to affect by advantage term? 
#   # remove_violations: T if inference is done after removing neutrality violating organisms, F if not
#   
#   set.seed(NULL)
#   require(sads) # loaded for sads::rsad
#   require(LaplacesDemon) # loaded for LaplacesDemon::rdirichlet
#   
#   # source community
#   iww_rel <- true_source/sum(true_source)
#   
#   # Create results data frame
#   nsims <- dim(params)[1]
#   
#   #nsims = 100 # override for debugging/partial runs only 
#   
#   sim_ncm_results <- data.frame(matrix(nrow = nsims, ncol = 11))
#   colnames(sim_ncm_results) <- c("NTm_occ", "NTm_occ_sd", "NTm_var", "NTm_var_sd",
#                              "NTm_LL", "NTm_LL_sd","sample_size", "Input_NTm", 
#                              "target_samples", "source_samples", "alpha_deviation")
#   
#   seeds <- 1:(nsims*reps)
#   
#   # main routine
#   for(i in s:nsims){
#     print(paste("simulation progress (#): ", i, "of", nsims))
#     
#     ## 1. Select values for params
#     Ns            <- round(params$samplesize[i])
#     if(sample_source) source_samps <- round(params$n_source[i]) else source_samps <- NA
#     target_samps  <- round(params$n_target[i])
#     NTm_sim       <- params$sim_ntm[i]
#     
#     for(rep in 1:reps){
#       ## 2. Neutral assembly for true target community
#       assemblies <-  100 # source community assemblies to make
#       AS_sim  <- rdirichlet(n = assemblies, alpha = NTm_sim*iww_rel) # generate neutral assembly
#       
#       # create advantage parameters
#       alphas <- numeric(length(iww_rel))
#       mm <- apply(AS_sim, 2, mean) # look at mean relative abundances on the island
# 
#       # if(scale_island){
#       #   cutoff <- 1/island_NT
#       #   AS_comm[which(AS_comm < cutoff)] <- 0
#       # }
#       
#       alphas[which(mm >= 1/1E10)] <- make_alphas(size = length(mm[mm >= 1/1E10]), deviation = alpha_deviation, 
#                                                  seed = seeds[(i-1)*reps + rep]) # create advantage terms for species have at least abundance 1 given 1E10 individuals from the mainland 
#       AS_sim  <- apply_advantages(AS_sim, alphas) # apply advantage terms to those species 
#       
#       ## 3. Draw samples from IWW and AS communities
#       # Source
#       if(sample_source){
#         iww_sample <- rmultinom(n = source_samps, size = Ns, prob = iww_rel)
#         
#         iww_species <- 1:nrow(iww_sample)
#         iww_otu     <- data.frame(matrix(nrow = source_samps, ncol = length(iww_species)))
#         
#         if(source_samps == 1){
#           iww_otu[1, ] <- iww_sample
#         } else {
#           for(k in 1:source_samps){
#             iww_otu[k, ] <- iww_sample[, k]
#           }
#         }
#       } else {
#         iww_otu <- data.frame(matrix(nrow = 1, ncol = length(iww_rel)))
#         iww_otu[1, ] <- iww_rel
#       }
#       
#       # Target
#       inds <- sample(1:assemblies, target_samps, replace = F) # randomly pick from instances of assemblies
#       as_otu <- data.frame(matrix(nrow = target_samps, ncol = ncol(AS_sim)))
#       
#       for(j in 1:target_samps){
#         ind <- inds[j] # pick assembly instance to sample from
#         AS_comm <- AS_sim[ind, ] # pick one of the assemblies
#         
#         as_samp <- rmultinom(n = 1, size = Ns, prob = AS_comm) # draw abundance data
#         as_otu[j, ] <- as_samp
#       }
#       
#       ## 5. Create NCM input data frame
#       neutral_data <- NCM_sample_prep_sim(samplesize = Ns, target = as_otu, source = iww_otu, 
#                                           correction = T, verbose = F, meta = F)
#       if(remove_violations){
#         # remove data from the dataframe where a species violates neutrality (too much?)
#         neutral_data_corrected <- neutral_data
#         neutral_data_corrected$neutral_df <- neutral_data$neutral_df[which(abs(neutral_data$neutral_df$alpha) <= 0.0005), ] 
#           # neutral_data$neutral_df[which(abs(neutral_data$neutral_df$alpha) <= 0.0005 & neutral_data$neutral_df$source_abundance >= 3/Ns), ] 
#         
#         ## 6. Fit NCM 
#         # Occupancy
#         ncm_occ <- fit_occ(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         ncm_occ_corrected <- fit_occ(samplesize = Ns, neutral_data = neutral_data_corrected, m_only = F)
#         fitocc   <- ncm_occ_corrected$fitting_results[1]
#         
#         plot_occupancy(ncm_occ$ndf_w_preds, post_mbm = F, title = "No correction") | 
#           plot_occupancy(ncm_occ_corrected$ndf_w_preds, post_mbm = F, title = "After correction")
#         
#         # Variance
#         ncm_var <- fit_var(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         ncm_var_corrected <- fit_var(samplesize = Ns, neutral_data = neutral_data_corrected, m_only = F)
#         
#         fitvar <- ncm_var_corrected$fitting_results[1]
#         
#         plot_variance(ncm_var$ndf_w_preds, post_mbm = F, title = "No correction") | 
#           plot_variance(ncm_var_corrected$ndf_w_preds, post_mbm = F, title = "After correction")
#         
#         # Multinomial Dirichlet
#         ncm_LL <- fit_DMLL(neutral_data = neutral_data, target = as_otu, N = Ns, plot = T)
#         ncm_LL_corrected <- fit_DMLL(neutral_data = neutral_data_corrected, target = as_otu, N = Ns, plot = T)
#         
#         fitLL <- ncm_LL_corrected$maximum 
#         
#         if(rep == 1) i_occ <- i_var <- i_LL <- numeric(10)
#         
#         i_occ[rep] <- fitocc
#         i_var[rep] <- fitvar
#         i_LL[rep] <- fitLL
#         
#       } else {
#         ## 6. Fit NCM 
#         # Occupancy
#         ncm_occ <- fit_occ(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fitocc   <- ncm_occ$fitting_results[1]
#         
#         # plot_occupancy(ncm_occ$ndf_w_preds, post_mbm = F, title = NULL)
#         
#         # Variance
#         ncm_var <- fit_var(samplesize = Ns, neutral_data = neutral_data, m_only = F)
#         fitvar <- ncm_var$fitting_results[1]
#         
#         # plot_variance(ncm_var$ndf_w_preds, post_mbm = F, title = NULL)
#         # Multinomial Dirichlet
#         ncm_LL <- fit_DMLL(neutral_data = neutral_data, target = as_otu, N = Ns, plot = F)
#         fitLL <- ncm_LL$maximum 
#         
#         if(rep == 1) i_occ <- i_var <- i_LL <- numeric(10)
#         
#         i_occ[rep] <- fitocc
#         i_var[rep] <- fitvar
#         i_LL[rep] <- fitLL
#       }
#       
#     }
#     
#     ## 7. compile results
#     #"NTm_occ", "NTm_occ_sd", "NTm_var", "NTm_var_sd", "NTm_LL", "NTm_LL_sd","sample_size", "Input_NTm",
#     #"target_samples", "source_samples", "alpha_sparsity", "alpha_deviation"
#     
#     res <- c(mean(i_occ), sd(i_occ), mean(i_var), sd(i_var), mean(i_LL), sd(i_LL), 
#              Ns, NTm_sim, target_samps, source_samps, alpha_deviation)
# 
#     
#     ## 8. Save results 
#     sim_ncm_results[i, ] <- res
#     
#   }
#   
#   return(sim_ncm_results)
# }
# 
# # Heatmap plotting function 
# plot_heatmap_sims <- function(vis, Ntm_sim, filename){
#   vis <- vis[vis$Input_NTm == Ntm_sim, ]
#   
#   p <- ggplot(data = vis, 
#               aes(x = x_coord, y = y_coord, z = f_NTm)) +
#     scale_y_continuous(trans = "log10",
#                        breaks = breaks_log(base = 10),
#                        labels = label_log(base = 10),
#                        expand = c(0,0)) +
#     scale_x_continuous(trans = "log10",
#                        breaks = breaks_log(base = 10, n = 4),
#                        labels = label_log(base = 10),
#                        expand = c(0,0)) +
#     annotation_logticks(base = 10, outside = T, scaled = T, sides = "lb",
#                         short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
#                         long = unit(0.1, "cm")) +
#     coord_cartesian(clip = "off") +
#     geom_tile(aes(fill = f_NTm)) +
#     scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = Ntm_sim,
#                          limits = c(0, Ntm_sim*2), breaks = seq(0, Ntm_sim*2, Ntm_sim/4),
#                          name = expression(inferred~N[T]*'m'),
#                          oob = squish) +
#     geom_hline(yintercept = Ntm_sim, linetype = "dashed", size = 1, color = "#000000") +
#     xlab("number of samples") +
#     ylab("read depth") +
#     theme_bw() + theme(legend.key.height = unit(0.8, "cm"))
#   
#   if(!is.null(filename)) ggsave(file = filename, plot = p, width = 550*4, height = 350*4, units = "px")
#   
#   return(p)
# }
# 
# # Scenario 3 plotting function 
# vis_scenario_3 <- function(s3res, target_samples, NTm_sim, legend = T){
#   s3 <- s3res[s3res$target_samples == target_samples & s3res$Input_NTm == NTm_sim, ]
#   
#   s <- data.frame(fitted_ntm = c(s3$NTm_occ, s3$NTm_var, s3$NTm_LL),
#                   fitted_ntm_sd = c(s3$NTm_occ_sd, s3$NTm_var_sd, s3$NTm_LL_sd),
#                   sample_size = rep(s3$sample_size, 3),
#                   alpha_deviation = rep(s3$alpha_deviation, 3),
#                   method = c(rep("occupancy", length(s3$NTm_occ)), 
#                               rep("variance", length(s3$NTm_var)), 
#                               rep("DM-LL", length(s3$NTm_LL)))
#                   )
#   
#   s$method <- factor(s$method, levels = c("occupancy", "variance", "DM-LL"))
#   s$alpha_deviation <- format(s$alpha_deviation, scientific = T)
#   s$category <- factor(paste0("σ = ", s$alpha_deviation),
#                        levels = c("σ = 0e+00", "σ = 5e-05", "σ = 5e-04", "σ = 5e-03"),
#                        labels = c("σ = 0", "σ = 5E-05", "σ = 5E-04", "σ = 5E-03"))
#   
#   p <- ggplot(s, aes(x = sample_size, y = fitted_ntm)) + 
#     geom_line(aes(color = method), size = 0.75) + 
#     geom_point(aes(color = method), size = 1) + 
#     geom_errorbar(aes(ymax = fitted_ntm + fitted_ntm_sd, ymin = fitted_ntm - fitted_ntm_sd, color = method), width = 0) +
#     # annotate("rect", xmin = 1e2, xmax = 1e5, ymin = 0.9*NTm_sim, ymax = 1.1*NTm_sim, fill = "#1db20040") +
#     #annotate("rect", xmin = 1e2, xmax = 1e5, ymin = 0.5*NTm_sim, ymax = 1.5*NTm_sim, fill = "#e0db0040") +
#     
#     scale_color_manual(values = c("occupancy" = "#C00000", "variance" = "#156082", "DM-LL" = "#CE4ABE")) +
#     # scale_fill_manual(values = c("occupancy" = "#C0000070", "variance" = "#15608270", "DM-LL" = "#CE4ABE70")) +
#     
#     scale_x_continuous(trans = "log10",
#                        breaks = breaks_log(base = 10),
#                        labels = label_log(base = 10)) + 
#     scale_y_continuous(trans = "log10",
#                        breaks = breaks_log(base = 10, n = 6),
#                        labels = label_log(base = 10),
#                        limits = c(1E1, 1E13)) +
#     coord_cartesian(ylim = c(1e1, 1e6)) + 
#     annotation_logticks(base = 10, outside = T, scaled = T, sides = "bl",
#                         short = unit(0.05, "cm"), mid = unit(0.05, "cm"), 
#                         long = unit(0.1, "cm")) +
#     facet_wrap(~category, nrow = 1) + 
#     geom_hline(yintercept = NTm_sim, linetype = "dashed", color = "#000000", size = 0.75) +
#     
#     labs(x = "read depth", 
#          y = expression(inferred~N[T]*'m'),
#          color = "Inference method") +
#     guides(fill = "none") + 
#     theme_bw()
#   
#   if(!legend){
#     p <- p + theme(legend.position = "none")
#   }
#   
#   return(p)
# }

profile_LL <- function(NTm_range = c(1,2000), neutral_data, target, N){
  ntms <- seq(NTm_range[1], NTm_range[2], 1)
  LLs <- sapply(ntms, loglik_ntm, target = target, neutral_data = neutral_data, N = N)
  # plot(x = Ntms, y = LLs, log = 'x')
  # abline(v = m_fit_LL$maximum, col = "purple3")
  
  return(data.frame(ntm = ntms, LL = LLs))
}
# Graveyard ####
# make_alphas <- function(size, deviation, sparsity = 0.5, seed, type = "beta"){
#   
#   set.seed(seed)
#   alphas <- runif(size, min = -deviation/10, max = deviation/10) # this is adding random noise proportional to selection strength 
#   
#   if(type == "norm" & sparsity < 1){
#     # Generates alpha parameters based on the normal distribution 
#     num_nonzero <- round(size * (1-sparsity))
#     indices <- sample(1:size, num_nonzero, replace = F)
#     values <- rnorm(num_nonzero, sd = deviation)
#     values <- values - mean(values) # scaling values
#     alphas[indices] <- values
#     
#     lastindex <- sample(1:size, 1)
#     alphas[lastindex] <- alphas[lastindex] - sum(values)  # makes sure that they all sum to 0
#     
#   } else if(type == "beta" & sparsity < 1){
#     s1 <- 0.4  # Shape parameter α
#     s2 <- 0.4  # Shape parameter β
#     num_nonzero <- round(size * (1-sparsity))
#     values <- rbeta(num_nonzero, s1, s2)
#     values <- (values * 2 * deviation) - deviation # scaling values
#     lastindex <- sample(1:size, 1)
#     alphas[lastindex] <- alphas[lastindex] - sum(values) # makes sure that they all sum to 0
#     
#   }
#   return(alphas)
# } 

# make_alphas <- function(size, deviation, sparsity = 0.5, seed){
#   set.seed(seed)
#   
#   # Generates noisy alpha parameters based on the normal distribution 
#   noise <- rnorm(size, 0, deviation/10) # this is adding random noise proportional to selection strength 
#   alphas <- noise - mean(noise) # makes them sum to 0
#   
#   # Pick some alphas to come from more extreme values
#   num_ext <- size*(1-sparsity)
#   indices <- sample(1:size, num_ext, replace = F)
#   a <-  runif(round(length(indices)/2), deviation/10, deviation) #rbeta(n = length(inds), shape1 = alpha, shape2 = beta)
#   a <- c(a, -a)
#   alphas[indices] <- a
#   
#   lastindex <- sample(1:size, 1)
#   alphas[lastindex] <- alphas[lastindex] - sum(alphas)  # makes sure that they all sum to 0
#   
#   return(alphas)
# } 

# Define log-likelihood function 
# loglik_ntm <- function(Ntm, neutral_data, target, N){
#   # S is number of samples of target community
#   # N is sample size
#   LL <- 0
#   ndf <- neutral_data$neutral_df#[order(neutral_data$neutral_df$column_index, decreasing = F), ]
#   #neutral_data <- neutral_data[order(neutral_data$column_index, decreasing = F), ] # make sure the data lines up correctly!
#   
#   for(i in 1:nrow(target)){
#     tar <- target[ , ndf$column_index] # select shared species only
#     pi <- ndf$source_abundance
#     xi <- tar[i, ]  # these needs to be abundances, not relative abundances
#     pi <- pi[xi > 0] # lgamma(0) is undefined, so this must be corrected
#     xi <- xi[xi > 0] # we correct xi after pi because otherwise the indices would be off
#     
#     summand <- log(N) + lgamma(Ntm) + lgamma(N) - lgamma(Ntm + N) - 
#       sum(log(xi) + lgamma(Ntm * pi) + lgamma(xi) - lgamma((Ntm * pi) + xi))
#     
#     LL <- LL + summand
#   }
#   return(LL)
# }

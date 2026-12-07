# Function for printing output
print_message <- function(x) {
  # Make message
  made_message <- paste("###", x, "###")

  # Print message with border
  print(paste(rep("#", nchar(made_message)), collapse = ""))
  print(made_message)
  print(paste(rep("#", nchar(made_message)), collapse = ""))
}

#### LOADING REQUIRED PACKAGES
library(tidyverse)
library(gaston)
library(asreml)
library(rrBLUP)
library(foreach)
library(parallel)
library(doParallel)
library(BGLR)

# Set seed
set.seed(24)

# Limit RcppParallel/gaston threads to 1 to prevent thread contention with parallel workers
RcppParallel::setThreadOptions(numThreads = 1)

# Parse command-line argument for testing mode (default FALSE)
args <- commandArgs(trailingOnly = TRUE)
testing <- length(args) > 0 && tolower(args[1]) %in% c("true", "t", "1", "--testing", "-t")

# Set perms based on testing mode
n_perms <- if (testing) 1:2 else 1:100

# Print testing mode status
print_message(paste("Testing mode:", testing, "| Permutations:", length(n_perms)))

# Set cluster count and workspace based on host
nclust <- ifelse(Sys.info()["nodename"] == "csuwheatlab", 10, 2)
ws <- ifelse(Sys.info()["nodename"] == "csuwheatlab", "4gb", "2gb")

#### LOADING SHARED DATA

# Print message
print_message("Reading BLUEs, genotypes, and heritability thresholds")

# Read BLUEs and compute inverse SE weights
blues <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
fval <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
blues_all <- rbind(blues, fval)
blues_all$SE_recip <- (1 / blues_all$SE)

# Read and filter genotype matrix
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE)) - 1
geno <- geno[(rownames(geno) %in% blues_all$ID), ]

# Read cross-validation and forward-validation BLUEs and heritability thresholds
me_cv_full <- read.csv("me_GP_blues.csv", header = TRUE, as.is = TRUE)
me_fv <- read.csv("me_FWD_blues.csv", header = TRUE, as.is = TRUE)
UV_h2 <- read.csv("Within ENV H2.csv", header = TRUE, as.is = TRUE)
cut_h2 <- readRDS("cut_h2.rds")
solid_h2 <- readRDS("solid_h2.rds")

#### CUT BAYESA

# Print message
print_message("Running CUT BayesA (full)")

# Make cluster for Bayesian iterations
cl <- makeCluster(nclust)
registerDoParallel(cl)

# Run parallel cross-validation and forward validation
results_ba <- foreach(
  j = n_perms,
  .combine = rbind,
  .packages = c("BGLR", "tidyverse")
) %dopar% {
  # Filter CUT observations and split ENV into year and experiment
  a <- blues_all[blues_all$Trait == "CUT", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )

  # Rename columns and exclude 2025 forward-validation year
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  # Format factor and numeric columns
  a[, 1:4] <- lapply(a[, 1:4], as.factor)
  a[, 5:6] <- lapply(a[, 5:6], as.numeric)

  # Filter to genotyped lines and sample 80/20 train/validation split
  valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
  a <- a[a$ID %in% valid_ids, ]
  train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
  val <- valid_ids[!valid_ids %in% train]

  # Mask validation phenotypes
  a[a$ID %in% val, "y"] <- NA
  a[a$ID %in% val, "SE_recip"] <- 1

  # Build marker incidence matrix
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Set MCMC parameters and isolated per-worker temp prefix
  n_iter <- 15000
  burn_in <- 5000
  save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

  # Fit BayesA model for cross-validation
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BayesA")
  )
  bayesA <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_cv,
    verbose = FALSE
  )

  # Extract GEBVs
  beta <- bayesA$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesA$mu + as.vector(g_hat)
  )

  # Calculate cross-validation correlation
  me_cv2 <- me_cv_full[me_cv_full$ID %in% val, ] |>
    filter(Trait == "CUT") |>
    rename("y" = "BLUE")
  ba_results <- left_join(geno_pred, me_cv2, by = "ID")
  ba_results <- ba_results[ba_results$ID %in% val, ]
  cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

  # Format 2025 forward-validation data
  a2 <- blues_all[blues_all$Trait == "CUT", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )
  colnames(a2) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a2 <- a2[a2$YR == "2025", ]
  a2$y <- NA
  a2$SE_recip <- 1

  # Combine training and forward-validation data
  a <- rbind(a, a2)
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Fit BayesA model for forward validation with isolated per-worker temp prefix
  save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BayesA")
  )
  bayesA_fv <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_fv,
    verbose = FALSE
  )

  # Extract forward-validation GEBVs
  beta <- bayesA_fv$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesA_fv$mu + as.vector(g_hat)
  )

  # Calculate forward-validation correlation
  me_fv2 <- me_fv[me_fv$ID %in% a2$ID, ] |>
    filter(Trait == "CUT") |>
    rename("y" = "BLUE")
  ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
  ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% a2$ID, ]
  fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

  # Clean up per-worker BGLR temp files
  unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

  # Store iteration correlations
  ba_accuracy <- data.frame(
    model = "bayesA CUT",
    iteration = j,
    cv_corr = cv_corr,
    fv_corr = fv_corr
  )

  # Return iteration results
  return(ba_accuracy)
}

# Unregister and stop BGLR cluster
registerDoSEQ()
stopCluster(cl)

# Write results
write.csv(results_ba, "BayesA CUT results.csv", row.names = FALSE)

# Print message
print_message("CUT BayesA (full) complete")

#### CUT BAYESLASSO

# Print message
print_message("Running CUT BayesLASSO (full)")

# Make cluster for Bayesian iterations
cl <- makeCluster(nclust)
registerDoParallel(cl)

# Run parallel cross-validation and forward validation
results_bl <- foreach(
  j = n_perms,
  .combine = rbind,
  .packages = c("BGLR", "tidyverse")
) %dopar% {
  # Filter CUT observations and split ENV into year and experiment
  a <- blues_all[blues_all$Trait == "CUT", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )

  # Rename columns and exclude 2025 forward-validation year
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  # Format factor and numeric columns
  a[, 1:4] <- lapply(a[, 1:4], as.factor)
  a[, 5:6] <- lapply(a[, 5:6], as.numeric)

  # Filter to genotyped lines and sample 80/20 train/validation split
  valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
  a <- a[a$ID %in% valid_ids, ]
  train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
  val <- valid_ids[!valid_ids %in% train]

  # Mask validation phenotypes
  a[a$ID %in% val, "y"] <- NA
  a[a$ID %in% val, "SE_recip"] <- 1

  # Build marker incidence matrix
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Set MCMC parameters and isolated per-worker temp prefix
  n_iter <- 15000
  burn_in <- 5000
  save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

  # Fit BayesLASSO model for cross-validation
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BL")
  )
  bayesBL <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_cv,
    verbose = FALSE
  )

  # Extract GEBVs
  beta <- bayesBL$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesBL$mu + as.vector(g_hat)
  )

  # Calculate cross-validation correlation
  me_cv2 <- me_cv_full[me_cv_full$ID %in% val, ] |>
    filter(Trait == "CUT") |>
    rename("y" = "BLUE")
  ba_results <- left_join(geno_pred, me_cv2, by = "ID")
  ba_results <- ba_results[ba_results$ID %in% val, ]
  cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

  # Format 2025 forward-validation data
  a2 <- blues_all[blues_all$Trait == "CUT", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )
  colnames(a2) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a2 <- a2[a2$YR == "2025", ]
  a2$y <- NA
  a2$SE_recip <- 1

  # Combine training and forward-validation data
  a <- rbind(a, a2)
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Fit BayesLASSO model for forward validation with isolated per-worker temp prefix
  save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BL")
  )
  bayesBL_fv <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_fv,
    verbose = FALSE
  )

  # Extract forward-validation GEBVs
  beta <- bayesBL_fv$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesBL_fv$mu + as.vector(g_hat)
  )

  # Calculate forward-validation correlation
  me_fv2 <- me_fv[me_fv$ID %in% a2$ID, ] |>
    filter(Trait == "CUT") |>
    rename("y" = "BLUE")
  ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
  ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% a2$ID, ]
  fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

  # Clean up per-worker BGLR temp files
  unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

  # Store iteration correlations
  ba_accuracy <- data.frame(
    model = "bayesLASSO CUT",
    iteration = j,
    cv_corr = cv_corr,
    fv_corr = fv_corr
  )

  # Return iteration results
  return(ba_accuracy)
}

# Unregister and stop BGLR cluster
registerDoSEQ()
stopCluster(cl)

# Write results
write.csv(results_bl, "CUT BayesLASSO results.csv", row.names = FALSE)

# Print message
print_message("CUT BayesLASSO (full) complete")

#### SOLID BAYESA

# Print message
print_message("Running SOLID BayesA (full)")

# Make cluster for Bayesian iterations
cl <- makeCluster(nclust)
registerDoParallel(cl)

# Run parallel cross-validation and forward validation
results_ba <- foreach(
  j = n_perms,
  .combine = rbind,
  .packages = c("BGLR", "tidyverse")
) %dopar% {
  # Filter SOLID observations and split ENV into year and experiment
  a <- blues_all[blues_all$Trait == "SOLID", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )

  # Rename columns and exclude 2025 forward-validation year
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  # Format factor and numeric columns
  a[, 1:4] <- lapply(a[, 1:4], as.factor)
  a[, 5:6] <- lapply(a[, 5:6], as.numeric)

  # Filter to genotyped lines and sample 80/20 train/validation split
  valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
  a <- a[a$ID %in% valid_ids, ]
  train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
  val <- valid_ids[!valid_ids %in% train]

  # Mask validation phenotypes
  a[a$ID %in% val, "y"] <- NA
  a[a$ID %in% val, "SE_recip"] <- 1

  # Build marker incidence matrix
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Set MCMC parameters and isolated per-worker temp prefix
  n_iter <- 15000
  burn_in <- 5000
  save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

  # Fit BayesA model for cross-validation
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BayesA")
  )
  bayesA <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_cv,
    verbose = FALSE
  )

  # Extract GEBVs
  beta <- bayesA$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesA$mu + as.vector(g_hat)
  )

  # Calculate cross-validation correlation
  me_cv2 <- me_cv_full[me_cv_full$ID %in% val, ] |>
    filter(Trait == "SOLID") |>
    rename("y" = "BLUE")
  ba_results <- left_join(geno_pred, me_cv2, by = "ID")
  ba_results <- ba_results[ba_results$ID %in% val, ]
  cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

  # Format 2025 forward-validation data
  a2 <- blues_all[blues_all$Trait == "SOLID", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )
  colnames(a2) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a2 <- a2[a2$YR == "2025", ]
  a2$y <- NA
  a2$SE_recip <- 1

  # Combine training and forward-validation data
  a <- rbind(a, a2)
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Fit BayesA model for forward validation with isolated per-worker temp prefix
  save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BayesA")
  )
  bayesA_fv <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_fv,
    verbose = FALSE
  )

  # Extract forward-validation GEBVs
  beta <- bayesA_fv$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesA_fv$mu + as.vector(g_hat)
  )

  # Calculate forward-validation correlation
  me_fv2 <- me_fv[me_fv$ID %in% a2$ID, ] |>
    filter(Trait == "SOLID") |>
    rename("y" = "BLUE")
  ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
  ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% a2$ID, ]
  fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

  # Clean up per-worker BGLR temp files
  unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

  # Store iteration correlations
  ba_accuracy <- data.frame(
    model = "bayesA SOLID",
    iteration = j,
    cv_corr = cv_corr,
    fv_corr = fv_corr
  )

  # Return iteration results
  return(ba_accuracy)
}

# Unregister and stop BGLR cluster
registerDoSEQ()
stopCluster(cl)

# Write results
write.csv(results_ba, "SOLID BayesA results final.csv", row.names = FALSE)

# Print message
print_message("SOLID BayesA (full) complete")

#### SOLID BAYESLASSO

# Print message
print_message("Running SOLID BayesLASSO (full)")

# Make cluster for Bayesian iterations
cl <- makeCluster(nclust)
registerDoParallel(cl)

# Run parallel cross-validation and forward validation
results_bl <- foreach(
  j = n_perms,
  .combine = rbind,
  .packages = c("BGLR", "tidyverse")
) %dopar% {
  # Filter SOLID observations and split ENV into year and experiment
  a <- blues_all[blues_all$Trait == "SOLID", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )

  # Rename columns and exclude 2025 forward-validation year
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  # Format factor and numeric columns
  a[, 1:4] <- lapply(a[, 1:4], as.factor)
  a[, 5:6] <- lapply(a[, 5:6], as.numeric)

  # Filter to genotyped lines and sample 80/20 train/validation split
  valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
  a <- a[a$ID %in% valid_ids, ]
  train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
  val <- valid_ids[!valid_ids %in% train]

  # Mask validation phenotypes
  a[a$ID %in% val, "y"] <- NA
  a[a$ID %in% val, "SE_recip"] <- 1

  # Build marker incidence matrix
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Set MCMC parameters and isolated per-worker temp prefix
  n_iter <- 15000
  burn_in <- 5000
  save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

  # Fit BayesLASSO model for cross-validation
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BL")
  )
  bayesBL <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_cv,
    verbose = FALSE
  )

  # Extract GEBVs
  beta <- bayesBL$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesBL$mu + as.vector(g_hat)
  )

  # Calculate cross-validation correlation
  me_cv2 <- me_cv_full[me_cv_full$ID %in% val, ] |>
    filter(Trait == "SOLID") |>
    rename("y" = "BLUE")
  ba_results <- left_join(geno_pred, me_cv2, by = "ID")
  ba_results <- ba_results[ba_results$ID %in% val, ]
  cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

  # Format 2025 forward-validation data
  a2 <- blues_all[blues_all$Trait == "SOLID", ] |>
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) |>
    separate(
      col = ENV,
      into = c("YR", "LOC"),
      sep = ":",
      remove = FALSE,
      extra = "drop"
    )
  colnames(a2) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a2 <- a2[a2$YR == "2025", ]
  a2$y <- NA
  a2$SE_recip <- 1

  # Combine training and forward-validation data
  a <- rbind(a, a2)
  ids <- intersect(unique(a$ID), rownames(geno))
  a <- a[a$ID %in% ids, ]
  a$ID <- factor(a$ID, levels = ids)
  M <- geno[ids, , drop = FALSE]
  Z <- model.matrix(~ 0 + ID, data = a)
  X_obs <- Z %*% M

  # Fit BayesLASSO model for forward validation with isolated per-worker temp prefix
  save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
  eta <- list(
    ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
    M = list(X = X_obs, model = "BL")
  )
  bayesBL_fv <- BGLR(
    y = a$y,
    ETA = eta,
    weights = a$SE_recip,
    nIter = n_iter,
    burnIn = burn_in,
    saveAt = save_prefix_fv,
    verbose = FALSE
  )

  # Extract forward-validation GEBVs
  beta <- bayesBL_fv$ETA[[2]]$b
  g_hat <- M %*% beta
  geno_pred <- data.frame(
    ID = rownames(M),
    yhat = bayesBL_fv$mu + as.vector(g_hat)
  )

  # Calculate forward-validation correlation
  me_fv2 <- me_fv[me_fv$ID %in% a2$ID, ] |>
    filter(Trait == "SOLID") |>
    rename("y" = "BLUE")
  ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
  ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% a2$ID, ]
  fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

  # Clean up per-worker BGLR temp files
  unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

  # Store iteration correlations
  ba_accuracy <- data.frame(
    model = "bayesLASSO SOLID",
    iteration = j,
    cv_corr = cv_corr,
    fv_corr = fv_corr
  )

  # Return iteration results
  return(ba_accuracy)
}

# Unregister and stop BGLR cluster
registerDoSEQ()
stopCluster(cl)

# Write results
write.csv(results_bl, "SOLID BayesLASSO results.csv", row.names = FALSE)

# Print message
print_message("SOLID BayesLASSO (full) complete")

#### CUT BAYESA H2

# Print message
print_message("Running CUT BayesA with reduced H2")

# Initialize results accumulator
bayes_results <- c()

# Loop through CUT heritability thresholds
for (h in cut_h2) {
  # Print threshold start
  print_message(paste("Starting BayesA CUT run for h2 =", h))

  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 |>
    filter(Trait == "CUT", H2 >= h)

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Make cluster for multi-environment BLUEs
  cl <- makeCluster(min(nclust, length(unique(blues_all_h2$Trait))))
  registerDoParallel(cl)

  # Fit multi-environment ASReml BLUEs for reduced-H2 environments
  me_cv <- foreach(
    trait = unique(blues_all_h2$Trait),
    .combine = rbind,
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Subset and format trait data
    a <- blues_all_h2[blues_all_h2$Trait == trait, ]
    a$SE_recip[is.infinite(a$SE_recip)] <- NA
    a <- drop_na(a)
    a[, 1:3] <- lapply(a[, 1:3], as.factor)
    a[, 4:6] <- lapply(a[, 4:6], as.numeric)

    # Fit ASReml model
    fit <- try(asreml(
      fixed = BLUE ~ ID,
      random = ~ idv(ENV),
      residual = ~ idv(units),
      weights = SE_recip,
      data = a
    ))

    # Return NA on failure or formatted BLUEs on success
    if (class(fit)[1] == "try-error") {
      return(NA)
    } else {
      pred <- predict.asreml(fit, classify = "ID", pworkspace = ws)$pvals |>
        select(ID, predicted.value) |>
        rename(BLUE = predicted.value)
      pred$Trait <- trait
      pred <- pred[c(1, 3, 2)]
      return(pred)
    }
  }

  # Unregister and stop ASReml cluster
  registerDoSEQ()
  stopCluster(cl)

  # Make cluster for Bayesian iterations
  cl <- makeCluster(nclust)
  registerDoParallel(cl)

  # Run parallel cross-validation and forward validation
  results_ba <- foreach(
    j = n_perms,
    .combine = rbind,
    .packages = c("BGLR", "tidyverse")
  ) %dopar% {
    # Filter CUT observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "CUT", ] |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns and exclude 2025 forward-validation year
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Filter to genotyped lines and sample 80/20 train/validation split
    valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
    a <- a[a$ID %in% valid_ids, ]
    train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
    val <- valid_ids[!valid_ids %in% train]

    # Mask validation phenotypes
    a[a$ID %in% val, "y"] <- NA
    a[a$ID %in% val, "SE_recip"] <- 1

    # Build marker incidence matrix
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Set MCMC parameters and isolated per-worker temp prefix
    n_iter <- 15000
    burn_in <- 5000
    save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

    # Fit BayesA model for cross-validation
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BayesA")
    )
    bayesA <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_cv,
      verbose = FALSE
    )

    # Extract GEBVs
    beta <- bayesA$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesA$mu + as.vector(g_hat)
    )

    # Calculate cross-validation correlation
    me_cv2 <- me_cv[me_cv$ID %in% val, ] |>
      filter(Trait == "CUT") |>
      rename("y" = "BLUE")
    ba_results <- left_join(geno_pred, me_cv2, by = "ID")
    ba_results <- ba_results[ba_results$ID %in% val, ]
    cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

    # Format 2025 forward-validation data
    f2 <- blues_all |>
      filter(Trait == "CUT") |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      ) |>
      rename("EXPT" = "LOC", "y" = "BLUE") |>
      filter(YR == "2025")
    f2$y <- NA
    f2$SE_recip <- 1

    # Combine training and forward-validation data
    a <- rbind(a, f2)
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Fit BayesA model for forward validation with isolated per-worker temp prefix
    save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BayesA")
    )
    bayesA_fv <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_fv,
      verbose = FALSE
    )

    # Extract forward-validation GEBVs
    beta <- bayesA_fv$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesA_fv$mu + as.vector(g_hat)
    )

    # Calculate forward-validation correlation
    me_fv2 <- me_fv[me_fv$ID %in% f2$ID, ] |>
      filter(Trait == "CUT") |>
      rename("y" = "BLUE")
    ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
    ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% me_fv2$ID, ]
    fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

    # Clean up per-worker BGLR temp files
    unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

    # Store iteration correlations
    ba_accuracy <- data.frame(
      model = "bayesA CUT",
      h2_threshold = h,
      iteration = j,
      cv_corr = cv_corr,
      fv_corr = fv_corr
    )

    # Return iteration results
    return(ba_accuracy)
  }

  # Unregister and stop BGLR cluster
  registerDoSEQ()
  stopCluster(cl)

  # Append threshold results
  bayes_results <- rbind(bayes_results, results_ba)

  # Print threshold completion
  print_message(paste("Finished BayesA CUT model for h2 =", h))
}

# Write results
write.csv(bayes_results, "BayesA h2 CUT results.csv", row.names = FALSE)

# Print message
print_message("CUT BayesA with reduced H2 complete")

#### BAYESLASSO CUT H2

# Print message
print_message("Running CUT BayesLASSO with reduced H2")

# Reset results accumulator
bayes_results <- c()

# Loop through CUT heritability thresholds
for (h in cut_h2) {
  # Print threshold start
  print_message(paste("Starting BayesLASSO CUT run for h2 =", h))

  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 |>
    filter(Trait == "CUT", H2 >= h)

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Make cluster for multi-environment BLUEs
  cl <- makeCluster(min(nclust, length(unique(blues_all_h2$Trait))))
  registerDoParallel(cl)

  # Fit multi-environment ASReml BLUEs for reduced-H2 environments
  me_cv <- foreach(
    trait = unique(blues_all_h2$Trait),
    .combine = rbind,
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Subset and format trait data
    a <- blues_all_h2[blues_all_h2$Trait == trait, ]
    a$SE_recip[is.infinite(a$SE_recip)] <- NA
    a <- drop_na(a)
    a[, 1:3] <- lapply(a[, 1:3], as.factor)
    a[, 4:6] <- lapply(a[, 4:6], as.numeric)

    # Fit ASReml model
    fit <- try(asreml(
      fixed = BLUE ~ ID,
      random = ~ idv(ENV),
      residual = ~ idv(units),
      weights = SE_recip,
      data = a
    ))

    # Return NA on failure or formatted BLUEs on success
    if (class(fit)[1] == "try-error") {
      return(NA)
    } else {
      pred <- predict.asreml(fit, classify = "ID", pworkspace = ws)$pvals |>
        select(ID, predicted.value) |>
        rename(BLUE = predicted.value)
      pred$Trait <- trait
      pred <- pred[c(1, 3, 2)]
      return(pred)
    }
  }

  # Unregister and stop ASReml cluster
  registerDoSEQ()
  stopCluster(cl)

  # Make cluster for Bayesian iterations
  cl <- makeCluster(nclust)
  registerDoParallel(cl)

  # Run parallel cross-validation and forward validation
  results_ba <- foreach(
    j = n_perms,
    .combine = rbind,
    .packages = c("BGLR", "tidyverse")
  ) %dopar% {
    # Filter CUT observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "CUT", ] |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns and exclude 2025 forward-validation year
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Filter to genotyped lines and sample 80/20 train/validation split
    valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
    a <- a[a$ID %in% valid_ids, ]
    train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
    val <- valid_ids[!valid_ids %in% train]

    # Mask validation phenotypes
    a[a$ID %in% val, "y"] <- NA
    a[a$ID %in% val, "SE_recip"] <- 1

    # Build marker incidence matrix
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Set MCMC parameters and isolated per-worker temp prefix
    n_iter <- 15000
    burn_in <- 5000
    save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

    # Fit BayesLASSO model for cross-validation
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BL")
    )
    bayesBL <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_cv,
      verbose = FALSE
    )

    # Extract GEBVs
    beta <- bayesBL$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesBL$mu + as.vector(g_hat)
    )

    # Calculate cross-validation correlation
    me_cv2 <- me_cv[me_cv$ID %in% val, ] |>
      filter(Trait == "CUT") |>
      rename("y" = "BLUE")
    ba_results <- left_join(geno_pred, me_cv2, by = "ID")
    ba_results <- ba_results[ba_results$ID %in% val, ]
    cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

    # Format 2025 forward-validation data
    f2 <- blues_all |>
      filter(Trait == "CUT") |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      ) |>
      rename("EXPT" = "LOC", "y" = "BLUE") |>
      filter(YR == "2025")
    f2$y <- NA
    f2$SE_recip <- 1

    # Combine training and forward-validation data
    a <- rbind(a, f2)
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Fit BayesLASSO model for forward validation with isolated per-worker temp prefix
    save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BL")
    )
    bayesBL_fv <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_fv,
      verbose = FALSE
    )

    # Extract forward-validation GEBVs
    beta <- bayesBL_fv$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesBL_fv$mu + as.vector(g_hat)
    )

    # Calculate forward-validation correlation
    me_fv2 <- me_fv[me_fv$ID %in% f2$ID, ] |>
      filter(Trait == "CUT") |>
      rename("y" = "BLUE")
    ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
    ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% me_fv2$ID, ]
    fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

    # Clean up per-worker BGLR temp files
    unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

    # Store iteration correlations
    ba_accuracy <- data.frame(
      model = "bayesLASSO CUT",
      h2_threshold = h,
      iteration = j,
      cv_corr = cv_corr,
      fv_corr = fv_corr
    )

    # Return iteration results
    return(ba_accuracy)
  }

  # Unregister and stop BGLR cluster
  registerDoSEQ()
  stopCluster(cl)

  # Append threshold results
  bayes_results <- rbind(bayes_results, results_ba)

  # Print threshold completion
  print_message(paste("Finished BayesLASSO CUT model for h2 =", h))
}

# Write results
write.csv(bayes_results, "BayesLASSO h2 CUT results.csv", row.names = FALSE)

# Print message
print_message("CUT BayesLASSO with reduced H2 complete")

#### SOLID BAYESA H2

# Print message
print_message("Running SOLID BayesA with reduced H2")

# Reset results accumulator
bayes_results <- c()

# Loop through SOLID heritability thresholds
for (h in solid_h2) {
  # Print threshold start
  print_message(paste("Starting BayesA SOLID run for h2 =", h))

  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 |>
    filter(Trait == "SOLID", H2 >= h)

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Make cluster for multi-environment BLUEs
  cl <- makeCluster(min(nclust, length(unique(blues_all_h2$Trait))))
  registerDoParallel(cl)

  # Fit multi-environment ASReml BLUEs for reduced-H2 environments
  me_cv <- foreach(
    trait = unique(blues_all_h2$Trait),
    .combine = rbind,
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Subset and format trait data
    a <- blues_all_h2[blues_all_h2$Trait == trait, ]
    a$SE_recip[is.infinite(a$SE_recip)] <- NA
    a <- drop_na(a)
    a[, 1:3] <- lapply(a[, 1:3], as.factor)
    a[, 4:6] <- lapply(a[, 4:6], as.numeric)

    # Fit ASReml model
    fit <- try(asreml(
      fixed = BLUE ~ ID,
      random = ~ idv(ENV),
      residual = ~ idv(units),
      weights = SE_recip,
      data = a
    ))

    # Return NA on failure or formatted BLUEs on success
    if (class(fit)[1] == "try-error") {
      return(NA)
    } else {
      pred <- predict.asreml(fit, classify = "ID", pworkspace = ws)$pvals |>
        select(ID, predicted.value) |>
        rename(BLUE = predicted.value)
      pred$Trait <- trait
      pred <- pred[c(1, 3, 2)]
      return(pred)
    }
  }

  # Unregister and stop ASReml cluster
  registerDoSEQ()
  stopCluster(cl)

  # Make cluster for Bayesian iterations
  cl <- makeCluster(nclust)
  registerDoParallel(cl)

  # Run parallel cross-validation and forward validation
  results_ba <- foreach(
    j = n_perms,
    .combine = rbind,
    .packages = c("BGLR", "tidyverse")
  ) %dopar% {
    # Filter SOLID observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "SOLID", ] |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns and exclude 2025 forward-validation year
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Filter to genotyped lines and sample 80/20 train/validation split
    valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
    a <- a[a$ID %in% valid_ids, ]
    train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
    val <- valid_ids[!valid_ids %in% train]

    # Mask validation phenotypes
    a[a$ID %in% val, "y"] <- NA
    a[a$ID %in% val, "SE_recip"] <- 1

    # Build marker incidence matrix
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Set MCMC parameters and isolated per-worker temp prefix
    n_iter <- 15000
    burn_in <- 5000
    save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

    # Fit BayesA model for cross-validation
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BayesA")
    )
    bayesA <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_cv,
      verbose = FALSE
    )

    # Extract GEBVs
    beta <- bayesA$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesA$mu + as.vector(g_hat)
    )

    # Calculate cross-validation correlation
    me_cv2 <- me_cv[me_cv$ID %in% val, ] |>
      filter(Trait == "SOLID") |>
      rename("y" = "BLUE")
    ba_results <- left_join(geno_pred, me_cv2, by = "ID")
    ba_results <- ba_results[ba_results$ID %in% val, ]
    cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

    # Format 2025 forward-validation data
    f2 <- blues_all |>
      filter(Trait == "SOLID") |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      ) |>
      rename("EXPT" = "LOC", "y" = "BLUE") |>
      filter(YR == "2025")
    f2$y <- NA
    f2$SE_recip <- 1

    # Combine training and forward-validation data
    a <- rbind(a, f2)
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Fit BayesA model for forward validation with isolated per-worker temp prefix
    save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BayesA")
    )
    bayesA_fv <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_fv,
      verbose = FALSE
    )

    # Extract forward-validation GEBVs
    beta <- bayesA_fv$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesA_fv$mu + as.vector(g_hat)
    )

    # Calculate forward-validation correlation
    me_fv2 <- me_fv[me_fv$ID %in% f2$ID, ] |>
      filter(Trait == "SOLID") |>
      rename("y" = "BLUE")
    ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
    ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% me_fv2$ID, ]
    fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

    # Clean up per-worker BGLR temp files
    unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

    # Store iteration correlations
    ba_accuracy <- data.frame(
      model = "bayesA SOLID",
      h2_threshold = h,
      iteration = j,
      cv_corr = cv_corr,
      fv_corr = fv_corr
    )

    # Return iteration results
    return(ba_accuracy)
  }

  # Unregister and stop BGLR cluster
  registerDoSEQ()
  stopCluster(cl)

  # Append threshold results
  bayes_results <- rbind(bayes_results, results_ba)

  # Print threshold completion
  print_message(paste("Finished BayesA SOLID model for h2 =", h))
}

# Write results
write.csv(bayes_results, "BayesA h2 SOLID results.csv", row.names = FALSE)

# Print message
print_message("SOLID BayesA with reduced H2 complete")

#### BAYESLASSO SOLID H2

# Print message
print_message("Running SOLID BayesLASSO with reduced H2")

# Reset results accumulator
bayes_results <- c()

# Loop through SOLID heritability thresholds
for (h in solid_h2) {
  # Print threshold start
  print_message(paste("Starting BayesLASSO SOLID run for h2 =", h))

  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 |>
    filter(Trait == "SOLID", H2 >= h)

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Make cluster for multi-environment BLUEs
  cl <- makeCluster(min(nclust, length(unique(blues_all_h2$Trait))))
  registerDoParallel(cl)

  # Fit multi-environment ASReml BLUEs for reduced-H2 environments
  me_cv <- foreach(
    trait = unique(blues_all_h2$Trait),
    .combine = rbind,
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Subset and format trait data
    a <- blues_all_h2[blues_all_h2$Trait == trait, ]
    a$SE_recip[is.infinite(a$SE_recip)] <- NA
    a <- drop_na(a)
    a[, 1:3] <- lapply(a[, 1:3], as.factor)
    a[, 4:6] <- lapply(a[, 4:6], as.numeric)

    # Fit ASReml model
    fit <- try(asreml(
      fixed = BLUE ~ ID,
      random = ~ idv(ENV),
      residual = ~ idv(units),
      weights = SE_recip,
      data = a
    ))

    # Return NA on failure or formatted BLUEs on success
    if (class(fit)[1] == "try-error") {
      return(NA)
    } else {
      pred <- predict.asreml(fit, classify = "ID", pworkspace = ws)$pvals |>
        select(ID, predicted.value) |>
        rename(BLUE = predicted.value)
      pred$Trait <- trait
      pred <- pred[c(1, 3, 2)]
      return(pred)
    }
  }

  # Unregister and stop ASReml cluster
  registerDoSEQ()
  stopCluster(cl)

  # Make cluster for Bayesian iterations
  cl <- makeCluster(nclust)
  registerDoParallel(cl)

  # Run parallel cross-validation and forward validation
  results_ba <- foreach(
    j = n_perms,
    .combine = rbind,
    .packages = c("BGLR", "tidyverse")
  ) %dopar% {
    # Filter SOLID observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "SOLID", ] |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns and exclude 2025 forward-validation year
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Filter to genotyped lines and sample 80/20 train/validation split
    valid_ids <- rownames(geno)[rownames(geno) %in% unique(a$ID)]
    a <- a[a$ID %in% valid_ids, ]
    train <- sample(valid_ids, size = round(length(valid_ids) * 0.8, digits = 0))
    val <- valid_ids[!valid_ids %in% train]

    # Mask validation phenotypes
    a[a$ID %in% val, "y"] <- NA
    a[a$ID %in% val, "SE_recip"] <- 1

    # Build marker incidence matrix
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Set MCMC parameters and isolated per-worker temp prefix
    n_iter <- 15000
    burn_in <- 5000
    save_prefix_cv <- file.path(tempdir(), paste0("bglr_cv_", Sys.getpid(), "_", j, "_"))

    # Fit BayesLASSO model for cross-validation
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BL")
    )
    bayesBL <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_cv,
      verbose = FALSE
    )

    # Extract GEBVs
    beta <- bayesBL$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesBL$mu + as.vector(g_hat)
    )

    # Calculate cross-validation correlation
    me_cv2 <- me_cv[me_cv$ID %in% val, ] |>
      filter(Trait == "SOLID") |>
      rename("y" = "BLUE")
    ba_results <- left_join(geno_pred, me_cv2, by = "ID")
    ba_results <- ba_results[ba_results$ID %in% val, ]
    cv_corr <- cor(ba_results$y, ba_results$yhat, use = "complete.obs")

    # Format 2025 forward-validation data
    f2 <- blues_all |>
      filter(Trait == "SOLID") |>
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) |>
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      ) |>
      rename("EXPT" = "LOC", "y" = "BLUE") |>
      filter(YR == "2025")
    f2$y <- NA
    f2$SE_recip <- 1

    # Combine training and forward-validation data
    a <- rbind(a, f2)
    ids <- intersect(unique(a$ID), rownames(geno))
    a <- a[a$ID %in% ids, ]
    a$ID <- factor(a$ID, levels = ids)
    M <- geno[ids, , drop = FALSE]
    Z <- model.matrix(~ 0 + ID, data = a)
    X_obs <- Z %*% M

    # Fit BayesLASSO model for forward validation with isolated per-worker temp prefix
    save_prefix_fv <- file.path(tempdir(), paste0("bglr_fv_", Sys.getpid(), "_", j, "_"))
    eta <- list(
      ENV = list(X = model.matrix(~ 0 + ENV, data = a), model = "BRR"),
      M = list(X = X_obs, model = "BL")
    )
    bayesBL_fv <- BGLR(
      y = a$y,
      ETA = eta,
      weights = a$SE_recip,
      nIter = n_iter,
      burnIn = burn_in,
      saveAt = save_prefix_fv,
      verbose = FALSE
    )

    # Extract forward-validation GEBVs
    beta <- bayesBL_fv$ETA[[2]]$b
    g_hat <- M %*% beta
    geno_pred <- data.frame(
      ID = rownames(M),
      yhat = bayesBL_fv$mu + as.vector(g_hat)
    )

    # Calculate forward-validation correlation
    me_fv2 <- me_fv[me_fv$ID %in% f2$ID, ] |>
      filter(Trait == "SOLID") |>
      rename("y" = "BLUE")
    ba_results_fv <- left_join(geno_pred, me_fv2, by = "ID")
    ba_results_fv <- ba_results_fv[ba_results_fv$ID %in% me_fv2$ID, ]
    fv_corr <- cor(ba_results_fv$y, ba_results_fv$yhat, use = "complete.obs")

    # Clean up per-worker BGLR temp files
    unlink(c(paste0(save_prefix_cv, "*"), paste0(save_prefix_fv, "*")))

    # Store iteration correlations
    ba_accuracy <- data.frame(
      model = "bayesLASSO SOLID",
      h2_threshold = h,
      iteration = j,
      cv_corr = cv_corr,
      fv_corr = fv_corr
    )

    # Return iteration results
    return(ba_accuracy)
  }

  # Unregister and stop BGLR cluster
  registerDoSEQ()
  stopCluster(cl)

  # Append threshold results
  bayes_results <- rbind(bayes_results, results_ba)

  # Print threshold completion
  print_message(paste("Finished BayesLASSO SOLID model for h2 =", h))
}

# Write results
write.csv(bayes_results, "BayesLASSO h2 SOLID results.csv", row.names = FALSE)

# Print message
print_message("All Bayesian models complete")

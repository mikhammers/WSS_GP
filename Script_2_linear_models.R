#ADD ", use = "complete.obs"" to all the corr statements

#### WRITE FUNCTIONS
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

# Set seed
set.seed(24)

# Limit RcppParallel/gaston threads to 1 to prevent thread contention with parallel workers
RcppParallel::setThreadOptions(numThreads = 1)

#### CUT UNIVARIATE

# Print message
print_message("Reading in BLUEs")

# Read in blues
blues <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)

# Read in the forward validation blues
fval <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)

# Bind them
blues_all <- rbind(blues, fval)

# Calculate the reciprical
blues_all$SE_recip <- (1 / blues_all$SE)
fval$SE_recip <- (1 / fval$SE)

# Print message
print_message("Head of the total BLUEs")

# Show the head of the total data
head(blues_all)

# Read in multi-environmental forward validation blues
me_fv <- read.csv("me_FWD_blues.csv", header = TRUE, as.is = TRUE)

# Print message
print_message("Reading in genetic information")

# Read in genetic data
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE)) - 1

# Print message
print_message("Dimensions of genetic information")

# Show genotypic matrix dims
dim(geno)

# Display header
print_message("Filtering genetic information")
geno <- geno[(rownames(geno) %in% blues_all$ID), ]
dim(geno)

# Run GRM
print_message("Calculating GRM")
print_message(paste("System Time:", Sys.time()))
grm <- A.mat(geno)
print_message("Done")
print_message(paste("System Time:", Sys.time()))

# Set number of clusters
nclust <- ifelse(Sys.info()["nodename"] == "csuwheatlab", 12, 2)

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Parse command-line argument for testing mode (default FALSE)
args <- commandArgs(trailingOnly = TRUE)
testing <- length(args) > 0 && tolower(args[1]) %in% c("true", "t", "1", "--testing", "-t")

# Set perms based on testing mode
n_perms <- if (testing) 1:2 else 1:100

# Print testing mode status
print_message(paste("Testing mode:", testing, "| Permutations:", length(n_perms)))

# Set the workspace
ws <- ifelse(Sys.info()["nodename"] == "csuwheatlab", "7gb", "2gb")

# Print message
print_message("Running CUT univariate GBLUP")

# Run CUT univariate GBLUP in parallel (exclude unused geno matrix)
cut_univariate <- foreach(
  i = n_perms,
  .combine = rbind,
  .noexport = "geno",
  .packages = c("asreml", "tidyverse")
) %dopar% {
  # Filter data
  a <- blues_all[blues_all$Trait == "CUT", ]
  a <- a %>%
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )

  # Resign col names
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

  # Drop validation
  a <- a[a$YR != "2025", ]

  # Coerce data
  a[, 1:4] <- lapply(a[, 1:4], as.factor) # make first two columns into levels
  a[, 5:6] <- lapply(a[, 5:6], as.numeric) # make everything else numeric

  # select out only the lines in dataset from the grm
  grm_blues <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm_blues), ] # make sure the lines in the dataframe are in the grm

  # partition data randomly between train and test populations (80/20)
  train <- sample(rownames(grm_blues),
    size = round(length(unique(a[, 1])) * .8, digits = 0)
  )
  test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

  if (isFALSE(unique(test %in% train))) {
    # for testing
    print(paste(
      "Subdivsion of training and test successful;",
      "proceeding with analysis."
    ))
  } else {
    print(paste(
      "Subdivsion of training and test unsuccessful;",
      "check grm for duplicated name..."
    ))
  }

  assign("a", a, envir = globalenv())
  assign("grm_blues", grm_blues, envir = globalenv())

  # adjusted means (BLUEs) for training data
  test_preds_actual <- asreml(
    fixed = y ~ ID,
    random = ~ id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    data = a
  )

  test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals
  test_preds_actual <- test_preds_actual %>%
    filter(ID %in% test) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUE = predicted.value)

  # partition dataset for test set
  a[a$ID %in% test, "y"] <- NA
  assign("a", a, envir = globalenv())

  # run ASREML gBLUP
  train_preds_predicted <- asreml(
    fixed = y ~ 1,
    random = ~ vm(ID, grm_blues) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    data = a
  )

  # pull predictions for test
  train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals
  train_preds_predicted <- train_preds_predicted %>%
    filter(ID %in% test_preds_actual$ID) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUP = predicted.value)
  # put together results
  cv_corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

  # calculate correlation
  corr <- cor(cv_corr[, 2:ncol(cv_corr)])[1, 2]
  head(corr)

  # Pull 2025 CUT records for forward validation
  f <- blues_all %>%
    filter(Trait == "CUT") %>%
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    ) %>%
    filter(YR == "2025")

  # Rename columns and append to training data
  colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- rbind(a, f)

  # Subset GRM to lines present in dataset
  grm <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm), ]

  # Mask 2025 phenotypes for forward prediction
  a$y[a$YR == 2025] <- NA

  # Assign objects to global env for ASReml predict()
  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())

  # Fit forward-validation GBLUP
  forward_prediction <- asreml(
    fixed = y ~ 1,
    random = ~ vm(ID, grm) + id(ENV),
    residual = ~ id(units),
    na.action = na.method("include"),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # Extract predictions for 2025 lines
  forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals
  b <- me_fv[me_fv$Trait == "CUT", ]
  forward_prediction <- forward_prediction %>%
    filter(ID %in% b$ID) %>%
    select(ID, predicted.value) %>%
    rename(FV_BLUE = predicted.value)

  # Join actual and predicted values
  fv_corr <- full_join(b, forward_prediction, by = c("ID")) %>% drop_na()

  # Calculate forward-validation correlation
  corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2]

  # Build iteration result row
  model_corrs <- data.frame(
    model = "GBLUP",
    trait = "CUT",
    iteration = i,
    cv_corr = corr,
    fv_corr = corr_fv
  )
  colnames(model_corrs) <- c("model", "trait", "iteration", "cv_corr", "fv_corr")

  # Return result
  return(model_corrs)
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Store CUT univariate results
results <- cut_univariate

# Remove temporary object
rm(cut_univariate)

# Print message
print_message("CUT univariate GBLUP complete")

#### SOLID UNIVARIATE

# Print message
print_message("Running SOLID univariate GBLUP")

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Run SOLID univariate GBLUP in parallel (exclude unused geno matrix)
solid_univariate <- foreach(
  i = n_perms,
  .combine = rbind,
  .noexport = "geno",
  .packages = c("asreml", "tidyverse")
) %dopar% {
  a <- blues_all[blues_all$Trait == "SOLID", ]
  a <- a %>% # was originally a <- a
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )

  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

  a <- a[a$YR != "2025", ]

  a[, 1:4] <- lapply(a[, 1:4], as.factor) # make first two columns into levels
  a[, 5:6] <- lapply(a[, 5:6], as.numeric) # make everything else numeric

  # select out only the lines in dataset from the grm
  grm_blues <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm_blues), ] # make sure the lines in the dataframe are in the grm

  # partition data randomly between train and test populations (80/20)
  train <- sample(rownames(grm_blues),
    size = round(length(unique(a[, 1])) * .8, digits = 0)
  )
  test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

  if (isFALSE(unique(test %in% train))) {
    # for testing
    print(paste(
      "Subdivsion of training and test successful;",
      "proceeding with analysis."
    ))
  } else {
    print(paste(
      "Subdivsion of training and test unsuccessful;",
      "check grm for duplicated name..."
    ))
  }

  assign("a", a, envir = globalenv())
  assign("grm_blues", grm_blues, envir = globalenv())

  # adjusted means (BLUEs) for training data
  test_preds_actual <- asreml(
    fixed = y ~ ID,
    random = ~ id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    data = a
  )

  test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals
  test_preds_actual <- test_preds_actual %>%
    filter(ID %in% test) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUE = predicted.value)

  # Mask test phenotypes
  a[a$ID %in% test, "y"] <- NA
  assign("a", a, envir = globalenv())

  # Fit training GBLUP
  train_preds_predicted <- asreml(
    fixed = y ~ 1,
    random = ~ vm(ID, grm_blues) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    data = a
  )

  # pull predictions for test
  train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals
  train_preds_predicted <- train_preds_predicted %>%
    filter(ID %in% test_preds_actual$ID) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUP = predicted.value)
  # put together results
  cv_corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

  # calculate correlation
  corr <- cor(cv_corr[, 2:ncol(cv_corr)])[1, 2]
  head(corr)

  # Pull 2025 SOLID records for forward validation
  f <- blues_all %>%
    # Filter to SOLID for forward validation 2025 rows
    filter(Trait == "SOLID") %>%
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    ) %>%
    filter(YR == "2025")
  colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- rbind(a, f)

  # select out only the lines in dataset from the grm
  grm <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm), ] # make sure the lines in the dataframe are in the grm

  # partition data so that 2025 data has an NA and 2013 through 2024 has BLUEs
  a$y[a$YR == 2025] <- NA

  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())

  # a

  # run ASREML gBLUP
  forward_prediction <- asreml(
    fixed = y ~ 1,
    random = ~ vm(ID, grm) + id(ENV),
    residual = ~ id(units),
    na.action = na.method("include"),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # pull predictions for test
  forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

  b <- me_fv[me_fv$Trait == "SOLID", ]

  forward_prediction <- forward_prediction %>%
    filter(ID %in% b$ID) %>%
    select(ID, predicted.value) %>%
    rename(FV_BLUE = predicted.value)

  # put together results
  fv_corr <- full_join(b, forward_prediction, by = c("ID"))
  fv_corr <- drop_na(fv_corr)

  # calculate correlation
  corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2] # CHECK THIS FOR APPROPRIATE COLUMNS
  head(corr_fv)

  model_corrs <- data.frame(
    model = "GBLUP",
    trait = "SOLID",
    iteration = i,
    cv_corr = corr,
    fv_corr = corr_fv
  )

  colnames(model_corrs) <- c("model", "trait", "iteration", "cv_corr", "fv_corr")

  # Return iteration result
  return(model_corrs)
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Append SOLID univariate results
results <- rbind(results, solid_univariate)

# Remove temporary object
rm(solid_univariate)

# Print message
print_message("Univariate GBLUPs complete")

# Write results
write.csv(results, "SOLID uni_GBLUP.csv")

#### 3B FE CUT

# Print message
print_message("Running CUT 3B fixed-effect GBLUP")

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Initialize fixed-effect results
fe_models <- c()

# Run CUT 3B fixed-effect GBLUP in parallel
cut_fe_gs <- foreach(
  w = n_perms,
  .combine = rbind,
  .packages = c("asreml", "tidyverse")
) %dopar% {
  # selecting markers of interest
  geno_df <- as.data.frame(geno)
  markers <- as.data.frame(select(geno_df, "S3B_844887153"))
  head(markers)
  dim(markers)
  markers$S3B_844887153 <- as.factor(markers$S3B_844887153)
  head(markers)

  a <- blues_all[blues_all$Trait == "CUT", ]
  a <- a %>% # was originally a <- a
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  a[, 1:4] <- lapply(a[, 1:4], as.factor) # make first two columns into levels
  a[, 5:6] <- lapply(a[, 5:6], as.numeric) # make everything else numeric

  # select out only the lines in dataset from the grm
  grm_blues <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm), ] # make sure the lines in the dataframe are in the grm

  b <- as.data.frame(a$ID)
  head(markers)

  m <- c()

  for (i in a$ID) {
    for (j in rownames(markers)) {
      if (i %in% j) {
        m <- rbind(m, markers[j, ])
      }
    }
  }

  dim(m)
  a <- cbind(a, m)
  dim(a)
  a$m <- as.factor(a$m)
  e <- unique(a$ENV)

  # partition data randomly between train and test populations (80/20)
  train <- sample(rownames(grm_blues),
    size = round(length(unique(a[, 1])) * .8, digits = 0)
  )
  test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

  if (isFALSE(unique(test %in% train))) {
    # for testing
    print(paste(
      "Subdivsion of training and test successful;",
      "proceeding with analysis."
    ))
  } else {
    print(paste(
      "Subdivsion of training and test unsuccessful;",
      "check grm for duplicated name..."
    ))
  }

  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())
  assign("m", m, envir = globalenv())

  # adjusted means (BLUEs) for training data
  test_preds_actual <- asreml(
    fixed = y ~ ID,
    random = ~ id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals
  test_preds_actual <- test_preds_actual %>%
    filter(ID %in% test) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUE = predicted.value)

  # partition dataset for test set
  a[a$ID %in% test, "y"] <- NA
  assign("a", a, envir = globalenv())

  # run ASREML gBLUP
  train_preds_predicted <- asreml(
    fixed = y ~ 1 + m,
    random = ~ vm(ID, grm) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # pull predictions for test
  train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals
  train_preds_predicted <- train_preds_predicted %>%
    filter(ID %in% test_preds_actual$ID) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUP = predicted.value)
  # put together results
  corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

  # calculate correlation
  cv_corr <- cor(corr[, 2:ncol(corr)])[1, 2]

  # Forward validation
  c <- blues_all[blues_all$Trait == "CUT", ]
  c <- c %>% # was originally a <- a
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )
  colnames(c) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  c <- c[c$YR == "2025", ]
  c$y <- NA

  a <- a[1:6]
  a <- rbind(a, c)

  m <- c()

  for (i in a$ID) {
    for (j in rownames(markers)) {
      if (i %in% j) {
        m <- rbind(m, markers[j, ])
      }
    }
  }

  dim(m)
  a <- cbind(a, m)
  dim(a)

  # select out only the lines in dataset from the grm
  grm <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm), ] # make sure the lines in the dataframe are in the grm

  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())

  # run ASREML gBLUP
  forward_prediction <- asreml(
    fixed = y ~ 1 + m,
    random = ~ vm(ID, grm) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # pull predictions for test
  forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

  b <- me_fv[me_fv$Trait == "CUT", ]

  forward_prediction <- forward_prediction %>%
    filter(ID %in% b$ID) %>%
    select(ID, predicted.value) %>%
    rename(FV_BLUE = predicted.value)

  # put together results
  fv_corr <- full_join(b, forward_prediction, by = c("ID"))
  fv_corr <- drop_na(fv_corr)

  # calculate correlation
  corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2] # CHECK THIS FOR APPROPRIATE COLUMNS
  head(corr_fv)

  model_corrs <- data.frame(
    model = "GBLUP with SSt1 as Fixed Effect",
    trait = "CUT",
    iteration = w,
    cv_corr = cv_corr,
    fv_corr = corr_fv
  )

  colnames(model_corrs) <- c("model", "trait", "iteration", "cv_corr", "fv_corr")

  # Return iteration result
  return(model_corrs)
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Append CUT 3B FE results
fe_models <- rbind(fe_models, cut_fe_gs)

# Print message
print_message("CUT 3B fixed-effect GBLUP complete")

#### SOLID 3B FE

# Print message
print_message("Running SOLID 3B fixed-effect GBLUP")

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Run SOLID 3B fixed-effect GBLUP in parallel
solid_fe_gs <- foreach(
  w = n_perms,
  .combine = rbind,
  .packages = c("asreml", "tidyverse")
) %dopar% {
  # selecting markers of interest
  geno_df <- as.data.frame(geno)
  markers <- as.data.frame(select(geno_df, "S3B_844887153"))
  head(markers)
  dim(markers)
  markers$S3B_844887153 <- as.factor(markers$S3B_844887153)
  head(markers)

  a <- blues_all[blues_all$Trait == "SOLID", ]
  a <- a %>% # was originally a <- a
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )
  colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  a <- a[a$YR != "2025", ]

  a[, 1:4] <- lapply(a[, 1:4], as.factor) # make first two columns into levels
  a[, 5:6] <- lapply(a[, 5:6], as.numeric) # make everything else numeric

  # select out only the lines in dataset from the grm
  grm_blues <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm), ] # make sure the lines in the dataframe are in the grm

  b <- as.data.frame(a$ID)
  head(markers)

  m <- c()

  for (i in a$ID) {
    for (j in rownames(markers)) {
      if (i %in% j) {
        m <- rbind(m, markers[j, ])
      }
    }
  }

  dim(m)
  a <- cbind(a, m)
  dim(a)
  a$m <- as.factor(a$m)
  e <- unique(a$ENV)

  # partition data randomly between train and test populations (80/20)
  train <- sample(rownames(grm_blues),
    size = round(length(unique(a[, 1])) * .8, digits = 0)
  )
  test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

  if (isFALSE(unique(test %in% train))) {
    # for testing
    print(paste(
      "Subdivsion of training and test successful;",
      "proceeding with analysis."
    ))
  } else {
    print(paste(
      "Subdivsion of training and test unsuccessful;",
      "check grm for duplicated name..."
    ))
  }

  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())
  assign("m", m, envir = globalenv())

  # adjusted means (BLUEs) for training data
  test_preds_actual <- asreml(
    fixed = y ~ ID,
    random = ~ id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals
  test_preds_actual <- test_preds_actual %>%
    filter(ID %in% test) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUE = predicted.value)

  # partition dataset for test set
  a[a$ID %in% test, "y"] <- NA
  assign("a", a, envir = globalenv())

  # run ASREML gBLUP
  train_preds_predicted <- asreml(
    fixed = y ~ 1 + m,
    random = ~ vm(ID, grm) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # pull predictions for test
  train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals
  train_preds_predicted <- train_preds_predicted %>%
    filter(ID %in% test_preds_actual$ID) %>%
    select(ID, predicted.value) %>%
    rename(UV_BLUP = predicted.value)
  # put together results
  corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

  # calculate correlation
  cv_corr <- cor(corr[, 2:ncol(corr)], use = "complete.obs")[1, 2]

  # Forward validation
  c <- blues_all[blues_all$Trait == "SOLID", ]
  c <- c %>% # was originally a <- a
    select(
      all_of("ID"),
      all_of("ENV"),
      all_of("BLUE"),
      all_of("SE_recip")
    ) %>%
    separate(
      col = ENV, # The column to separate
      into = c("YR", "LOC"), # New column names
      sep = ":", # The delimiter (colon)
      remove = FALSE,
      extra = "drop"
    )
  colnames(c) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
  c <- c[c$YR == "2025", ]
  c$y <- NA

  a <- a[1:6]
  a <- rbind(a, c)

  m <- c()

  for (i in a$ID) {
    for (j in rownames(markers)) {
      if (i %in% j) {
        m <- rbind(m, markers[j, ])
      }
    }
  }

  dim(m)
  a <- cbind(a, m)
  dim(a)

  # select out only the lines in dataset from the grm
  grm_fv <- grm[
    rownames(grm) %in% unique(a[, 1]),
    colnames(grm) %in% unique(a[, 1])
  ]
  a <- a[a[, 1] %in% rownames(grm_fv), ] # make sure the lines in the dataframe are in the grm

  assign("a", a, envir = globalenv())
  assign("grm", grm, envir = globalenv())

  # run ASREML gBLUP
  forward_prediction <- asreml(
    fixed = y ~ 1 + m,
    random = ~ vm(ID, grm_fv) + id(ENV),
    residual = ~ id(units),
    weights = SE_recip,
    workspace = ws,
    data = a
  )

  # pull predictions for test
  forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

  b <- me_fv[me_fv$Trait == "SOLID", ]

  forward_prediction <- forward_prediction %>%
    filter(ID %in% b$ID) %>%
    select(ID, predicted.value) %>%
    rename(FV_BLUE = predicted.value)

  # put together results
  fv_corr <- full_join(b, forward_prediction, by = c("ID"))
  fv_corr <- drop_na(fv_corr)

  # calculate correlation
  corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)], use = "complete.obs")[1, 2] # CHECK THIS FOR APPROPRIATE COLUMNS
  head(corr_fv)

  model_corrs <- data.frame(
    model = "GBLUP with SSt1 as Fixed Effect",
    trait = "SOLID",
    iteration = w,
    cv_corr = cv_corr,
    fv_corr = corr_fv
  )

  colnames(model_corrs) <- c("model", "trait", "iteration", "cv_corr", "fv_corr")

  # Return iteration result
  return(model_corrs)
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Append SOLID 3B FE results
fe_models <- rbind(fe_models, solid_fe_gs)

# Write results
write.csv(fe_models, "fe_models.csv")

# Remove temporary objects
rm(fe_models, solid_fe_gs, cut_fe_gs)

# Print message
print_message("3B fixed-effect GBLUPs complete")


#### REDUCED H2 MODELS

# Print message
print_message("Loading data for reduced-H2 models")

# Read heritability thresholds and within-environment H2
cut_h2 <- readRDS("cut_h2.rds")
solid_h2 <- readRDS("solid_h2.rds")
UV_h2 <- read.csv("Within ENV H2.csv", header = TRUE, as.is = TRUE)

#### CUT UNI WITH REDUCED H2

# Print message
print_message("Running CUT univariate reduced-H2 GBLUP")

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Initialize univariate H2 results
uni_h2_results <- c()

# Loop through CUT heritability thresholds
for (h in cut_h2) {
  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 %>%
    filter(
      Trait == "CUT",
      H2 >= h
    )

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Initialize iteration results
  cut_univariate <- c()

  # Run parallel cross-validation and forward validation
  cut_univariate <- foreach(
    i = n_perms,
    .combine = rbind,
    .noexport = "geno",
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Filter CUT observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "CUT", ] %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Exclude 2025 forward-validation year
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in dataset
    grm_blues <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_blues), ]

    # Sample 80/20 training and testing sets
    train <- sample(
      rownames(grm_blues),
      size = round(length(unique(a[, 1])) * .8, digits = 0)
    )
    test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

    # Verify training and testing sets do not overlap
    if (isFALSE(unique(test %in% train))) {
      print(paste(
        "Subdivsion of training and test successful;",
        "proceeding with analysis."
      ))
    } else {
      print(paste(
        "Subdivsion of training and test unsuccessful;",
        "check grm for duplicated name..."
      ))
    }

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_blues", grm_blues, envir = globalenv())

    # Fit fixed-effect model to obtain observed test BLUEs
    test_preds_actual <- asreml(
      fixed = y ~ ID,
      random = ~ id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      data = a
    )

    # Extract observed BLUEs for test set
    test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUE = predicted.value)

    # Mask test phenotypes for cross-validation
    a[a$ID %in% test, "y"] <- NA
    assign("a", a, envir = globalenv())

    # Fit GBLUP model on training set
    train_preds_predicted <- asreml(
      fixed = y ~ 1,
      random = ~ vm(ID, grm_blues) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      data = a
    )

    # Extract predicted GEBVs for test set
    train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test_preds_actual$ID) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUP = predicted.value)

    # Combine observed and predicted values for cross-validation
    cv_corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

    # Calculate cross-validation correlation
    corr <- cor(cv_corr[, 2:ncol(cv_corr)])[1, 2]

    # Format 2025 forward-validation data
    f <- fval %>%
      filter(Trait == "CUT") %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )
    colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Combine training and forward-validation data
    a <- rbind(a, f)

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in combined dataset
    grm_fv <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_fv), ]

    # Mask 2025 forward-validation phenotypes
    a$y[a$YR == 2025] <- NA

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_fv", grm_fv, envir = globalenv())

    # Fit GBLUP model for forward validation
    forward_prediction <- asreml(
      fixed = y ~ 1,
      random = ~ vm(ID, grm_fv) + id(ENV),
      residual = ~ id(units),
      na.action = na.method("include"),
      weights = SE_recip,
      workspace = ws,
      data = a
    )

    # Extract forward-validation GEBVs
    forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

    # Filter multi-environment forward-validation BLUEs for CUT
    b <- me_fv[me_fv$Trait == "CUT", ]

    # Keep forward-validation predictions matching observed IDs
    forward_prediction <- forward_prediction %>%
      filter(ID %in% b$ID) %>%
      select(ID, predicted.value) %>%
      rename(FV_BLUE = predicted.value)

    # Combine observed and predicted forward-validation values
    fv_corr <- full_join(b, forward_prediction, by = c("ID")) %>% drop_na()

    # Calculate forward-validation correlation
    corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2]

    # Store iteration correlations
    model_corrs <- data.frame(
      model = "CUT Univariate",
      h2_threshold = h,
      iteration = i,
      cv_corr = corr,
      fv_corr = corr_fv
    )

    # Return iteration results
    return(model_corrs)
  }

  # Append threshold results
  uni_h2_results <- rbind(uni_h2_results, cut_univariate)

  # Print threshold progress
  print_message(paste("CUT univariate reduced-H2 threshold", h, "complete"))
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Write results
write.csv(uni_h2_results, "CUT GBLUP H2.csv", row.names = FALSE)

# Save CUT univariate H2 results before resetting for SOLID
cut_uni_h2_results <- uni_h2_results

# Print message
print_message("CUT univariate with reduced H2 complete")

#### SOLID UNI WITH REDUCED H2

# Print message
print_message("Running SOLID univariate with reduced H2")

# Initialize univariate H2 results
uni_h2_results <- c()

# Make cluster
cl <- makeCluster(nclust)

# Register cluster
registerDoParallel(cl)

# Loop through SOLID heritability thresholds
for (h in solid_h2) {
  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 %>%
    filter(
      Trait == "SOLID",
      H2 >= h
    )

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Initialize iteration results
  solid_univariate <- c()

  # Run parallel cross-validation and forward validation
  solid_univariate <- foreach(
    i = n_perms,
    .combine = rbind,
    .noexport = "geno",
    .packages = c("asreml", "tidyverse")
  ) %dopar% {
    # Filter SOLID observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "SOLID", ] %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Exclude 2025 forward-validation year
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in dataset
    grm_blues <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_blues), ]

    # Sample 80/20 training and testing sets
    train <- sample(
      rownames(grm_blues),
      size = round(length(unique(a[, 1])) * .8, digits = 0)
    )
    test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

    # Verify training and testing sets do not overlap
    if (isFALSE(unique(test %in% train))) {
      print(paste(
        "Subdivsion of training and test successful;",
        "proceeding with analysis."
      ))
    } else {
      print(paste(
        "Subdivsion of training and test unsuccessful;",
        "check grm for duplicated name..."
      ))
    }

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_blues", grm_blues, envir = globalenv())

    # Fit fixed-effect model to obtain observed test BLUEs
    test_preds_actual <- asreml(
      fixed = y ~ ID,
      random = ~ id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      data = a
    )

    # Extract observed BLUEs for test set
    test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUE = predicted.value)

    # Mask test phenotypes for cross-validation
    a[a$ID %in% test, "y"] <- NA
    assign("a", a, envir = globalenv())

    # Fit GBLUP model on training set
    train_preds_predicted <- asreml(
      fixed = y ~ 1,
      random = ~ vm(ID, grm_blues) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      data = a
    )

    # Extract predicted GEBVs for test set
    train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test_preds_actual$ID) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUP = predicted.value)

    # Combine observed and predicted values for cross-validation
    cv_corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

    # Calculate cross-validation correlation
    corr <- cor(cv_corr[, 2:ncol(cv_corr)])[1, 2]

    # Format 2025 forward-validation data
    f <- fval %>%
      filter(Trait == "SOLID") %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )
    colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Combine training and forward-validation data
    a <- rbind(a, f)

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in combined dataset
    grm_fv <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_fv), ]

    # Mask 2025 forward-validation phenotypes
    a$y[a$YR == 2025] <- NA

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_fv", grm_fv, envir = globalenv())

    # Fit GBLUP model for forward validation
    forward_prediction <- asreml(
      fixed = y ~ 1,
      random = ~ vm(ID, grm_fv) + id(ENV),
      residual = ~ id(units),
      na.action = na.method("include"),
      weights = SE_recip,
      workspace = ws,
      data = a
    )

    # Extract forward-validation GEBVs
    forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

    # Filter multi-environment forward-validation BLUEs for SOLID
    b <- me_fv[me_fv$Trait == "SOLID", ]

    # Keep forward-validation predictions matching observed IDs
    forward_prediction <- forward_prediction %>%
      filter(ID %in% b$ID) %>%
      select(ID, predicted.value) %>%
      rename(FV_BLUE = predicted.value)

    # Combine observed and predicted forward-validation values
    fv_corr <- full_join(b, forward_prediction, by = c("ID")) %>% drop_na()

    # Calculate forward-validation correlation
    corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2]

    # Store iteration correlations
    model_corrs <- data.frame(
      model = "SOLID Univariate",
      h2_threshold = h,
      iteration = i,
      cv_corr = corr,
      fv_corr = corr_fv
    )

    # Return iteration results
    return(model_corrs)
  }

  # Append threshold results
  uni_h2_results <- rbind(uni_h2_results, solid_univariate)

  # Print threshold progress
  print_message(paste("SOLID univariate reduced-H2 threshold", h, "complete"))
}

# Unregister cluster
registerDoSEQ()

# Stop cluster
stopCluster(cl)

# Write results
write.csv(uni_h2_results, "GBLUP uni SOLID results h2.csv", row.names = FALSE)

# Print message
print_message("SOLID univariate with reduced H2 complete")

#### FIXED EFFECTS H2

# Print message
print_message("Running fixed-effects GBLUP with reduced H2")

# Initialize fixed-effects results
fe_models <- c()
fe_results <- c()

# Extract S3B marker as factor
geno_df <- as.data.frame(geno)
markers <- as.data.frame(select(geno_df, "S3B_844887153"))
markers$S3B_844887153 <- as.factor(markers$S3B_844887153)

# Loop through CUT heritability thresholds
for (h in cut_h2) {
  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 %>%
    filter(
      Trait == "CUT",
      H2 >= h
    )

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Loop through iterations
  for (w in n_perms) {
    # Filter CUT observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "CUT", ] %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Exclude 2025 forward-validation year
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in dataset
    grm_blues <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_blues), ]

    # Match S3B marker calls to dataset IDs
    m <- c()
    for (i in a$ID) {
      for (j in rownames(markers)) {
        if (i %in% j) {
          m <- rbind(m, markers[j, ])
        }
      }
    }

    # Append marker column to dataset
    a <- cbind(a, m)
    a$m <- as.factor(a$m)

    # Sample 80/20 training and testing sets
    train <- sample(
      rownames(grm_blues),
      size = round(length(unique(a[, 1])) * .8, digits = 0)
    )
    test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm", grm, envir = globalenv())
    assign("m", m, envir = globalenv())

    # Fit fixed-effect model to obtain observed test BLUEs
    test_preds_actual <- asreml(
      fixed = y ~ ID,
      random = ~ id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract observed BLUEs for test set
    test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUE = predicted.value)

    # Mask test phenotypes for cross-validation
    a[a$ID %in% test, "y"] <- NA
    assign("a", a, envir = globalenv())

    # Fit fixed-effect GBLUP model on training set
    train_preds_predicted <- asreml(
      fixed = y ~ 1 + m,
      random = ~ vm(ID, grm_blues) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract predicted GEBVs for test set
    train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test_preds_actual$ID) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUP = predicted.value)

    # Combine observed and predicted values for cross-validation
    corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

    # Calculate cross-validation correlation
    cv_corr <- cor(corr[, 2:ncol(corr)])[1, 2]

    # Format 2025 forward-validation data
    f <- fval %>%
      filter(Trait == "CUT") %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )
    colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    f <- f[f$YR == "2025", ]
    f$y <- NA

    # Combine training and forward-validation data
    a <- a[1:6]
    a <- rbind(a, f)

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Match S3B marker calls to combined dataset IDs
    m <- c()
    for (i in a$ID) {
      for (j in rownames(markers)) {
        if (i %in% j) {
          m <- rbind(m, markers[j, ])
        }
      }
    }

    # Append marker column to dataset
    a <- cbind(a, m)

    # Subset GRM to genotypes present in combined dataset
    grm_fv <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_fv), ]

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_fv", grm_fv, envir = globalenv())

    # Fit fixed-effect GBLUP model for forward validation
    forward_prediction <- asreml(
      fixed = y ~ 1 + m,
      random = ~ vm(ID, grm_fv) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract forward-validation GEBVs
    forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

    # Filter multi-environment forward-validation BLUEs for CUT
    b <- me_fv[me_fv$Trait == "CUT", ]

    # Keep forward-validation predictions matching observed IDs
    forward_prediction <- forward_prediction %>%
      filter(ID %in% b$ID) %>%
      select(ID, predicted.value) %>%
      rename(FV_BLUE = predicted.value)

    # Combine observed and predicted forward-validation values
    fv_corr <- full_join(b, forward_prediction, by = c("ID")) %>% drop_na()

    # Calculate forward-validation correlation
    corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)])[1, 2]

    # Store iteration correlations
    model_corrs <- data.frame(
      model = "CUT FE",
      h2_threshold = h,
      iteration = w,
      cv_corr = cv_corr,
      fv_corr = corr_fv
    )

    # Append iteration results
    fe_models <- rbind(fe_models, model_corrs)

    # Print iteration progress
    print_message(paste("CUT FE iteration", w, "for h2 =", h, "complete. cv =", cv_corr, "fv =", corr_fv))

    # Remove temporary objects
    rm(
      a, b, corr, corr_fv, fv_corr, test_preds_actual, train_preds_predicted,
      forward_prediction, grm_blues, i, j
    )
  }

  # Append threshold results
  fe_results <- rbind(fe_results, fe_models)

  # Reset threshold accumulator
  fe_models <- c()
}

# Write results
write.csv(fe_results, "cut_fe_models_h2.csv", row.names = FALSE)

# Print message
print_message("CUT FE complete, moving on to SOLID FE")

# Reset threshold accumulator
fe_models <- c()

# Loop through SOLID heritability thresholds
for (h in solid_h2) {
  # Filter environments by trait and H2 threshold
  h2_envs <- UV_h2 %>%
    filter(
      Trait == "SOLID",
      H2 >= h
    )

  # Subset BLUEs to selected environments
  blues_all_h2 <- blues_all[blues_all$ENV %in% h2_envs$ENV, ]

  # Loop through iterations
  for (w in n_perms) {
    # Filter SOLID observations and split ENV into year and experiment
    a <- blues_all_h2[blues_all_h2$Trait == "SOLID", ] %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )

    # Rename columns
    colnames(a) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")

    # Exclude 2025 forward-validation year
    a <- a[a$YR != "2025", ]

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Subset GRM to genotypes present in dataset
    grm_blues <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_blues), ]

    # Match S3B marker calls to dataset IDs
    m <- c()
    for (i in a$ID) {
      for (j in rownames(markers)) {
        if (i %in% j) {
          m <- rbind(m, markers[j, ])
        }
      }
    }

    # Append marker column to dataset
    a <- cbind(a, m)
    a$m <- as.factor(a$m)

    # Sample 80/20 training and testing sets
    train <- sample(
      rownames(grm_blues),
      size = round(length(unique(a[, 1])) * .8, digits = 0)
    )
    test <- rownames(grm_blues)[!rownames(grm_blues) %in% train]

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm", grm, envir = globalenv())
    assign("m", m, envir = globalenv())

    # Fit fixed-effect model to obtain observed test BLUEs
    test_preds_actual <- asreml(
      fixed = y ~ ID,
      random = ~ id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract observed BLUEs for test set
    test_preds_actual <- predict(test_preds_actual, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUE = predicted.value)

    # Mask test phenotypes for cross-validation
    a[a$ID %in% test, "y"] <- NA
    assign("a", a, envir = globalenv())

    # Fit fixed-effect GBLUP model on training set
    train_preds_predicted <- asreml(
      fixed = y ~ 1 + m,
      random = ~ vm(ID, grm_blues) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract predicted GEBVs for test set
    train_preds_predicted <- predict(train_preds_predicted, classify = "ID", pworkspace = ws)$pvals %>%
      filter(ID %in% test_preds_actual$ID) %>%
      select(ID, predicted.value) %>%
      rename(UV_BLUP = predicted.value)

    # Combine observed and predicted values for cross-validation
    corr <- full_join(test_preds_actual, train_preds_predicted, by = c("ID"))

    # Calculate cross-validation correlation
    cv_corr <- cor(corr[, 2:ncol(corr)], use = "complete.obs")[1, 2]

    # Format 2025 forward-validation data
    f <- fval %>%
      filter(Trait == "SOLID") %>%
      select(
        all_of("ID"),
        all_of("ENV"),
        all_of("BLUE"),
        all_of("SE_recip")
      ) %>%
      separate(
        col = ENV,
        into = c("YR", "LOC"),
        sep = ":",
        remove = FALSE,
        extra = "drop"
      )
    colnames(f) <- c("ID", "ENV", "YR", "EXPT", "y", "SE_recip")
    f <- f[f$YR == "2025", ]
    f$y <- NA

    # Combine training and forward-validation data
    a <- a[1:6]
    a <- rbind(a, f)

    # Format factor and numeric columns
    a[, 1:4] <- lapply(a[, 1:4], as.factor)
    a[, 5:6] <- lapply(a[, 5:6], as.numeric)

    # Match S3B marker calls to combined dataset IDs
    m <- c()
    for (i in a$ID) {
      for (j in rownames(markers)) {
        if (i %in% j) {
          m <- rbind(m, markers[j, ])
        }
      }
    }

    # Append marker column to dataset
    a <- cbind(a, m)

    # Subset GRM to genotypes present in combined dataset
    grm_fv <- grm[
      rownames(grm) %in% unique(a[, 1]),
      colnames(grm) %in% unique(a[, 1])
    ]

    # Filter dataset to genotypes present in GRM
    a <- a[a[, 1] %in% rownames(grm_fv), ]

    # Assign objects to global environment for asreml::predict
    assign("a", a, envir = globalenv())
    assign("grm_fv", grm_fv, envir = globalenv())

    # Fit fixed-effect GBLUP model for forward validation
    forward_prediction <- asreml(
      fixed = y ~ 1 + m,
      random = ~ vm(ID, grm_fv) + id(ENV),
      residual = ~ id(units),
      weights = SE_recip,
      workspace = ws,
      data = a,
      trace = FALSE
    )

    # Extract forward-validation GEBVs
    forward_prediction <- predict(forward_prediction, classify = "ID", pworkspace = ws)$pvals

    # Filter multi-environment forward-validation BLUEs for SOLID
    b <- me_fv[me_fv$Trait == "SOLID", ]

    # Keep forward-validation predictions matching observed IDs
    forward_prediction <- forward_prediction %>%
      filter(ID %in% b$ID) %>%
      select(ID, predicted.value) %>%
      rename(FV_BLUE = predicted.value)

    # Combine observed and predicted forward-validation values
    fv_corr <- full_join(b, forward_prediction, by = c("ID")) %>% drop_na()

    # Calculate forward-validation correlation
    corr_fv <- cor(fv_corr[, 3:ncol(fv_corr)], use = "complete.obs")[1, 2]

    # Store iteration correlations
    model_corrs <- data.frame(
      model = "SOLID FE",
      h2_threshold = h,
      iteration = w,
      cv_corr = cv_corr,
      fv_corr = corr_fv
    )

    # Append iteration results
    fe_models <- rbind(fe_models, model_corrs)

    # Print iteration progress
    print_message(paste("SOLID FE iteration", w, "for h2 =", h, "complete. cv =", cv_corr, "fv =", corr_fv))

    # Remove temporary objects
    rm(
      a, b, corr, corr_fv, fv_corr, test_preds_actual, train_preds_predicted,
      forward_prediction, grm_blues, i, j
    )
  }

  # Append threshold results
  fe_results <- rbind(fe_results, fe_models)

  # Reset threshold accumulator
  fe_models <- c()
}

# Write results
write.csv(fe_results, "solid fe_models_h2 4_1.csv", row.names = FALSE)

# Print message
print_message("Fixed-effects GBLUP with reduced H2 complete")


# Combine all reduced H2 results
all_results <- rbind(cut_uni_h2_results, uni_h2_results)
all_results <- rbind(all_results, fe_results)

# Write combined H2 results
write.csv(all_results, "GBLUP H2 Results.csv", row.names = FALSE)

# Print message
print_message("All reduced H2 models complete")

# Clear workspace
rm(list = ls())

library(dplyr)
library(tidyverse)
library(readxl)
library(gaston)
library(skimr)
library(caret)
library(ranger)
library(foreach)
library(doParallel)
library(parallel)
library(randomForest)

set.seed(24)

print("hello!")

ml_results <- c()
t = "SOLID"



#train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
#test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)


#adding genomic data to phenomic data
all_data <- left_join(all_data, geno, by = "ID")
dim(all_data)

all_data <- separate(all_data, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
train_data <- all_data %>%
  filter(YR != "2025")
test_data <- all_data %>%
  filter(YR == "2025")
train_data <- train_data[,-2]
test_data <- test_data[,-2]

train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)

train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)

train_wts <- train_data[,4]
train_wts <- 1/train_wts

length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs

train_markers <- grep("^S", colnames(train_data), value = TRUE)
test_markers <- grep("^S", colnames(test_data), value = TRUE)

train_data <- train_data %>%
  select(ENV, ID, BLUE, all_of(train_markers)) %>%
  drop_na()
test_data <- test_data %>%
  select(ENV, ID, BLUE, all_of(test_markers)) %>%
  drop_na()


train_x <- train_data %>% select(-ID, -BLUE, -SE)
train_y <- train_data$BLUE
test_x <- test_data %>% select(-ID, -BLUE, -SE)
test_y <- as.data.frame(test_data[,1:3])

id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make

# caret RFE uses rfeControl()
ctrl_rfe <- rfeControl(
  functions = rfFuncs,      # Random Forest variable importance + subset selection
  method    = "cv",
  index     = id_folds,
  verbose   = TRUE,
  returnResamp = "final"
)

# Choose candidate subset sizes (adjust to your marker count)
p <- ncol(train_x)
sizes <- unique(pmax(5, round(c(10, 25, 50, 100, 250, 500, 1000, 2000, 0.05*p, 0.1*p, 0.25*p))))
sizes <- sizes[sizes <= p]
sizes <- sort(unique(c(5, sizes, p)))

rfe_fit <- rfe(
  x = train_x,
  y = train_y,
  sizes = sizes,
  rfeControl = ctrl_rfe,
  method = "ranger",
  tuneGrid = data.frame(
    mtry = floor((0.1*p)), #i changed this
    splitrule = "variance",
    min.node.size = 5
  ),
  num.trees = 500
)

selected_vars <- predictors(rfe_fit)
length(selected_vars)

saveRDS(selected_vars, "rfe_selected_markers_SOLID2.rds")

#getting best hyperparameters
train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))

# Recompute p after selection
p2 <- ncol(train_x_rfe)

rf_mtry2 <- unique(pmax(1, round(c(sqrt(p2), 0.1*p2, 0.25*p2, 0.5*p2, p2))))
tune_grid2 <- expand.grid(
  mtry = rf_mtry2,
  splitrule = "variance",
  min.node.size = c(1, 5, 10)
)

id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make

train_control <- trainControl(
  method = "cv",
  index = id_folds,
  savePredictions = "final"
)

n_trees <- c(200, 400, 600, 800, 1000, 1500, 2000)

rf_models_rfe <- lapply(n_trees, function(nt) {
  train(
    x = train_x_rfe,
    y = train_y,
    weights = train_wts,          # weights applied here
    method = "ranger",
    trControl = train_control,
    tuneGrid = tune_grid2,
    num.trees = nt,
    importance = "permutation"
  )
})


names(rf_models_rfe) <- paste0("trees_", n_trees)
head(rf_models_rfe)

best_table <- do.call(rbind, lapply(seq_along(rf_models_rfe), function(i) {
  mod <- rf_models_rfe[[i]]
  bt  <- mod$bestTune
  row <- mod$results[
    mod$results$mtry == bt$mtry &
      mod$results$min.node.size == bt$min.node.size &
      mod$results$splitrule == bt$splitrule, ]
  data.frame(
    num.trees = n_trees[i],
    mtry = bt$mtry,
    min.node.size = bt$min.node.size,
    RMSE = row$RMSE,
    Rsq  = row$Rsquared)}))

best_table <- best_table[order(best_table$RMSE), ]
best_table

# Extract the best parameter combination
best_params <- best_table[1, ]

# Identify the corresponding model
best_model <- rf_models_rfe[[
  paste0("trees_", best_params$num.trees)
]]

# Confirm the tuning parameters
best_model$bestTune

# Final parameter table
best_params <- data.frame(
  num_trees = best_params$num.trees,
  mtry = best_model$bestTune$mtry,
  min_node_size = best_model$bestTune$min.node.size
)

best_params

saveRDS(best_params, "best_rf_parameters_SOLID2.rds")

rm(list = ls())

#same thing but for CUT CHNAGE THIS TO MATCH NEW SOLID---- 
print("hello!")

ml_results <- c()
t = "CUT"



#train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
#test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)


#adding genomic data to phenomic data
all_data <- left_join(all_data, geno, by = "ID")
dim(all_data)

all_data <- separate(all_data, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
train_data <- all_data %>%
  filter(YR != "2025")
test_data <- all_data %>%
  filter(YR == "2025")
train_data <- train_data[,-2]
test_data <- test_data[,-2]

train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)

train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)

train_wts <- train_data[,4]
train_wts <- 1/train_wts

length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs

train_markers <- grep("^S", colnames(train_data), value = TRUE)
test_markers <- grep("^S", colnames(test_data), value = TRUE)

train_data <- train_data %>%
  select(ENV, ID, BLUE, all_of(train_markers)) %>%
  drop_na()
test_data <- test_data %>%
  select(ENV, ID, BLUE, all_of(test_markers)) %>%
  drop_na()


train_x <- train_data %>% select(-ID, -BLUE, -SE)
train_y <- train_data$BLUE
test_x <- test_data %>% select(-ID, -BLUE, -SE)
test_y <- as.data.frame(test_data[,1:3])

id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make

# caret RFE uses rfeControl()
ctrl_rfe <- rfeControl(
  functions = rfFuncs,      # Random Forest variable importance + subset selection
  method    = "cv",
  index     = id_folds,
  verbose   = TRUE,
  returnResamp = "final"
)

# Choose candidate subset sizes (adjust to your marker count)
p <- ncol(train_x)
sizes <- unique(pmax(5, round(c(10, 25, 50, 100, 250, 500, 1000, 2000, 0.05*p, 0.1*p, 0.25*p))))
sizes <- sizes[sizes <= p]
sizes <- sort(unique(c(5, sizes, p)))

rfe_fit <- rfe(
  x = train_x,
  y = train_y,
  sizes = sizes,
  rfeControl = ctrl_rfe,
  method = "ranger",
  tuneGrid = data.frame(
    mtry = floor((0.1*p)), #i changed this
    splitrule = "variance",
    min.node.size = 5
  ),
  num.trees = 500
)

selected_vars <- predictors(rfe_fit)
length(selected_vars)

saveRDS(selected_vars, "rfe_selected_markers_CUT2.rds")

#getting best hyperparameters
train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))

# Recompute p after selection
p2 <- ncol(train_x_rfe)

rf_mtry2 <- unique(pmax(1, round(c(sqrt(p2), 0.1*p2, 0.25*p2, 0.5*p2, p2))))
tune_grid2 <- expand.grid(
  mtry = rf_mtry2,
  splitrule = "variance",
  min.node.size = c(1, 5, 10)
)

id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make

train_control <- trainControl(
  method = "cv",
  index = id_folds,
  savePredictions = "final"
)

n_trees <- c(200, 400, 600, 800, 1000, 1500, 2000)

rf_models_rfe <- lapply(n_trees, function(nt) {
  train(
    x = train_x_rfe,
    y = train_y,
    weights = train_wts,          # weights applied here
    method = "ranger",
    trControl = train_control,
    tuneGrid = tune_grid2,
    num.trees = nt,
    importance = "permutation"
  )
})


names(rf_models_rfe) <- paste0("trees_", n_trees)
head(rf_models_rfe)

best_table <- do.call(rbind, lapply(seq_along(rf_models_rfe), function(i) {
  mod <- rf_models_rfe[[i]]
  bt  <- mod$bestTune
  row <- mod$results[
    mod$results$mtry == bt$mtry &
      mod$results$min.node.size == bt$min.node.size &
      mod$results$splitrule == bt$splitrule, ]
  data.frame(
    num.trees = n_trees[i],
    mtry = bt$mtry,
    min.node.size = bt$min.node.size,
    RMSE = row$RMSE,
    Rsq  = row$Rsquared)}))

best_table <- best_table[order(best_table$RMSE), ]
best_table

# Extract the best parameter combination
best_params <- best_table[1, ]

# Identify the corresponding model
best_model <- rf_models_rfe[[
  paste0("trees_", best_params$num.trees)
]]

# Confirm the tuning parameters
best_model$bestTune

# Final parameter table
best_params <- data.frame(
  num_trees = best_params$num.trees,
  mtry = best_model$bestTune$mtry,
  min_node_size = best_model$bestTune$min.node.size
)

best_params

saveRDS(best_params, "best_rf_parameters_CUT2.rds")

rm(list = ls())

#Running SOLID random forest----------------------------------------------------

ml_results <- c()
t = "SOLID"



#train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
#test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)


#adding genomic data to phenomic data
all_data <- left_join(all_data, geno, by = "ID")
dim(all_data)

all_data <- separate(all_data, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
train_data <- all_data %>%
  filter(YR != "2025")
test_data <- all_data %>%
  filter(YR == "2025")
train_data <- train_data[,-2]
test_data <- test_data[,-2]

train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)

train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)

train_wts <- train_data[,4]
train_wts <- 1/train_wts

length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs

train_markers <- grep("^S", colnames(train_data), value = TRUE)
test_markers <- grep("^S", colnames(test_data), value = TRUE)

train_data <- train_data %>%
  select(ENV, ID, BLUE, all_of(train_markers)) %>%
  drop_na()
test_data <- test_data %>%
  select(ENV, ID, BLUE, all_of(test_markers)) %>%
  drop_na()

train_x <- train_data %>% select(-ID, -BLUE, -SE)
train_y <- train_data$BLUE
test_x <- test_data %>% select(-ID, -BLUE, -SE)
test_y <- as.data.frame(test_data[,1:3])

selected_vars <- readRDS("rfe_selected_markers_SOLID2.rds")

best_params <- readRDS("best_rf_parameters_SOLID2.rds")
best_trees <- best_params[[1]]
best_mtry <- best_params[[2]]
best_node <- best_params[[3]]

nclust <- 7
cl<-makeCluster(nclust)
registerDoParallel(cl)

print("Starting 100 perms now.")

rf_results <- foreach(j = 1:100, .combine = rbind, .packages = c('caret', 'tidyverse', 'dplyr')) %dopar%  {
  
  id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make
  
  train_control <- trainControl(method = "cv",
                                index = id_folds, #making folds based on ID
                                savePredictions = "final")
  
  train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
  test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))
  
  rf_mod <- train(x = train_x_rfe,
                  y = train_y,
                  weights = train_wts,
                  method = "ranger",
                  trControl = train_control,
                  tuneGrid = expand.grid(mtry = best_mtry,
                                         splitrule = "variance",
                                         min.node.size = best_node),
                  num.trees = best_trees)
  
  rf_preds <- rf_mod$pred
  blue_preds <- tapply(rf_preds$pred, rf_preds$rowIndex, mean)
  
  cv_preds <- data.frame(rowIndex = as.integer(names(blue_preds)),
                         ID = train_data$ID[as.integer(names(blue_preds))],
                         ENV = train_data$ENV[as.integer(names(blue_preds))],
                         BLUE_obs = train_data$BLUE[as.integer(names(blue_preds))],
                         BLUE_pred = as.numeric(blue_preds))
  
  all(cv_preds$BLUE_obs == train_data$BLUE[cv_preds$rowIndex])
  
  #put 2025 ME blues here and correlate those
  pred_by_id_cv <- aggregate(BLUE_pred ~ ID,
                             data = cv_preds,
                             FUN = mean)
  
  
  head(pred_by_id_cv)
  pred_by_id_cv <- left_join(pred_by_id_cv, train_me_data, by = "ID")
  head(pred_by_id_cv)
  cv_corr <- cor(pred_by_id_cv$BLUE_pred, pred_by_id_cv[3])
  
  test_data$BLUE_pred <- predict(rf_mod, newdata = test_x_rfe)
  
  test_preds <- test_data[, c("ID", "ENV", "BLUE_pred")]
  test_preds <- left_join(test_preds, test_y, by = c("ID", "ENV"))
  head(test_preds)
  
  cor(test_preds$BLUE_pred, test_preds$BLUE)
  
  pred_by_id <- aggregate(BLUE_pred ~ ID,
                          data = test_preds,
                          FUN = mean)
  head(pred_by_id)
  pred_by_id <- left_join(pred_by_id, test_me_data, by = "ID")
  head(pred_by_id)
  fv_corr <- cor(pred_by_id$BLUE_pred, pred_by_id[3])
  
  mod_name = "RF"
  results <- cbind(t, mod_name, j, best_mtry, best_trees,  cv_corr, fv_corr)
  colnames(results) <- c("trait", "model", "perm", "mtry", "n_tree", "cv_corr", "fv_corr")
  
  return(results)
  
  rm(best_model, best_table, cv_preds, pred_by_id, pred_by_id_cv,
     rf_preds, test_preds, best_idx, blue_preds, cv_corr, fv_corr,
     n_trees)
}

registerDoSEQ()



write.csv(rf_results, "SOLID RF results2.csv", row.names = FALSE)

rm(list = ls())

#CUT rf model----


ml_results <- c()
t = "CUT"



#train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
#test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)


#adding genomic data to phenomic data
all_data <- left_join(all_data, geno, by = "ID")
dim(all_data)

all_data <- separate(all_data, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
train_data <- all_data %>%
  filter(YR != "2025")
test_data <- all_data %>%
  filter(YR == "2025")
train_data <- train_data[,-2]
test_data <- test_data[,-2]

train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)

train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)

train_wts <- train_data[,4]
train_wts <- 1/train_wts

length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs

train_markers <- grep("^S", colnames(train_data), value = TRUE)
test_markers <- grep("^S", colnames(test_data), value = TRUE)

train_data <- train_data %>%
  select(ENV, ID, BLUE, all_of(train_markers)) %>%
  drop_na()
test_data <- test_data %>%
  select(ENV, ID, BLUE, all_of(test_markers)) %>%
  drop_na()

train_x <- train_data %>% select(-ID, -BLUE, -SE)
train_y <- train_data$BLUE
test_x <- test_data %>% select(-ID, -BLUE, -SE)
test_y <- as.data.frame(test_data[,1:3])

selected_vars <- readRDS("rfe_selected_markers_CUT2.rds")

best_params <- readRDS("best_rf_parameters_CUT2.rds")
best_trees <- best_params[[1]]
best_mtry <- best_params[[2]]
best_node <- best_params[[3]]

nclust <- 7
cl<-makeCluster(nclust)
registerDoParallel(cl)

print("Starting 100 perms now.")

rf_results <- foreach(j = 1:100, .combine = rbind, .packages = c('caret', 'tidyverse', 'dplyr')) %dopar%  {
  
  id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make
  
  train_control <- trainControl(method = "cv",
                                index = id_folds, #making folds based on ID
                                savePredictions = "final")
  
  train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
  test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))
  
  rf_mod <- train(x = train_x_rfe,
                  y = train_y,
                  weights = train_wts,
                  method = "ranger",
                  trControl = train_control,
                  tuneGrid = expand.grid(mtry = best_mtry,
                                         splitrule = "variance",
                                         min.node.size = best_node),
                  num.trees = best_trees)
  
  rf_preds <- rf_mod$pred
  blue_preds <- tapply(rf_preds$pred, rf_preds$rowIndex, mean)
  
  cv_preds <- data.frame(rowIndex = as.integer(names(blue_preds)),
                         ID = train_data$ID[as.integer(names(blue_preds))],
                         ENV = train_data$ENV[as.integer(names(blue_preds))],
                         BLUE_obs = train_data$BLUE[as.integer(names(blue_preds))],
                         BLUE_pred = as.numeric(blue_preds))
  
  all(cv_preds$BLUE_obs == train_data$BLUE[cv_preds$rowIndex])
  
  #put 2025 ME blues here and correlate those
  pred_by_id_cv <- aggregate(BLUE_pred ~ ID,
                             data = cv_preds,
                             FUN = mean)
  
  
  head(pred_by_id_cv)
  pred_by_id_cv <- left_join(pred_by_id_cv, train_me_data, by = "ID")
  head(pred_by_id_cv)
  cv_corr <- cor(pred_by_id_cv$BLUE_pred, pred_by_id_cv[3])
  
  test_data$BLUE_pred <- predict(rf_mod, newdata = test_x_rfe)
  
  test_preds <- test_data[, c("ID", "ENV", "BLUE_pred")]
  test_preds <- left_join(test_preds, test_y, by = c("ID", "ENV"))
  head(test_preds)
  
  cor(test_preds$BLUE_pred, test_preds$BLUE)
  
  pred_by_id <- aggregate(BLUE_pred ~ ID,
                          data = test_preds,
                          FUN = mean)
  head(pred_by_id)
  pred_by_id <- left_join(pred_by_id, test_me_data, by = "ID")
  head(pred_by_id)
  fv_corr <- cor(pred_by_id$BLUE_pred, pred_by_id[3])
  
  mod_name = "RF"
  results <- cbind(t, mod_name, j, best_mtry, best_trees,  cv_corr, fv_corr)
  colnames(results) <- c("trait", "model", "perm", "mtry", "n_tree", "cv_corr", "fv_corr")
  
  return(results)
  
  rm(best_model, best_table, cv_preds, pred_by_id, pred_by_id_cv,
     rf_preds, test_preds, best_idx, blue_preds, cv_corr, fv_corr,
     n_trees)
}

registerDoSEQ()



write.csv(rf_results, "CUT RF results2.csv", row.names = FALSE)

rm(list = ls())

# Reduced h2 code for SOLID----
t = "SOLID"

train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)

solid_h2 <- readRDS("solid_h2.rds")
UV_h2 <- read.csv("Within ENV H2.csv", header = TRUE, as.is = FALSE)

nclust<-detectCores()-1
#nclust <- 20
cl<-makeCluster(nclust)
registerDoParallel(cl)

rf_h2_results <- c()

for (h in solid_h2){
  
  h2_envs <- UV_h2 %>%
    filter(Trait == "SOLID",
           H2 >= h)
  
  all_data_h2 <- all_data[all_data$ENV %in% h2_envs$ENV,]
  
  
  #adding genomic data to phenomic data
  all_data2 <- left_join(all_data, geno, by = "ID")
  all_data_h2 <- left_join(all_data_h2, geno, by = "ID")
  dim(all_data)
  
  all_data2 <- separate(all_data2, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
  all_data_h2 <- separate(all_data_h2, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
  train_data <- all_data_h2 %>%
    filter(YR != "2025")
  test_data <- all_data2 %>%
    filter(YR == "2025")
  train_data <- train_data[,-2]
  test_data <- test_data[,-2]
  
  train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
  test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)
  
  train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
  train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
  test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
  test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)
  
  train_wts <- train_data[,4]
  train_wts <- 1/train_wts
  
  length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs
  
  train_markers <- grep("^S", colnames(train_data), value = TRUE)
  test_markers <- grep("^S", colnames(test_data), value = TRUE)
  
  train_data <- train_data %>%
    select(ENV, ID, BLUE, all_of(train_markers)) %>%
    drop_na()
  test_data <- test_data %>%
    select(ENV, ID, BLUE, all_of(test_markers)) %>%
    drop_na()

  train_x <- train_data %>% select(-ID, -BLUE, -SE)
  train_y <- train_data$BLUE
  test_x <- test_data %>% select(-ID, -BLUE, -SE)
  test_y <- as.data.frame(test_data[,1:3])
  
  selected_vars <- readRDS("rfe_selected_markers_SOLID2.rds")
  
  best_params <- readRDS("best_rf_parameters_SOLID2.rds")
  best_trees <- best_params[[1]]
  best_mtry <- best_params[[2]]
  best_node <- best_params[[3]]
  
  rf_results <- foreach(j = 1:100, .combine = rbind, .packages = c('caret', 'tidyverse', 'dplyr')) %dopar%  {
    
    id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make
    
    train_control <- trainControl(method = "cv",
                                  index = id_folds, #making folds based on ID
                                  savePredictions = "final")
    
    train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
    test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))
    
    rf_mod <- train(x = train_x_rfe,
                    y = train_y,
                    weights = train_wts,
                    method = "ranger",
                    trControl = train_control,
                    tuneGrid = expand.grid(mtry = best_mtry,
                                           splitrule = "variance",
                                           min.node.size = best_node),
                    num.trees = best_trees)
    
    rf_preds <- rf_mod$pred
    blue_preds <- tapply(rf_preds$pred, rf_preds$rowIndex, mean)
    
    cv_preds <- data.frame(rowIndex = as.integer(names(blue_preds)),
                           ID = train_data$ID[as.integer(names(blue_preds))],
                           ENV = train_data$ENV[as.integer(names(blue_preds))],
                           BLUE_obs = train_data$BLUE[as.integer(names(blue_preds))],
                           BLUE_pred = as.numeric(blue_preds))
    
    all(cv_preds$BLUE_obs == train_data$BLUE[cv_preds$rowIndex])
    
    #put 2025 ME blues here and correlate those
    pred_by_id_cv <- aggregate(BLUE_pred ~ ID,
                               data = cv_preds,
                               FUN = mean)
    
    
    head(pred_by_id_cv)
    pred_by_id_cv <- left_join(pred_by_id_cv, train_me_data, by = "ID")
    head(pred_by_id_cv)
    cv_corr <- cor(pred_by_id_cv$BLUE_pred, pred_by_id_cv[3])
    
    test_data$BLUE_pred <- predict(rf_mod, newdata = test_x_rfe)
    
    test_preds <- test_data[, c("ID", "ENV", "BLUE_pred")]
    test_preds <- left_join(test_preds, test_y, by = c("ID", "ENV"))
    head(test_preds)
    
    cor(test_preds$BLUE_pred, test_preds$BLUE)
    
    pred_by_id <- aggregate(BLUE_pred ~ ID,
                            data = test_preds,
                            FUN = mean)
    head(pred_by_id)
    pred_by_id <- left_join(pred_by_id, test_me_data, by = "ID")
    head(pred_by_id)
    fv_corr <- cor(pred_by_id$BLUE_pred, pred_by_id[3])
    
    results <- as.data.frame(cbind(t, rf_mod$method, h,  j, best_mtry, best_trees,  cv_corr, fv_corr))
    colnames(results) <- c("trait", "model", "h2_threshold", "perm", "mtry", "n_tree", "cv_corr", "fv_corr")
    
    return(results)
    
    rm(cv_preds, pred_by_id, pred_by_id_cv,
       rf_preds, test_preds, blue_preds, cv_corr, fv_corr)
  }
  
  registerDoSEQ()
  
  rf_h2_results <- rbind(rf_h2_results, rf_results)
  
  print(paste("Finished with RF SOLID for h = ", h))
  
}

dim(rf_h2_results)

write.csv(rf_h2_results, "RF h2 results SOLID2.csv")

rm(list = ls())

#Run cutting h2 model here!----

# Reduced h2 code for CUT----
t = "CUT"

train_data <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
test_data <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)
train_me_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
test_me_data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
train_data <- train_data[train_data$Trait == t,]
test_data <- test_data[test_data$Trait == t,]
train_me_data <- select(train_me_data, c("ID", t))
test_me_data <- select(test_me_data, c("ID", t))
test_me_data <- drop_na(test_me_data)
train_data <- train_data[,2:5]
test_data <- test_data[,c(1,3:5)]
all_data <- rbind(train_data, test_data)

dim(all_data)

#briefly combining all data to make the correct geno file
#all_data <- rbind(train_data, test_data)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
geno <- as.data.frame(geno[(rownames(geno) %in% all_data$ID),])
geno$ID <- rownames(geno)

cut_h2 <- readRDS("cut_h2.rds")
UV_h2 <- read.csv("Within ENV H2.csv", header = TRUE, as.is = FALSE)

nclust<-detectCores()-1
#nclust <- 20
cl<-makeCluster(nclust)
registerDoParallel(cl)

rf_h2_results <- c()

for (h in cut_h2){
  
  h2_envs <- UV_h2 %>%
    filter(Trait == "CUT",
           H2 >= h)
  
  all_data_h2 <- all_data[all_data$ENV %in% h2_envs$ENV,]
  
  
  #adding genomic data to phenomic data
  all_data2 <- left_join(all_data, geno, by = "ID")
  all_data_h2 <- left_join(all_data_h2, geno, by = "ID")
  dim(all_data)
  
  all_data2 <- separate(all_data2, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
  all_data_h2 <- separate(all_data_h2, col = ENV, into = c("YR"), sep = ":", remove = FALSE)
  train_data <- all_data_h2 %>%
    filter(YR != "2025")
  test_data <- all_data2 %>%
    filter(YR == "2025")
  train_data <- train_data[,-2]
  test_data <- test_data[,-2]
  
  train_data$ENV <- sub("^[0-9]{4}:", "", train_data$ENV)
  test_data$ENV <- sub("^[0-9]{4}:", "", test_data$ENV)
  
  train_data[,1:2]<-lapply(train_data[,1:2], as.factor)
  train_data[,3:ncol(train_data)]<-lapply(train_data[,3:ncol(train_data)], as.numeric)
  test_data[,1:2]<-lapply(test_data[,1:2], as.factor)
  test_data[,3:ncol(test_data)]<-lapply(test_data[,3:ncol(test_data)], as.numeric)
  
  train_wts <- train_data[,4]
  train_wts <- 1/train_wts
  
  length(intersect(train_data$ID, test_data$ID)) #make sure there isn't overlap of IDs
  
  train_markers <- grep("^S", colnames(train_data), value = TRUE)
  test_markers <- grep("^S", colnames(test_data), value = TRUE)
  
  train_data <- train_data %>%
    select(ENV, ID, BLUE, all_of(train_markers)) %>%
    drop_na()
  test_data <- test_data %>%
    select(ENV, ID, BLUE, all_of(test_markers)) %>%
    drop_na()
  
  train_x <- train_data %>% select(-ID, -BLUE, -SE)
  train_y <- train_data$BLUE
  test_x <- test_data %>% select(-ID, -BLUE, -SE)
  test_y <- as.data.frame(test_data[,1:3])
  
  selected_vars <- readRDS("rfe_selected_markers_CUT2.rds")
  
  best_params <- readRDS("best_rf_parameters_CUT2.rds")
  best_trees <- best_params[[1]]
  best_mtry <- best_params[[2]]
  best_node <- best_params[[3]]
  
  rf_results <- foreach(j = 1:100, .combine = rbind, .packages = c('caret', 'tidyverse', 'dplyr')) %dopar%  {
    
    id_folds <- groupKFold(train_data$ID, k = 5) #n folds to make
    
    train_control <- trainControl(method = "cv",
                                  index = id_folds, #making folds based on ID
                                  savePredictions = "final")
    
    train_x_rfe <- train_x %>% dplyr::select(all_of(selected_vars))
    test_x_rfe  <- test_x  %>% dplyr::select(all_of(selected_vars))
    
    rf_mod <- train(x = train_x_rfe,
                    y = train_y,
                    weights = train_wts,
                    method = "ranger",
                    trControl = train_control,
                    tuneGrid = expand.grid(mtry = best_mtry,
                                           splitrule = "variance",
                                           min.node.size = best_node),
                    num.trees = best_trees)
    
    rf_preds <- rf_mod$pred
    blue_preds <- tapply(rf_preds$pred, rf_preds$rowIndex, mean)
    
    cv_preds <- data.frame(rowIndex = as.integer(names(blue_preds)),
                           ID = train_data$ID[as.integer(names(blue_preds))],
                           ENV = train_data$ENV[as.integer(names(blue_preds))],
                           BLUE_obs = train_data$BLUE[as.integer(names(blue_preds))],
                           BLUE_pred = as.numeric(blue_preds))
    
    all(cv_preds$BLUE_obs == train_data$BLUE[cv_preds$rowIndex])
    
    #put 2025 ME blues here and correlate those
    pred_by_id_cv <- aggregate(BLUE_pred ~ ID,
                               data = cv_preds,
                               FUN = mean)
    
    
    head(pred_by_id_cv)
    pred_by_id_cv <- left_join(pred_by_id_cv, train_me_data, by = "ID")
    head(pred_by_id_cv)
    cv_corr <- cor(pred_by_id_cv$BLUE_pred, pred_by_id_cv[3])
    
    test_data$BLUE_pred <- predict(rf_mod, newdata = test_x_rfe)
    
    test_preds <- test_data[, c("ID", "ENV", "BLUE_pred")]
    test_preds <- left_join(test_preds, test_y, by = c("ID", "ENV"))
    head(test_preds)
    
    #cor(test_preds$BLUE_pred, test_preds$BLUE) look at this
    
    pred_by_id <- aggregate(BLUE_pred ~ ID,
                            data = test_preds,
                            FUN = mean)
    head(pred_by_id)
    pred_by_id <- left_join(pred_by_id, test_me_data, by = "ID")
    head(pred_by_id)
    fv_corr <- cor(pred_by_id$BLUE_pred, pred_by_id[3])
    
    results <- as.data.frame(cbind(t, rf_mod$method, h,  j, best_mtry, best_trees,  cv_corr, fv_corr))
    colnames(results) <- c("trait", "model", "h2_threshold", "perm", "mtry", "n_tree", "cv_corr", "fv_corr")
    
    return(results)
    
    rm(cv_preds, pred_by_id, pred_by_id_cv,
       rf_preds, test_preds, blue_preds, cv_corr, fv_corr)
  }
  
  registerDoSEQ()
  
  rf_h2_results <- rbind(rf_h2_results, rf_results)
  
  print(paste("Finished with RF CUT for h = ", h))
  
}

dim(rf_h2_results)

write.csv(rf_h2_results, "RF h2 results CUT2.csv")

rm(list = ls())

#Improving Selection Accuracy for WSS Resistance
#Author: Mik Hammers
#Date: 12/19/2025
#Description: Partitioning data, calculating single and multienvironment BLUEs, 
#and performing GWAS and GP models for wheat stem sawfly data in the CSU
#wheat breeding program from 2014-2025
################################################################################

#loading required packages----

library(dplyr)
library(tidyverse)
library(readxl)
library(gaston)
library(ggplot2)
library(asreml)
library(rrBLUP)
library(asremlPlus)
library(foreach)
library(parallel)
library(doParallel)
library(qqman)
library(RColorBrewer)
library(vtable)
library(Hmisc)
library(psych)
library(BGLR)
library(caret)
library(skimr)

#install.packages("asremlPlus", "foreach", "parallel", "doParallel", "qqman", "RColorBrewer",
#                 "vtable", "Hmisc", "psych")

#setting directory
#setwd('/Users/mikhammers/Library/CloudStorage/OneDrive-Colostate/Dissertation/Chapter2/Analysis/')

#Loading in phenotypic and genotypic data
pheno <- read.csv("Data up to 2025 metric.csv", header = TRUE, as.is = TRUE)
head(pheno)
dim(pheno)
geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)

#making sure the ID column matches the FullSampleName column
pheno <- pheno %>% mutate(ID = gsub("-", ".", ID), # replace - with .
                          ID = gsub("/", ".", ID), # replace / with .
                          ID = gsub("\\(", ".", ID), # replace ( with .
                          ID = gsub("\\)", ".", ID), # replace ) with .
                          ID = gsub("'", ".", ID), # replace ' with .
                          ID = gsub(" ", "", ID),  # collapse spaces
                          ID = gsub("\\^", ".", ID),  # replace ^ with .
                          ID = gsub("\\~", ".", ID)) # replace ~ with .

head(pheno)

#removing IDs in phenotype file not present in genotype file
dim(geno)
dim(pheno)
pheno <- pheno[(pheno$ID %in% rownames(geno)),]
dim(pheno)
length(unique(pheno$ID)) #unique IDs remaining

################################################################################
#Reformatting dataset----
################################################################################

head(pheno)
#keeping relevant columns
pheno <- pheno[,c(1,2,3,4,6,7,8,9,11,12,13,14,15,16,18)]
head(pheno)
names(pheno)[names(pheno) == 'WSSsolidnessaverage1'] <- 'SOLID'
names(pheno)[names(pheno) == 'WSScutting1'] <- 'CUT'
head(pheno)

#creating an environment column based on year, experiment, and nursery name
#ENV <- c(paste(pheno$YR, pheno$EXPT, pheno$NURNAME, sep = ":"))
ENV <- c(paste(pheno$YR, pheno$EXPT, sep = ":"))
pheno<- cbind(pheno, ENV)
dim(pheno)
#view(pheno)
pheno <- pheno[, c(16,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15)] #rearraging the columns inefficently 
head(pheno)

#replacing 0's with NA in all columns
pheno$GY[pheno$GY == 0] <- NA
pheno$TW[pheno$TW == 0] <- NA
pheno$HD[pheno$HD == 0] <- NA
pheno$HT[pheno$HT == 0] <- NA
pheno$LD[pheno$LD == 0] <- NA
pheno$CUT[pheno$CUT == 0] <- NA
pheno$SOLID[pheno$SOLID == 0] <- NA

#pheno <- pheno[pheno$ENV != "2023:Alliance", ]#removing because data was not usable by models
pheno <- pheno[pheno$ENV != "2017:Fort Collins", ]#removing because data was not usable by models
pheno <- pheno[pheno$ENV != "2023:Alliance", ]
pheno <- pheno[pheno$NURNAME != "Avery 1397 DH", ]
pheno <- pheno[pheno$NURNAME != "Denali Hatcher DH", ]
dim(pheno)

#partitioning out phenotypic data by individual years
yrs <- unique(pheno$YR)
yrs <- as.data.frame(yrs)
#View(yrs) #14,16,17,18,19,20,21,22,23,24

y14 <- pheno[pheno$YR == "2014",]
y16 <- pheno[pheno$YR == "2016",]
y17 <- pheno[pheno$YR == "2017",]
y18 <- pheno[pheno$YR == "2018",]
y19 <- pheno[pheno$YR == "2019",]
y20 <- pheno[pheno$YR == "2020",]
y21 <- pheno[pheno$YR == "2021",]
y22 <- pheno[pheno$YR == "2022",]
y23 <- pheno[pheno$YR == "2023",]
y24 <- pheno[pheno$YR == "2024",]
y25 <- pheno[pheno$YR == "2025",]

#dividing years by 2024 and all years prior for GWAS and GS partitioning
forward_years <- rbind(y25)
gp_years <- rbind(y14, y16, y17, y18, y19, y20, y21, y22, y23, y24)

forward_ids <- forward_years$ID
gp_ids <- gp_years$ID

#making sure the numbers add up to the phenotype file
dim(pheno)
(dim(gp_years)[1]) +  (dim(forward_years)[1])

gp <- c()
fwd <- c()

#pulling all 2024 IDs from the pheno file
gp <- gp_years[(gp_years$ID %in% pheno$ID),]
dim(gp)
length(unique(gp$ID)) #seeing number of lines for GP model
head(gp)
unique(gp$YR) #checking years

#pulling all 2025 IDs from the pheno file for forward validation
fwd <- forward_years[(forward_years$ID %in% pheno$ID),]
dim(fwd)
length(unique(fwd$ID)) #seeing number of lines for GP model
head(fwd)
unique(fwd$YR) #checking years

gp <- gp[!(gp$ID %in% fwd$ID),] #masking forward val lines from gs
gp <- gp[gp$NURNAME != "RGON",]
gp <- gp[gp$NURNAME != "UVPT",]
dim(gp)
length(unique(gp$ID)) #seeing number of lines for GWAS model


dim(gp)
dim(fwd)
length(unique(gp$ID))
length(unique(fwd$ID))

head(pheno)
traits <- colnames(pheno)[10:16]
traits <- colnames(p)[4:6]

for (i in 10:16){
  j <- names(fwd)[i]
  k <- fwd %>%
    select(all_of(j)) %>%
    drop_na()
  n <- cbind(j,nrow(k))
  print(n)
}

# pheno1 <- pheno %>%
#   select(ENV, YR, EXPT, NURNAME, PLOT, ENTRY, ID, ROW, COLUMN, CUT)
# pheno2 <- pheno %>%
#   select(ENV, PLOT, ID, SOLID)
# 
# pheno <- left_join(pheno1, pheno2, by = c("ENV", "ID", "PLOT"))

#making sure IDs in both sets are unique
intersect(fwd$ID, gp$ID)

# summary_table <- all %>%
#   group_by(YR) %>%
#   summarise(
#     Total_Environments = n_distinct(ENV),
#     Cutting_Observations = sum(!is.na(CUT)),
#     Solidity_Observations = sum(!is.na(SOLID)),
#     .groups = "drop"
#   ) %>%
#   arrange(YR)
# 
# print(summary_table)
# 
# write.csv(summary_table, "Pheno Obs Summary.csv", row.names = FALSE)

write.csv(gp, "WSS_GP_Phenos.csv", row.names = FALSE)
write.csv(fwd, "WSS_FWD_Phenos.csv", row.names = FALSE)


rm(yrs, y14, y16, y17, y18, y19, y20, y21, y22, y23, y24, y25, gp_years, 
   forward_years, gp_ids, forward_ids)

################################################################################
#Within environment BLUEs for GP and Forward Validation----
################################################################################

#defining unique variables and traits
envs <- unique(gp$ENV)
head(envs)
length(envs)
traits <- colnames(gp[10:16]) 
head(traits)

#empty vector for results
final_blues <- c()

for (j in envs){
  
  a <- gp %>%
    filter(ENV == all_of(j))
  
  ENV_BLUEs <- c()
  
  for (i in traits){
    
    print(paste("Attempting to analyze ", i, " in ", j))
    
    #pulling data from df
    d <- a %>%
      select(ENV, ROW, COLUMN, ID, all_of(i)) %>%
      drop_na()
    
    #check if that data was taken
    if(nrow(d)==0){
      
      #announce
      print(paste(i, "was not taken in", j))
      
    }else{
      
      #order
      #d<-d[order(d$ROW, d$COLUMN),]
      
      #ENV_BLUEs <- c()
      
      colnames(d)[5]<-"y"
      
      #format
      d[,1:4]<-lapply(d[,1:4], as.factor)
      d[,5]<-as.numeric(d[,5])
      
      
      #try a couple asreml models
      fit1<-try(asreml::asreml(fixed = y~ID,
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit2<-try(asreml::asreml(fixed = y~ID,
                               random = ~ idv(ROW)+idv(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit3<-try(asreml::asreml(fixed = y~ID,
                               random = ~ idv(ROW)+ar1(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit4<-try(asreml::asreml(fixed = y~ID,
                               random = ~ ar1(ROW)+idv(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit5<-try(asreml::asreml(fixed = y~ID,
                               random = ~ ar1(ROW):ar1v(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      
      #asreml.options(ai.sing = FALSE)
      #selecting best fit model for BLUEs calculation
      bics<-data.frame(Model=c("fit1", "fit2", "fit3", "fit4", "fit5"),
                       BIC=c(ifelse(class(fit1)[1]=="try-error", NA, summary(fit1)$bic[1]),
                             ifelse(class(fit2)[1]=="try-error", NA, summary(fit2)$bic[1]),
                             ifelse(class(fit3)[1]=="try-error", NA, summary(fit3)$bic[1]),
                             ifelse(class(fit4)[1]=="try-error", NA, summary(fit4)$bic[1]),
                             ifelse(class(fit5)[1]=="try-error", NA, summary(fit5)$bic[1])))
      
      fit <- bics[which.min(bics$BIC),]
      fit_select = fit[1,1]
      #fit_select=bics[bics$BIC==min(bics$BIC), "Model"]
      
      if(unique(is.na(fit_select))==TRUE){
        
        warning(paste("Something went wrong for analysis of ", i, " in ", j, " not reporting BLUEs!",
                      sep = ""))
        #return(NA)
        
      }else if(fit_select=="fit1"){
        
        pred<-asreml::predict.asreml(fit1, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select(ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind( ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit2"){
        
        pred<-asreml::predict.asreml(fit2, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit3"){
        
        pred<-asreml::predict.asreml(fit3, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit4"){
        
        pred<-asreml::predict.asreml(fit4, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #select(any_of(c(ENV=all_of(ENV)))) %>%
          #select(any_of(c(Trait=all_of(trait)))) %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
        
      }else if(fit_select=="fit5"){
        
        pred<-asreml::predict.asreml(fit5, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #select(any_of(c(ENV=all_of(ENV)))) %>%
          #select(any_of(c(Trait=all_of(trait)))) %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5,  pred)
        
        
      }
      
    }
    
  }
  
  final_blues <- rbind(final_blues, ENV_BLUEs)
  
  rm( d, ENV_BLUEs, i, j) 
  
}#end of for i in traits

head(final_blues)
dim(final_blues)
length(unique(final_blues$ID))

#write out 
write.csv(final_blues,"single_environment_GP_blues.csv",row.names = FALSE)

gp_se_blues <- final_blues

rm(a, bics, fit, final_blues, envs, ENV, fit_select, traits)

#within environment BLUEs for Forward validation data

#defining unique variables and traits
envs <- unique(fwd$ENV)
head(envs)
length(envs)
traits <- colnames(fwd[10:16]) 
head(traits)

#empty vector for results
final_blues <- c()

for (j in envs){
  
  a <- fwd %>%
    filter(ENV == all_of(j))
  
  ENV_BLUEs <- c()
  
  for (i in traits){
    
    print(paste("Attempting to analyze ", i, " in ", j))
    
    #pulling data from df
    d <- a %>%
      select(ENV, ROW, COLUMN, ID, all_of(i)) %>%
      drop_na()
    
    #check if that data was taken
    if(nrow(d)==0){
      
      #announce
      print(paste(i, "was not taken in", j))
      
    }else{
      
      #order
      #d<-d[order(d$ROW, d$COLUMN),]
      
      #ENV_BLUEs <- c()
      
      colnames(d)[5]<-"y"
      
      #format
      d[,1:4]<-lapply(d[,1:4], as.factor)
      d[,5]<-as.numeric(d[,5])
      
      
      #try a couple asreml models
      fit1<-try(asreml::asreml(fixed = y~ID,
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit2<-try(asreml::asreml(fixed = y~ID,
                               random = ~ idv(ROW)+idv(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit3<-try(asreml::asreml(fixed = y~ID,
                               random = ~ idv(ROW)+ar1(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit4<-try(asreml::asreml(fixed = y~ID,
                               random = ~ ar1(ROW)+idv(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      fit5<-try(asreml::asreml(fixed = y~ID,
                               random = ~ ar1(ROW):ar1v(COLUMN),
                               data = d,
                               residual = ~units,
                               trace = FALSE,
                               ai.sing = TRUE,
                               maxit = 75))
      
      #asreml.options(ai.sing = FALSE)
      #selecting best fit model for BLUEs calculation
      bics<-data.frame(Model=c("fit1", "fit2", "fit3", "fit4", "fit5"),
                       BIC=c(ifelse(class(fit1)[1]=="try-error", NA, summary(fit1)$bic[1]),
                             ifelse(class(fit2)[1]=="try-error", NA, summary(fit2)$bic[1]),
                             ifelse(class(fit3)[1]=="try-error", NA, summary(fit3)$bic[1]),
                             ifelse(class(fit4)[1]=="try-error", NA, summary(fit4)$bic[1]),
                             ifelse(class(fit5)[1]=="try-error", NA, summary(fit5)$bic[1])))
      
      fit <- bics[which.min(bics$BIC),]
      fit_select = fit[1,1]
      #fit_select=bics[bics$BIC==min(bics$BIC), "Model"]
      
      if(unique(is.na(fit_select))==TRUE){
        
        warning(paste("Something went wrong for analysis of ", i, " in ", j, " not reporting BLUEs!",
                      sep = ""))
        #return(NA)
        
      }else if(fit_select=="fit1"){
        
        pred<-asreml::predict.asreml(fit1, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select(ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind( ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit2"){
        
        pred<-asreml::predict.asreml(fit2, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit3"){
        
        pred<-asreml::predict.asreml(fit3, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
      }else if(fit_select=="fit4"){
        
        pred<-asreml::predict.asreml(fit4, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #select(any_of(c(ENV=all_of(ENV)))) %>%
          #select(any_of(c(Trait=all_of(trait)))) %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5, pred)
        
        
        
      }else if(fit_select=="fit5"){
        
        pred<-asreml::predict.asreml(fit5, classify="ID", pworkspace = "4gb")$pvals
        
        pred<-pred %>%
          #select(any_of(c(ENV=all_of(ENV)))) %>%
          #select(any_of(c(Trait=all_of(trait)))) %>%
          #mutate(ENV= ENV,
          #Trait=trait) %>%
          select( ID, predicted.value,std.error) %>%
          rename(BLUE=predicted.value) %>%
          rename(SE=std.error)
        
        #adding ENV and trait columns
        pred$Trait = i
        pred$ENV = j
        pred <- pred[c(4,5,1:3)]
        
        #bind
        ENV_BLUEs<-rbind(ENV_BLUEs, pred)
        
        #remove
        #return(pred)
        remove(d, fit1,fit2, fit3, fit4, fit5,  pred)
        
        
      }
      
    }
    
  }
  
  final_blues <- rbind(final_blues, ENV_BLUEs)
  
  rm(ENV_BLUEs, i, j) 
  
}#end of for i in traits

head(final_blues)
dim(final_blues)
length(unique(final_blues$ID))

final_blues <- final_blues[,c(2,1,3,4,5)]

#write out 
write.csv(final_blues,"single_environment_FWD_blues.csv",row.names = FALSE)

fwd_se_blues <- final_blues

rm(a, bics, fit, final_blues, envs, fit_select, traits)

################################################################################
#multi-environmental BLUEs for GP panel----
################################################################################

gp_se_blues <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)

head(gp_se_blues)
dim(gp_se_blues)
gp_se_blues <- drop_na(gp_se_blues) #dropping a random all NA row 
gp_se_blues <- gp_se_blues[,c(2,1,3,4,5)]
head(gp_se_blues)

gp_se_blues$SE_recip <- (1/gp_se_blues$SE)
head(gp_se_blues)
gp_se_blues <- gp_se_blues[,c(1,2,3,4,6)]
head(gp_se_blues)

traits = unique(gp_se_blues$Trait)
traits

#make empty object
me_blues <- c()

#register parallel
#nclust<-detectCores()-1
#cl<-makeCluster(nclust)
cl <- 7
registerDoParallel(cl)

#parallel loop for asreml model - fitting se in weights of model
me_blues <- foreach( trait = unique(gp_se_blues$Trait), .combine = rbind, .packages = c('asreml', 'tidyr', 'dplyr')) %dopar%  {
  
  #subset and format 
  a <- gp_se_blues[gp_se_blues$Trait == trait,]
  a$SE_recip[is.infinite(a$SE_recip)] <- NA
  a <- drop_na(a)
  a[,1:3] <- lapply(a[,1:3], as.factor)
  a[,4:5] <- lapply(a[,4:5], as.numeric)
  
  #asreml.options(ai.sing = TRUE)
  fit <- try(asreml(fixed = BLUE ~ ID,
                    random = ~idv(ENV),
                    residual = ~ idv(units),
                    weights = SE_recip,
                    data = a))
  
  #asreml.options(ai.sing = TRUE)
  #fit <- asreml(fixed = BLUE ~ ID,
  #                  random = ~idv(ENV),
  #                  residual = ~ idv(units),
  #                  weights = SE_recip,
  #                  data = a)
  
  #if(unique(is.na(fit_select))==TRUE){
  
  #warning(paste("Something went wrong for analysis of ", i, " in ", j, " not reporting BLUEs!",
  #sep = ""))
  #return(NA)
  
  #}else if(fit_select=="fit1"){
  
  if (class(fit)[1] == "try-error"){
    return(NA)
  }else{
    
    pred <- predict.asreml(fit, classify = "ID", pworkspace = "16gb")$pvals
    
    pred<-pred %>%
      #mutate(ENV= ENV,
      #Trait=trait) %>%
      select( ID, predicted.value) %>%
      rename(BLUE=predicted.value) 
    
    #labeling trait and reordering columns
    pred$Trait = trait
    pred <- pred[c(1,3,2)]
    
    me_blues <- rbind(me_blues, pred)
    return(pred)
    rm(fit, pred, a)}
  
}#closing parallel loop

registerDoParallel()

dim(me_blues)
head(me_blues)
#me_blues <- drop_na(me_blues)
#View(me_blues)
length(unique(me_blues$ID))
unique(me_blues$Trait)

write.csv(me_blues,"me_GP_blues.csv",row.names = FALSE)

rm(nclust,traits)

################################################################################
#reorganizing me BLUE file----
################################################################################

head(me_blues)
dim(me_blues)
length(unique(me_blues$ID))

#reformatting BLUEs into separate rows
me_blues <- me_blues[me_blues$ID !="",] #removing blank ID slots
dim(me_blues)

#turning multi-environment BLUEs back into a dataframe with phenotypes as columns
#dividing out me_blues by Trait column
hd <- me_blues[me_blues$Trait == "HD",] 
colnames(hd)[3] <- "HD"
ht <- me_blues[me_blues$Trait == "HT",] 
colnames(ht)[3] <- "HT"
ld <- me_blues[me_blues$Trait == "LD",] 
colnames(ld)[3] <- "LD"
tw <- me_blues[me_blues$Trait == "TW",]
colnames(tw)[3] <- "TW"
gy <- me_blues[me_blues$Trait == "GY",]
colnames(gy)[3] <- "GY"
cut <- me_blues[me_blues$Trait == "CUT",] 
colnames(cut)[3] <- "CUT"
solid <- me_blues[me_blues$Trait == "SOLID",]
colnames(solid)[3] <- "SOLID"

ids <- unique(me_blues$ID)
ids <- data.frame(ids)
dim(ids)
colnames(ids) <- c("ID")
head(ids)

data <- ids %>%
  left_join(hd, by = "ID") %>%
  left_join(ht, by = "ID") %>%
  left_join(ld, by = "ID") %>%
  left_join(tw, by = "ID") %>%
  left_join(gy, by = "ID") %>%
  left_join(cut, by = "ID") %>%
  left_join(solid, by = "ID") 

dim(data)
head(data)
data <- select(data, c(1,3,5,7,9,11,13,15))
dim(data)
head(data)

#reordering data to match order of geno file
data <- data[order(match(data$ID,rownames(geno))),]
head(data)
dim(data)

write.csv(data,"WSS_GP_BLUEs_FINAL.csv",row.names = FALSE)

################################################################################
#multi-environmental BLUEs for Forward Validation panel----
################################################################################

fwd_se_blues <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)

head(fwd_se_blues)
dim(fwd_se_blues)
fwd_se_blues <- drop_na(fwd_se_blues) #dropping a random all NA row 
fwd_se_blues <- fwd_se_blues[,c(2,1,3,4,5)]
head(fwd_se_blues)

fwd_se_blues$SE_recip <- (1/fwd_se_blues$SE)
head(fwd_se_blues)
fwd_se_blues <- fwd_se_blues[,c(1,2,3,4,6)]
head(fwd_se_blues)

traits = unique(fwd_se_blues$Trait)
traits

#make empty object
me_blues <- c()

#register parallel
#nclust<-detectCores()-1
#cl<-makeCluster(nclust)
registerDoParallel(cl)

#parallel loop for asreml model - fitting se in weights of model
me_blues <- foreach( trait = unique(fwd_se_blues$Trait), .combine = rbind, .packages = c('asreml', 'tidyr', 'dplyr')) %dopar%  {
  
  #subset and format 
  a <- fwd_se_blues[fwd_se_blues$Trait == trait,]
  a$SE_recip[is.infinite(a$SE_recip)] <- NA
  a <- drop_na(a)
  a[,1:3] <- lapply(a[,1:3], as.factor)
  a[,4:5] <- lapply(a[,4:5], as.numeric)
  
  #asreml.options(ai.sing = TRUE)
  fit <- try(asreml(fixed = BLUE ~ ID,
                    random = ~idv(ENV),
                    residual = ~ idv(units),
                    weights = SE_recip,
                    data = a))
  
  #asreml.options(ai.sing = TRUE)
  #fit <- asreml(fixed = BLUE ~ ID,
  #                  random = ~idv(ENV),
  #                  residual = ~ idv(units),
  #                  weights = SE_recip,
  #                  data = a)
  
  #if(unique(is.na(fit_select))==TRUE){
  
  #warning(paste("Something went wrong for analysis of ", i, " in ", j, " not reporting BLUEs!",
  #sep = ""))
  #return(NA)
  
  #}else if(fit_select=="fit1"){
  
  if (class(fit)[1] == "try-error"){
    return(NA)
  }else{
    
    pred <- predict.asreml(fit, classify = "ID", pworkspace = "4gb")$pvals
    
    pred<-pred %>%
      #mutate(ENV= ENV,
      #Trait=trait) %>%
      select( ID, predicted.value) %>%
      rename(BLUE=predicted.value) 
    
    #labeling trait and reordering columns
    pred$Trait = trait
    pred <- pred[c(1,3,2)]
    
    me_blues <- rbind(me_blues, pred)
    return(pred)
    rm(fit, pred, a)}
  
}#closing parallel loop

dim(me_blues)
head(me_blues)
#me_blues <- drop_na(me_blues)
#View(me_blues)
length(unique(me_blues$ID))
unique(me_blues$Trait)

write.csv(me_blues,"me_FWD_blues.csv",row.names = FALSE)

rm(nclust,traits)

################################################################################
#reorganizing me BLUE file----
################################################################################

head(me_blues)
dim(me_blues)
length(unique(me_blues$ID))

#reformatting BLUEs into separate rows
me_blues <- me_blues[me_blues$ID !="",] #removing blank ID slots
dim(me_blues)

#turning multi-environment BLUEs back into a dataframe with phenotypes as columns
#dividing out me_blues by Trait column
hd <- me_blues[me_blues$Trait == "HD",] 
colnames(hd)[3] <- "HD"
ht <- me_blues[me_blues$Trait == "HT",] 
colnames(ht)[3] <- "HT"
#ld <- me_blues[me_blues$Trait == "LD",] 
#colnames(ld)[3] <- "LD"
tw <- me_blues[me_blues$Trait == "TW",]
colnames(tw)[3] <- "TW"
gy <- me_blues[me_blues$Trait == "GY",]
colnames(gy)[3] <- "GY"
cut <- me_blues[me_blues$Trait == "CUT",] 
colnames(cut)[3] <- "CUT"
solid <- me_blues[me_blues$Trait == "SOLID",]
colnames(solid)[3] <- "SOLID"

ids <- unique(me_blues$ID)
ids <- data.frame(ids)
dim(ids)
colnames(ids) <- c("ID")
head(ids)

data <- ids %>%
  left_join(hd, by = "ID") %>%
  left_join(ht, by = "ID") %>%
  #left_join(ld, by = "ID") %>%
  left_join(tw, by = "ID") %>%
  left_join(gy, by = "ID") %>%
  left_join(cut, by = "ID") %>%
  left_join(solid, by = "ID") 

dim(data)
head(data)
data <- select(data, c(1,3,5,7,9,11,13))
dim(data)
head(data)

#reordering data to match order of geno file
data <- data[order(match(data$ID,rownames(geno))),]
head(data)
dim(data)

write.csv(data,"WSS_FWD_BLUEs_FINAL.csv",row.names = FALSE)
#-------------------------------------------------------------------------------
#Phenotypic analysis------------------------------------------------------------

geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
data <- read.csv("WSS_FWD_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
gp_data <- read.csv("WSS_GP_BLUEs_FINAL.csv", header = TRUE, as.is = TRUE)
head(data)
dim(data)
data$LD <- NA
data <- select(data, c(1,2,3,8,4,5,6,7))
data_all <- rbind(data, gp_data)

sumtable(gp_data, vars = c("CUT", "SOLID"), 
         out = 'csv', file = 'GP BLUEs sumstats.csv')#saving as a csv
sumtable(data, vars = c("CUT", "SOLID"), 
         out = 'csv', file = 'FV BLUEs sumstats.csv')#saving as a csv

# corr = rcorr(as.matrix(data[2:8]))
# head(corr)
# corr_r <- corr$r
# corr_p <- corr$P
# write.csv(corr_r, "GP BLUEs correlations.csv")
# write.csv(corr_p, "GP BLUEs correlations pvals.csv")

#removing IDs from genotypic data that aren't in the phenotypic data
geno <- geno[(rownames(geno) %in% data$ID),]
length(unique(data$ID))
dim(geno)

#calculating an additive genomic relationship matrix
#grm<-A.mat(geno, return.imputed = T)[["imputed"]]
GRM <- A.mat(geno)
write.csv(GRM, "GP_GRM.csv", row.names = T)

#write PCA analysis 
sum(GRM[is.na(GRM)])
pca<-prcomp(GRM)
summary(pca)$importance[,1:5]

write.csv(pca$importance, "GP_pca.csv")

screeplot(pca, type = "line")#screeplot to decide how many PCs to include
#pca <- as.data.frame(pca)
# 
# pc1 <- ggplot(pca, aes(x = PC1, y = PC2)) +
#   geom_point(size = 1.5, color = "#276FBF") + # Adjust point size as desired
#   labs(
#     title = "PC1 vs PC2",
#     x = paste0("PC1 (44.2%)"),
#     y = paste0("PC2 (24.7%)")
#   ) +
#   theme(plot.title = element_text(size = 26),
#         axis.title = element_text(size = 22),
#         axis.text = element_text(size = 18))#+
# #theme_minimal() # Optional: use a minimal theme
# pc1
# 
# pc2 <- ggplot(pca, aes(x = PC2, y = PC3)) +
#   geom_point(size = 1.5, color = "#276FBF") + # Adjust point size as desired
#   labs(
#     title = "PC2 vs PC3",
#     x = paste0("PC2 (24.7%)"),
#     y = paste0("PC3 (9.6%)")
#   ) +
#   theme(plot.title = element_text(size = 26),
#         axis.title = element_text(size = 22),
#         axis.text = element_text(size = 18))#+
# #theme_minimal() # Optional: use a minimal theme
# pc2
# 
# pc3 <- ggplot(pca, aes(x = PC1, y = PC3)) +
#   geom_point(size = 1.5, color = "#276FBF") + # Adjust point size as desired
#   labs(
#     title = "PC1 vs PC3",
#     x = paste0("PC1 (44.2%)"),
#     y = paste0("PC3 (9.6%)")
#   ) +
#   theme(plot.title = element_text(size = 26),
#         axis.title = element_text(size = 22),
#         axis.text = element_text(size = 18))#+
# #theme_minimal() # Optional: use a minimal theme
# pc3
# 
# pc_plots <- pc1 + pc2 + pc3 +
#   plot_annotation(
#     title = "PCAs for Molecular Markers",
#     tag_levels = 'A',
#     tag_suffix = ')',
#     theme = theme(plot.tag = element_text(size = 26),
#                   plot.title = element_text(size = 32))) &
#   theme(plot.tag = element_text(size = 26),
#         plot.title = element_text(size = 32))
# pc_plots
# 
# ggsave("pca_plots.png", plot = pc_plots, width = 16, height = 6, units = c("in"))


################################################################################
#Heritabilities
################################################################################

trait_names <- c("CUT", "SOLID")

data_gp <- read.csv("single_environment_GP_blues.csv", header = TRUE, as.is = TRUE)
data_fwd <- read.csv("single_environment_FWD_blues.csv", header = TRUE, as.is = TRUE)

geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)

grm <- A.mat(geno)

data_all <- rbind(data_gp, data_fwd)
#make a file to bind onto
ME_BLUEs<-data.frame(ID=unique(data_all$ID))
UV_h2<-c()

ws = "16gb"

#GP h2

for(i in trait_names){
  
  #BLUE estimation
  print(paste("Analyzing", i))
  a<-data_fwd %>% filter(Trait==all_of(i)) %>% drop_na()
  print(a)
  a<-a %>%
    filter(ID %in% colnames(grm))
  b<-grm[rownames(grm) %in% a$ID,
         colnames(grm) %in% a$ID]
  
  a[1:3]<-lapply(a[,1:3], as.factor)
  a[,4]<-as.numeric(a[,4])
  
  
  # fit<-asreml(fixed = BLUE~ID,
  #             random = ~ id(ENV),
  #             residual = ~id(units),
  #             data = a,
  #             trace = FALSE,
  #             workspace = ws)
  # print(kable(wald(fit), caption = paste("Wald Test for", i)))
  # pred<-predict(fit, classify = "ID", pworkspace = ws)$pvals[,1:2]
  # colnames(pred)[2]=i
  # ME_BLUEs<-left_join(ME_BLUEs, pred, by="ID")
  
  #heritability estimate
  fit<-asreml(fixed = BLUE~1,
              random = ~vm(ID, b)+ id(ENV),
              residual = ~id(units),
              data = a,
              trace = FALSE,
              workspace = ws)
  
  h2<-vpredict(fit, ~(V2/(V2+V3)))
  h2<-h2 %>%
    mutate(Trait=gsub("_"," ",all_of(i))) %>%
    select(Trait, Estimate, SE) %>%
    rename(H2=Estimate)
  print(kable(h2, caption = paste("Univariate Heritability for", i), row.names = F))
  UV_h2<-rbind(UV_h2, h2)
  
  #remove
  remove(a,b,fit,pred,h2)
  
}


head(UV_h2)


write.csv(UV_h2, "FV Univariate H2.csv")

#GP h2
for(i in trait_names){
  
  #BLUE estimation
  print(paste("Analyzing", i))
  a<-data_gp %>% filter(Trait==all_of(i)) %>% drop_na()
  print(a)
  a<-a %>%
    filter(ID %in% colnames(grm))
  b<-grm[rownames(grm) %in% a$ID,
         colnames(grm) %in% a$ID]

  a[1:3]<-lapply(a[,1:3], as.factor)
  a[,4]<-as.numeric(a[,4])

  
  # fit<-asreml(fixed = BLUE~ID,
  #             random = ~ id(ENV),
  #             residual = ~id(units),
  #             data = a,
  #             trace = FALSE,
  #             workspace = ws)
  # print(kable(wald(fit), caption = paste("Wald Test for", i)))
  # pred<-predict(fit, classify = "ID", pworkspace = ws)$pvals[,1:2]
  # colnames(pred)[2]=i
  # ME_BLUEs<-left_join(ME_BLUEs, pred, by="ID")
  
  #heritability estimate
  fit<-asreml(fixed = BLUE~1,
              random = ~vm(ID, b)+ id(ENV),
              residual = ~id(units),
              data = a,
              trace = FALSE,
              workspace = ws)
  
  h2<-vpredict(fit, ~(V2/(V2+V3)))
  h2<-h2 %>%
    mutate(Trait=gsub("_"," ",all_of(i))) %>%
    select(Trait, Estimate, SE) %>%
    rename(H2=Estimate)
  print(kable(h2, caption = paste("Univariate Heritability for", i), row.names = F))
  UV_h2<-rbind(UV_h2, h2)
  
  #remove
  remove(a,b,fit,pred,h2)
  
}

head(UV_h2)

write.csv(UV_h2, "GP Univariate H2.csv")


# gp <- gp[-4]
# for_graph <- rbind(gp, fwd) #multi-environment BLUEs
# for_graph <- select(for_graph, ID, CUT, SOLID)
# 
# pairs.panels(for_graph[,2:ncol(for_graph)],
#              lm = T,
#              hist.col = "gray",
#              stars = T,
#              cex.labels = 8,
#              cex.cor = 2.7,
#              ellipses = FALSE)


# 
# ################################################################################
# #Genetic correlations----
# ################################################################################
# 
ws = "10gb"

#preparing data and ensuring BLUEs and GRM match up appropriately
mvm_dat<-data_all
mvm_dat<-mvm_dat %>%
  filter(ID %in% colnames(grm))
GRM<-grm[rownames(grm) %in% mvm_dat$ID,
         colnames(grm) %in% mvm_dat$ID]

unique(mvm_dat$ID %in% colnames(GRM))

#make sure data is formatted correctly
a<-mvm_dat %>% distinct(ENV, ID)

for(i in trait_names){
  b<-mvm_dat %>%
    filter(Trait==all_of(i)) %>%
    dplyr::select(ENV, ID, BLUE)
  colnames(b)[3]=i
  a<-left_join(a,b, by=c("ENV", "ID"))
}

#subset to run model over everything
#a<-mvm_dat

b<-GRM[rownames(GRM) %in% a$ID,
       colnames(GRM) %in% a$ID]

a[,1:2]<-lapply(a[,1:2], as.factor)
a[,3:ncol(a)]<-lapply(a[,3:ncol(a)], as.numeric)


#write a multivariate variate model to estimate genetic correlation
fit<-asreml(fixed = cbind(CUT,
                          SOLID)~trait,
            random = ~vm(ID, b):us(trait)+id(trait):id(ENV),
            residual = ~id(units):us(trait),
            data = a,
            na.action = na.method(y='include', x='include'),
            workspace = ws,
            maxit = 50,
            trace = TRUE)

#calculate the genetic correlation of traits in the data
vcomp<-data.frame(summary(fit)$varcomp)
vcomp<-rownames_to_column(vcomp, "variance_component_id")
rownames(vcomp)<-paste("V",seq(1:nrow(vcomp)), sep = "")
colnames(vcomp)[2:ncol(vcomp)]<-c("component_estimate",
                                  "standard_error",
                                  "z_ratio",
                                  "bound_check",
                                  "percent_change_in_last_iteration")
kable(vcomp, align = "c", digits = 2, caption = "Multi-Trait Model Variance Components")

#corr of fixed effects
cut_solid<-vpredict(fit, ~ V3 / sqrt(V2 * V4))$Estimate #this is changed to my traits
#hd_solid<-vpredict(fit, ~ V5 / sqrt(V2 * V7))$Estimate
#cut_solid<-vpredict(fit, ~ V6 / sqrt(V4 * V7))$Estimate

cut_solid #gen core = -0.83

# cormat<-matrix(data=c(1,hd_cut,hd_solid,
#                       0, 1, cut_solid,
#                       0, 0, 1),
# 
#                ncol = 3,
#                nrow = 3,
#                byrow = T)
# cormat[lower.tri(cormat)]=cormat[upper.tri(cormat)]
# colnames(cormat)<-c("HD", "CUT", "SOLID")
# rownames(cormat)<-colnames(cormat)

# ggcorrplot(cormat,
#            method = "square",
#            type = "upper",
#            show.diag = FALSE,
#            show.legend = TRUE,
#            legend.title = "R",
#            title = "Genetic Correlation Among Traits",
#            lab = T)

# #multivariate h2
# h2_hd<-vpredict(fit, ~ V2/(V2+V9))
# h2_cut<-vpredict(fit, ~ V4/(V4+V11))
# h2_solid<-vpredict(fit, ~ V7/(V7+V14))
# 
# ME_MV_H2<-rbind(h2_hd,  
#                 h2_cut,
#                 h2_solid)
# 
# ME_MV_H2<-cbind(Trait=c("Heading Date",
#                         "Cutting",
#                         "Stem Solidness"),
#                 ME_MV_H2)

#Heritability within environments-----------------------------------------------

#data <- read.csv("WSS_GP_Phenos.csv", as.is = TRUE, header = TRUE)
data <- read.csv("WSS_FWD_Phenos.csv", as.is = TRUE, header = TRUE)

geno <- as.matrix(read.vcf("wss_gwas_2025_production_final.vcf.gz", convert.chr = FALSE))-1
dim(geno)
grm <- A.mat(geno)

traits <- c("CUT", "SOLID")

# #test run with no loop PRESERVE THIS FOR TROUBLE SHOOTING----
# e <- unique(data$ENV)[[1]]
# i = "CUT"
#
# a <- select(data, ENV, ID, ROW, COLUMN, all_of(i)) %>%
#   filter(ENV == e) %>%
#   rename(y = as.character(i)) %>%
#   drop_na()
#
# a[,1:4]<-lapply(a[,1:4], as.factor)
# a[,5]<-as.numeric(a[,5])
#
# ids <- as.character(unique(a$ID))
# grm_e <- grm[ids, ids, drop = FALSE]
#
# fit <- try(asreml(
#   fixed    = y ~ 1,
#   random   = ~ vm(ID, grm_e),          # additive genetic within this ENV
#   residual = ~ id(units),          # residual within this ENV
#   data     = dat_e,
#   trace    = FALSE,
#   pworkspace = ws
# ))
#
#
# #try a couple asreml models
# fit1<-try(asreml::asreml(fixed = y~1,
#                          random = ~ vm(ID, grm_e),
#                          data = a,
#                          residual = ~units,
#                          trace = FALSE,
#                          ai.sing = TRUE,
#                          maxit = 75))
# fit2<-try(asreml::asreml(fixed = y~1,
#                          random = ~ vm(ID, grm_e) + idv(ROW)+idv(COLUMN),
#                          data = a,
#                          residual = ~units,
#                          trace = FALSE,
#                          ai.sing = TRUE,
#                          maxit = 75))
# fit3<-try(asreml::asreml(fixed = y~1,
#                          random = ~ vm(ID, grm_e) + idv(ROW)+ar1(COLUMN),
#                          data = a,
#                          residual = ~units,
#                          trace = FALSE,
#                          ai.sing = TRUE,
#                          maxit = 75))
# fit4<-try(asreml::asreml(fixed = y~1,
#                          random = ~ vm(ID, grm_e) + ar1(ROW)+idv(COLUMN),
#                          data = a,
#                          residual = ~units,
#                          trace = FALSE,
#                          ai.sing = TRUE,
#                          maxit = 75))
# fit5<-try(asreml::asreml(fixed = y~1,
#                          random = ~ vm(ID, grm_e) + ar1(ROW):ar1v(COLUMN),
#                          data = a,
#                          residual = ~units,
#                          trace = FALSE,
#                          ai.sing = TRUE,
#                          maxit = 75))
#
#
# bics<-data.frame(Model=c("fit1", "fit2", "fit3", "fit4", "fit5"),
#                  BIC=c(ifelse(class(fit1)[1]=="try-error", NA, infoCriteria(fit1)$BIC[1]),
#                        ifelse(class(fit2)[1]=="try-error", NA, infoCriteria(fit2)$BIC[1]),
#                        ifelse(class(fit3)[1]=="try-error", NA, infoCriteria(fit3)$BIC[1]),
#                        ifelse(class(fit4)[1]=="try-error", NA, infoCriteria(fit4)$BIC[1]),
#                        ifelse(class(fit5)[1]=="try-error", NA, infoCriteria(fit5)$BIC[1])))
#
# fit <- bics[which.min(bics$BIC),]
# fit_select = fit[1,1]
#
#
# if(unique(is.na(fit_select))==TRUE){
#
#   warning(paste("Something went wrong for analysis of ", i, " in ", j, " not reporting heritability!",
#                 sep = ""))
#   #return(NA)
#
# }else if(fit_select=="fit1"){
#
#   h2_e <- vpredict(fit1, h2 ~ V1/(V1 + V2)) %>%
#     as.data.frame() %>%
#     transmute(
#       Trait = gsub("_"," ", i),
#       ENV   = e,
#       H2    = Estimate,
#       SE    = SE
#     )
#
#   UV_h2 <- bind_rows(UV_h2, h2_e)
#
#   remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
#
#
# }else if(fit_select=="fit2"){
#
#   h2_e <- vpredict(fit2, h2 ~ V1/(V1 + V2)) %>%
#     as.data.frame() %>%
#     transmute(
#       Trait = gsub("_"," ", i),
#       ENV   = e,
#       H2    = Estimate,
#       SE    = SE
#     )
#
#   UV_h2 <- bind_rows(UV_h2, h2_e)
#
#   remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
#
#
# }else if(fit_select=="fit3"){
#
#   h2_e <- vpredict(fit3, h2 ~ V1/(V1 + V2)) %>%
#     as.data.frame() %>%
#     transmute(
#       Trait = gsub("_"," ", i),
#       ENV   = e,
#       H2    = Estimate,
#       SE    = SE
#     )
#
#   UV_h2 <- bind_rows(UV_h2, h2_e)
#
#   remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
#
#
# }else if(fit_select=="fit4"){
#
#   h2_e <- vpredict(fit4, h2 ~ V1/(V1 + V2)) %>%
#     as.data.frame() %>%
#     transmute(
#       Trait = gsub("_"," ", i),
#       ENV   = e,
#       H2    = Estimate,
#       SE    = SE
#     )
#
#   UV_h2 <- bind_rows(UV_h2, h2_e)
#
#   remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
#
#
#
# }else if(fit_select=="fit5"){
#
#   h2_e <- vpredict(fit5, h2 ~ V1/(V1 + V2)) %>%
#     as.data.frame() %>%
#     transmute(
#       Trait = gsub("_"," ", i),
#       ENV   = e,
#       H2    = Estimate,
#       SE    = SE
#     )
#
#   UV_h2 <- bind_rows(UV_h2, h2_e)
#
#   remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
#
#
# }
#

#H2 loop------------------------------------------------------------------------

envs <- unique(data$ENV)
traits <- c("CUT", "SOLID")
UV_h2 <- c()

for (i in traits){
  for (e in envs){
    
    a <- select(data, ENV, ID, ROW, COLUMN, all_of(i)) %>%
      filter(ENV == e,
             ID %in% colnames(grm)) %>%
      rename(y = as.character(i)) %>%
      drop_na()
    
    grm_e<-grm[rownames(grm) %in% a$ID,
               colnames(grm) %in% a$ID,
               drop = FALSE]
    
    #dimnames(grm_e) <- list(c(rownames(grm_e)), colnames(grm_e))
    
    a[,1:4]<-lapply(a[,1:4], as.factor)
    a[,5]<-as.numeric(a[,5])
    a$ID <- factor(a$ID, levels = rownames(grm_e))
    
    #try a couple asreml models
    fit1<-try(asreml::asreml(fixed = y~1,
                             random = ~ vm(ID, grm_e),
                             data = a,
                             residual = ~units,
                             trace = FALSE,
                             maxit = 75))
    fit2<-try(asreml::asreml(fixed = y~1,
                             random = ~ vm(ID, grm_e) + idv(ROW)+idv(COLUMN),
                             data = a,
                             residual = ~units,
                             trace = FALSE,
                             maxit = 75))
    fit3<-try(asreml::asreml(fixed = y~1,
                             random = ~ vm(ID, grm_e) + idv(ROW)+ar1(COLUMN),
                             data = a,
                             residual = ~units,
                             trace = FALSE,
                             maxit = 75))
    fit4<-try(asreml::asreml(fixed = y~1,
                             random = ~ vm(ID, grm_e) + ar1(ROW)+idv(COLUMN),
                             data = a,
                             residual = ~units,
                             trace = FALSE,
                             maxit = 75))
    fit5<-try(asreml::asreml(fixed = y~1,
                             random = ~ vm(ID, grm_e) + ar1(ROW):ar1v(COLUMN),
                             data = a,
                             residual = ~units,
                             trace = FALSE,
                             maxit = 75))
    
    
    bics<-data.frame(Model=c("fit1", "fit2", "fit3", "fit4", "fit5"),
                     BIC=c(ifelse(class(fit1)[1]=="try-error", NA, summary(fit1)$bic[1]),
                           ifelse(class(fit2)[1]=="try-error", NA, summary(fit2)$bic[1]),
                           ifelse(class(fit3)[1]=="try-error", NA, summary(fit3)$bic[1]),
                           ifelse(class(fit4)[1]=="try-error", NA, summary(fit4)$bic[1]),
                           ifelse(class(fit5)[1]=="try-error", NA, summary(fit5)$bic[1])))
    
    fit <- bics[which.min(bics$BIC),]
    fit_select = fit[1,1]
    
    
    if(unique(is.na(fit_select))==TRUE){
      
      warning(paste("Something went wrong for analysis of ", i, " in ", e, " not reporting heritability!",
                    sep = ""))
      #return(NA)
      
    }else if(fit_select=="fit1"){
      
      h2_e <- vpredict(fit1, h2 ~ V1/(V1 + V2)) %>%
        as.data.frame() %>%
        transmute(
          Trait = gsub("_"," ", i),
          ENV   = e,
          H2    = Estimate,
          SE    = SE
        )
      
      UV_h2 <- bind_rows(UV_h2, h2_e)
      
      remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
      
      
    }else if(fit_select=="fit2"){
      
      h2_e <- vpredict(fit2, h2 ~ V1/(V1 + V4)) %>%
        as.data.frame() %>%
        transmute(
          Trait = gsub("_"," ", i),
          ENV   = e,
          H2    = Estimate,
          SE    = SE
        )
      
      UV_h2 <- bind_rows(UV_h2, h2_e)
      
      remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
      
      
    }else if(fit_select=="fit3"){
      
      h2_e <- vpredict(fit3, h2 ~ V1/(V1 + V5)) %>%
        as.data.frame() %>%
        transmute(
          Trait = gsub("_"," ", i),
          ENV   = e,
          H2    = Estimate,
          SE    = SE
        )
      
      UV_h2 <- bind_rows(UV_h2, h2_e)
      
      remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
      
      
    }else if(fit_select=="fit4"){
      
      h2_e <- vpredict(fit4, h2 ~ V1/(V1 + V5)) %>%
        as.data.frame() %>%
        transmute(
          Trait = gsub("_"," ", i),
          ENV   = e,
          H2    = Estimate,
          SE    = SE
        )
      
      UV_h2 <- bind_rows(UV_h2, h2_e)
      
      remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
      
      
      
    }else if(fit_select=="fit5"){
      
      h2_e <- vpredict(fit5, h2 ~ V1/(V1 + V5)) %>%
        as.data.frame() %>%
        transmute(
          Trait = gsub("_"," ", i),
          ENV   = e,
          H2    = Estimate,
          SE    = SE
        )
      
      UV_h2 <- bind_rows(UV_h2, h2_e)
      
      remove(a, fit1,fit2, fit3, fit4, fit5, h2_e)
      
      
    }
    
  }
}

length(unique(UV_h2$ENV))
dim(UV_h2)
head(UV_h2)
write.csv(UV_h2, "Within ENV H2 FWD.csv", row.names = FALSE)

# test <- UV_h2 %>%
#   filter(Trait == "CUT",
#          H2 >= 0.5)
# dim(test)
# 
# test <- UV_h2 %>%
#   filter(Trait == "SOLID",
#          H2 >= 0.75)
# dim(test)

print("Finished with H2 modeling, moving on to univariate GBLUP.")

UV_h2 <- read.csv("Within ENV H2.csv", header = TRUE, as.is = FALSE)
quants <- UV_h2 %>% 
  group_by(Trait) %>%
  summarize(Q1 = quantile(H2, probs = 0.25, na.rm = TRUE),
            Q2 = quantile(H2, probs = 0.50, na.rm = TRUE),
            Q3 = quantile(H2, probs = 0.75, na.rm = TRUE))
quants

cut_h2 <- c(quants$Q1[[1]], quants$Q2[[1]], quants$Q3[[1]])
cut_h2
solid_h2 <- c(quants$Q1[[2]], quants$Q2[[2]], quants$Q3[[2]])
solid_h2
# 
saveRDS(cut_h2, file = "cut_h2.rds")
saveRDS(solid_h2, file = "solid_h2.rds")

# Within environment heritability estimates table for manuscript ----

UV_h2_fwd <- read.csv("Within ENV H2 FWD.csv", header = TRUE, as.is = FALSE)

head(UV_h2)
dim(UV_h2)
length(unique(UV_h2$ENV))

cut_h2_table <- UV_h2 %>%
  filter(Trait == "CUT") %>%
  select(ENV, H2, SE) %>%
  rename(cuth2 = H2,
         cutse = SE)

solid_h2_table <- UV_h2 %>%
  filter(Trait == "SOLID") %>%
  select(ENV, H2, SE) %>%
  rename(solidh2 = H2,
         solidse = SE)

h2_table <- full_join(cut_h2_table, solid_h2_table, by = "ENV") %>%
  arrange(ENV)
dim(h2_table)
head(h2_table)
View(h2_table)

cut_h2_table_fwd <- UV_h2_fwd %>%
  filter(Trait == "CUT") %>%
  select(ENV, H2, SE) %>%
  rename(cuth2 = H2,
         cutse = SE)

solid_h2_table_fwd <- UV_h2_fwd %>%
  filter(Trait == "SOLID") %>%
  select(ENV, H2, SE) %>%
  rename(solidh2 = H2,
         solidse = SE)

h2_table_fwd <- full_join(cut_h2_table_fwd, solid_h2_table_fwd, by = "ENV") %>%
  arrange(ENV)
dim(h2_table_fwd)
head(h2_table_fwd)
View(h2_table_fwd)

h2_table <- rbind(h2_table, h2_table_fwd)
dim(h2_table)

write.csv(h2_table, "within env h2 table.csv", row.names = FALSE)

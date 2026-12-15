R scripts for data analysis for the manuscript "ASSESSING PREDICTIVE ABILITY OF GENOMIC PREDICTION MODELS FOR WHEAT STEM SAWFLY RESISTANCE" 
(Currently in revision at Crop Science)

These scripts are designed to create best linear unbiased estimates (BLUEs) for wheat stem sawfly (WSS) data from the Colorado State
University Wheat Breeding and Genetics program. The BLUEs are then used to perform cross-validation and forward-validation for genomic
prediction models including genomic best linear unbiased prediction (GBLUP), fixed-effect GBLUP, BayesA, BayesLASSO, and random forest 
models. Training populations were then culled to remove low heritability environments and all the models were performed again.

Scripts:
Script_1_BLUEs_and_H2.R - Partitioning data into training and testing sets, creation of single-environment and across-environment BLUEs,
    calculation of heritability within environments
    
Script_2_linear_models.R - Full models and reduced environment training population models for GBLUP and GBLUP+SSt1 fixed effect models.

Script_3_bayes_models.R - Full models and reduced environment training population models for BayesA and BayesLASSO models.

Script_4_rf_rfe.R - Recursive feature elimination, hyperparameter selection, and full models and reduced environment training population 
    models for random forest.

#Multiple imputation functions for MIS and STAR data

library(haven)
library(tidyverse)
library(mice)



#read in MIS data 
children_mems <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/children_mems08AUG25.csv")

#read in STAR data
aresp <- read_sas("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/aresp2024.sas7bdat")

#read in MIS cluster altitude
altitude <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/mis_altitude.csv")
##### Notes:
#Decided that two stage imputation for MIS was unnecessary on 9/29/25


######################################################################
#' impute_MIS
#'
#' Multiple imputation for MIS data
#'
#' @param data input dataset
#' @param M number of imputations
#' @param nboot number of iterations
#' @return stacked dataset of all imputations
######################################################################
impute_MIS <- function(data, M, iters){
  
  #initialize
  stacked_imps <- NULL
  
  ###set up variables
  data_mi <- data %>%
  left_join(altitude, by ="HV021") %>%
  #make new fever variable, convert 8 to NA
  mutate(fever=ifelse(H22==1,1,
                      ifelse(H22==0,0,NA))) %>%
  #make new irs variable, convert 8 to NA
  mutate(irs=ifelse(HV253==1,1,
                    ifelse(HV253==0,0,NA))) %>%
  #make new chw variable,  convert 8 to NA 
  mutate(chw = ifelse(SH118==1,1,
                      ifelse(SH118==0,0,NA)))%>%
  mutate(age=HC1) %>%
    #make rest factors
  mutate(fever=as.factor(fever)) %>%
  mutate(strata=as.factor(HV022)) %>%
  mutate(falsepos=as.factor(falsepos)) %>%
  mutate(age_cat=as.factor(age_cat)) %>%
  mutate(sex=as.factor(HV104)) %>%
  mutate(mrdt=as.factor(HML35)) %>%
  mutate(moth_age_cat = as.factor(mother_age))%>%
  mutate(moth_edu = as.factor(V106))%>%
  mutate(llin = as.factor(llin)) %>%
  mutate(fam_size = as.factor(fam_size))%>%
  mutate(rurality = as.factor(HV025))%>%
  mutate(electricity = as.factor(HV206))%>%
  mutate(livestock = as.factor(HV246))%>%
  mutate(water = as.factor(water))%>%
  mutate(wealth = as.factor(HV270))%>%
  mutate(irs = as.factor(irs)) %>%
  mutate(chw = as.factor(chw)) %>%
  mutate(careseek = as.factor(H32Z)) %>%
  mutate(antimalarial = as.factor(antimalarial)) %>%
  mutate(antibiotic = as.factor(antibiotic)) %>%
  mutate(painmeds = as.factor(painmeds)) %>%
  mutate(bloodtaken = as.factor(H47)) %>%
  mutate(anemia = as.factor(anemia)) %>%
  #altitude quartiles
  #create study id
  mutate(study_id=paste0(HHID, HVIDX))%>%
  dplyr::select(study_id, fever, strata, falsepos, age_cat, sex, 
                HV021, HV022, HV005, HV001, HML35, HML32, moth_age_cat, moth_edu, llin,
                fam_size, rurality, electricity, livestock, water, wealth, irs, chw, 
                antimalarial, antibiotic, painmeds, bloodtaken, anemia, severeanemia, careseek,
                ALT_GPS, age) 

  # Set methods for all variables
  methods <- make.method(data_mi)
  # Force the binary variable to use logistic regression

  #Impute
  imputations <- mice(data_mi,
                    m=M, #imputations
                    maxit = iters, #iterations
                    #predictorMatrix = Mlink, #specify predictor matrix here
                    method = "cart", #specify methods here
                    seed = 100125, printFlag = FALSE)
  summary(imputations)

  stacked_imps <- complete(imputations, action = "long", include = FALSE)

  return(stacked_imps)

}

#test
imps_mis <- impute_MIS(children_mems, 50, 10)


######################################################################
#' impute_STAR
#'
#' Multiple imputation for MIS data
#'
#' @param data input dataset
#' @param M number of imputations
#' @param nboot number of iterations
#' @return stacked dataset of all imputations
######################################################################
impute_STAR <- function(data, M, iters){
  
  #initialize
  stacked_imps <- NULL

  #Impute, using defaults for now
  data_mi <- data %>%
    mutate(abxtx_yn_chw=as.factor(abxtx_yn_chw)) %>%
    mutate(sameprob_yn_chw=as.factor(sameprob_yn_chw)) %>%
    mutate(malariatx_yn_chw=as.factor(malariatx_yn_chw)) %>%
    mutate(mrdt_chw=as.factor(mrdt_chw)) %>%
    mutate(sex_chw=as.factor(sex_chw)) %>%
   select(studyid, village,
          mrdt_chw, #primary outcome
           sex_chw, age_chw, #demographic
          family_size_chw, home_construction_chw, #household
          malariatx_yn_chw, sameprob_yn_chw, abxtx_yn_chw, temp_chw, rr_chw, weight_chw #clinical
           ) 

  # Set methods for all variables
  methods <- make.method(data_mi)
  # Force the binary variable to use logistic regression
  methods["abxtx_yn_chw"] <- "logreg"
  methods["sameprob_yn_chw"] <- ""
  methods["malariatx_yn_chw"] <- "logreg"
  methods["mrdt_chw"] <- "logreg"
  methods["sex_chw"] <- "logreg"
  methods["age_chw"] <- ""

  imputations <- mice(data_mi,
                    m=M, #imputations
                    maxit = iters, #iterations
                    #predictorMatrix = Mlink, #specify predictor matrix here
                    method = methods, #specify methods here
                    seed = 100125, printFlag = FALSE)
  summary(imputations)
  
  stacked_imps <- complete(imputations, action = "long", include = FALSE)
  
  return(stacked_imps)
}

#test
imps_star <- impute_STAR(aresp, 50, 10)





write.csv(imps_mis, "/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/imps_mis19DEC25.csv")
write.csv(imps_star, "/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/imps_star19DEC25.csv")

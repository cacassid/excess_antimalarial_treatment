#### Bootstrap functions for Aim 2 paper

library(haven)
library(tidyverse)

##### Notes: 
#Strata = region (h=1,...,H=16) HV022
#PSUs = clusters HV021
#PSU weights CLUSTER_WT
#SSUs = households
#Individual weights HV005

######################################################################
#' boot_MIS
#'
#' Rao-Wu bootstrap for MIS data
#'
#' @param data input dataset
#' @param nboot number of bootstrap replicates
#' @return stacked dataset of all bootstrap samples
######################################################################
boot_MIS <- function(data, nboot){

boot_smps <- NULL
set.seed(12344) 

#get the number of clusters per strata
strat_samsize_boot <- data %>% 
  group_by(HV022) %>% 
  summarise(cluster_num=n_distinct(HV021)) %>%
  mutate(nsize=(cluster_num-1)*nboot)

unique_clusters <- data %>%
  select(HV021, HV022) %>%
  distinct(HV021, HV022, .keep_all = TRUE) %>%
  arrange(HV022)

#Rao Wu Bootstrap
  for(i in 1:nboot){
      for(stratum in unique(unique_clusters$HV022)){
        stratum_data <- unique_clusters %>% filter(HV022 == stratum)
        mh <- strat_samsize_boot$cluster_num[strat_samsize_boot$HV022 == stratum]
        mh_1 <- mh - 1
        
        # Sample clusters with replacement
        sampled_indices <- sample(1:nrow(stratum_data), size = mh_1, replace = TRUE)
        
        boot_temp <- stratum_data[sampled_indices, ] %>%
          mutate(
            Replicate = i,
            mh
          ) %>%
          group_by(HV021) %>% 
          mutate(NumHits = n()) %>%  #Calculate the number of hits (selections) of each unit
          ungroup()
        
        #Put all boots together  
        boot_smps <- rbind(boot_smps, boot_temp)
      }
  }



#Bring in individual-level data
boot_smps2 <- boot_smps %>% left_join(data, by = c("HV021", "HV022"), relationship = "many-to-many") %>%
  mutate(weight=HV005 * (mh / (mh - 1)) * NumHits)  #adjust weight 
#use HV005 or cluster wt?

return(boot_smps2)

}




######################################################################
#' boot_STAR
#'
#' "Normal" bootstrap for STAR data
#'
#' @param data input dataset
#' @param nboot number of bootstrap replicates
#' @return stacked dataset of all bootstrap samples
######################################################################
boot_STAR <- function(data, nboot){
  boots <- NULL
  
  for(i in 1:nboot){
    # Sample individuals with replacement
    sampled_indices <- sample(1:nrow(data), replace = TRUE)
    
    boot_temp <- data[sampled_indices, ] %>%
      mutate(Replicate = i)
    
    #Put all boots together  
    boots<- rbind(boots, boot_temp)
        
  }
  
  return(boots)
}




#do 10 bootstraps for now with imputed data (50 imps)

imps_star <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/imps_star19DEC25.csv")
imps_mis <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/imps_mis19DEC25.csv")

# Prepare data
star_alt <- read.csv("/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/star_alt2.csv")



dat <- imps_star %>% 
  left_join(star_alt, by="village") %>%
  #filter(!is.na(mrdt_chw)&!is.na(sameprob_yn_chw)&!is.na(abxtx_yn_chw)&!is.na(malariatx_yn_chw)&!is.na(sex_chw)) %>%
  rename(antimalarial=malariatx_yn_chw, careseek=sameprob_yn_chw,
         antibiotic = abxtx_yn_chw, ystar=mrdt_chw, elevation=ave_elev, age = age_chw) %>%
  mutate(sex=as.numeric(sex_chw)-1) %>%
  mutate(age_cat=ifelse(age<12,0,
                        ifelse(age<24,1,
                               ifelse(age<36,2,
                                      ifelse(age<48,3,4))))) %>%
  mutate(extval=0, y=NA, weight=1000000) %>%
  dplyr::select(ystar, antimalarial, careseek, antibiotic, sex, age, extval, y, weight, elevation, .imp, .id, -age_cat) %>%
  mutate(antimalarial=as.numeric(as.character(antimalarial)),
         antibiotic=as.numeric(as.character(antibiotic)),
         careseek=as.numeric(as.character(careseek))) %>%
  mutate(antim_antib=antimalarial*antibiotic,
         antim_care=antimalarial*careseek,
         antib_care=antibiotic*careseek)

external_dat <- imps_mis %>% 
  filter(fever==1) %>%
  rename(ystar=HML35, y=HML32, elevation=ALT_GPS) %>%
  mutate(weight = HV005,
    antimalarial=as.numeric(as.character(antimalarial)),
         antibiotic=as.numeric(as.character(antibiotic)),
         careseek=as.numeric(as.character(careseek))) %>%
  mutate(sex=as.numeric(sex)-1) %>%
  #filter(!is.na(antimalarial)&!is.na(careseek)&!is.na(llin)&!is.na(antibiotic)) %>%
  mutate(extval=1)%>%
  dplyr::select(ystar, antimalarial, careseek, antibiotic, sex, elevation, age, age_cat, extval, y, weight, .imp, .id, -age_cat, HV022, HV021, HV005) %>%
  mutate(antim_antib=antimalarial*antibiotic,
         antim_care=antimalarial*careseek,
         antib_care=antibiotic*careseek)





M <- max(imps_star$.imp)

boot_star_all <- NULL

for(i in 1:50){
  
  imps_star_i <- dat %>% filter(.imp==i)
  
  boot_star_i <- boot_STAR(imps_star_i, 200)
  
  boot_star_all <- rbind(boot_star_all, boot_star_i)
  
}


table(boot_star_all$.imp, boot_star_all$Replicate)


boot_mis_all <- NULL

for(i in 1:50){
  
  imps_mis_i <- external_dat %>% filter(.imp==i)
  
  boot_mis_i <- boot_MIS(imps_mis_i, 200)
  
  boot_mis_all <- rbind(boot_mis_all, boot_mis_i)
  
}

boot_mis_all2 <- boot_mis_all %>% select(-mh, -NumHits, -HV021, -HV022, -HV005)

table(boot_mis_all$.imp, boot_mis_all$Replicate)


stacked_boots <-rbind(boot_star_all, boot_mis_all2) 

write.csv(stacked_boots, "/nas/longleaf/home/cacassid/ondemand/data/sys/myjobs/projects/default/64/stacked_boots03JAN26.csv")















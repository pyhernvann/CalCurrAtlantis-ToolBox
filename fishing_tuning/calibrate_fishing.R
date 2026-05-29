################################################################################
################################################################################
################## Tuning fishing in Atlantis ##################################
################################################################################
################################################################################

### The following script provides the main pipeline to tune fishing in the 
# California Current Atlantis model.
# It is illustrated with a concrete tuning step previously conducted for an 
# earlier version of the model

###-----------------------------------------------------------------------------
### Required packages
library(tidyr)
library(dplyr)
library(stringr)
library(tibble)
### Define working directories
repcalibF <- "fishing_tuning/"
repglob <- "C:/Users/phernvan/Documents/CalCurrAtlantis-ToolBox/data/model_runs/"
###-----------------------------------------------------------------------------


###-------------------------------------------------------------------------###
### --------------------------Expected catch ----------------------------------
###-------------------------------------------------------------------------###

# Expected catch is the expected level of catch of each functional group per
# each fishery that we aim to reached with the "tuned" model

### Load the expected catch

expected_Y_per_fl_read <- read.csv(paste0(repcalibF, "fishing_tuning_data/", "catch_per_fisheries.csv"))

expected_Y_per_fl_read %>%
  group_by(fleet) %>%
  mutate_at(2:ncol(expected_Y_per_fl_read), function(x){ifelse(is.na(x), 0, as.numeric(x))}) %>% 
  pivot_longer(2:ncol(expected_Y_per_fl_read), values_to="catch_expec", names_to="FG") -> expected_Y_per_fl 
  

###-------------------------------------------------------------------------###
### --------------------------- Tuning Step 1 --------------------------------
###-------------------------------------------------------------------------###

###  Illustrated with  9/7/23 Fishing calibration 

###-------------------------------###
### Catch predicted by the model
###-------------------------------###

# Define the base model. This is supposed to be your current reference run

init_model <- "AtlantisCalCurrV4_S4_0210"

current_version <- paste0(repglob, init_model, "/")

### Load output of catch per fisheries

predCperF_read <- read.table(paste0(current_version, "outputFolder/",  "outputCCV4_testCatchPerFishery.txt"), header=T)
predCperF_read %>%
  filter(Time==365) %>%
  pivot_longer(3:ncol(predCperF_read), values_to="catch_pred", names_to="FG") %>%
  dplyr::select(-Time) -> predCperF

###-------------------------------###
### Compute the deviance between 
### predictions and expected values
###-------------------------------###

### Calculate ratio to observed catch

expected_Y_per_fl  %>%
  left_join(predCperF, by=c("fleet"="Fishery","FG")) %>%
  mutate(catch_pred=ifelse(is.na(catch_pred), 0, catch_pred)) %>%
  # (ratio set to 0 if no catch observed or modeled)
  mutate(ratio=ifelse((catch_expec==0|catch_pred==0), 1, catch_expec/catch_pred)) -> calc_ratios
  

###-------------------------------###
### Scale the mFC input values from
### the reference model by the ratio
###-------------------------------###

init_harvest_prm <- list.files(current_version, pattern="CalCurrentV4Harvest")

### Read the mFC and extract in a table

harvest_prm <- readLines(paste0(current_version, init_harvest_prm))

mFC_loc <- grep("^mFC_", harvest_prm)  
mFC_val <- harvest_prm[mFC_loc+1]
mFC_vec <- str_split(
  gsub("\t|   ", " ", mFC_val),
  pattern=" "
)

mFC_sp <- gsub(" ", "", gsub("[.^0-9 ]"," ", gsub("\t", "", harvest_prm[mFC_loc])))
mFC_mat <- t(sapply(
  seq(1, length(mFC_vec)),
  function(x){
    hop <- matrix(unlist(mFC_vec[x]), 1,length(unlist(mFC_vec[x])))
    #colnames(hop) <- as.vector(expected_Y_per_fl_read$fleet)
    #hop <- as.data.frame(hop)
    return(hop)
  }
))
mFC_mat <- as.tibble(mFC_mat)
colnames(mFC_mat) <- expected_Y_per_fl_read$fleet

mFC_mat %>%
  mutate(FG=mFC_sp) %>%
  dplyr::select(c("FG", colnames(mFC_mat))) %>%
  mutate(FG=gsub("mFC_", "", FG)) %>%
  pivot_longer(2:(ncol(mFC_mat)+1), values_to="mFC", names_to="fleet") -> mFC_old

mFC_old %>%
  left_join(calc_ratios, by=c("fleet","FG")) %>%
  mutate(ratio=ifelse(is.na(ratio), 0, ratio)) %>%
  mutate(mFC=as.numeric(mFC)) %>%
  mutate(mFC=mFC*ratio) %>%
  mutate(FG=paste0("mFC_", FG)) %>%
  dplyr::select(FG, fleet, mFC) %>%
  pivot_wider(names_from=fleet, values_from=mFC) %>%
  dplyr::select(c("FG", expected_Y_per_fl_read$fleet)) -> mFC_new_ready

###-------------------------------###
### Format the new mFC values as text  
### lines and save as a .prm
###-------------------------------###

mFC_for_harvest_prm <- unlist(lapply(seq(1, nrow(mFC_new_ready)),
                                FUN=function(x){
                                  
                                  valmFC <- paste(unlist(mFC_new_ready[x,2:ncol(mFC_new_ready)]), collapse="   ")
                                  
                                  namemFC <- paste(unlist(mFC_new_ready[x,1]), 54, sep="   ")
                                  
                                  return(c(namemFC, valmFC))
                                  
                                })
)


frommodel <- gsub("AtlantisCalCurrV4_S4_0", "", init_model)
tomodel <- as.character(as.numeric(frommodel) + 1) # !! Or replace by another name

write(mFC_for_harvest_prm,
      file=paste0(repcalibF, "fishing_tuning/", "mFC_calib_", frommodel, "_to_", tomodel, "_", Sys.time(),".prm"), append=F)
  

###-------------------------------------------------------------------------###
### -------------------- Running the Atlantis model ----------------------------
###-------------------------------------------------------------------------###

# Then, the mFC lines written above in a new .prm file should be used as mFC
# values for in the Harvest.prm file of a new model, run for 1 year and a few days

###-------------------------------------------------------------------------###
### --------------------------- Tuning Step 2 --------------------------------
###-------------------------------------------------------------------------###

# We start again the process presented above, but we start from the outputs of 
# the new model

###  Illustrated with  10/18/23 - Fishing calibration 

new_init_model <- paste0("AtlantisCalCurrV4_S4_0", tomodel)

current_version <- paste0(repglob, new_init_model, "/")

### Load output of catch per fisheries

predCperF_read <- read.table(paste0(current_version, "outputFolder/",  "outputCCV4_testCatchPerFishery.txt"), header=T)
predCperF_read %>%
  filter(Time==365) %>%
  pivot_longer(3:ncol(predCperF_read), values_to="catch_pred", names_to="FG") %>%
  dplyr::select(-Time) -> predCperF

###-------------------------------###
### Compute the deviance between 
### predictions and expected values
###-------------------------------###

### Calculate ratio to observed catch

expected_Y_per_fl  %>%
  left_join(predCperF, by=c("fleet"="Fishery","FG")) %>%
  mutate(catch_pred=ifelse(is.na(catch_pred), 0, catch_pred)) %>%
  # (ratio set to 0 if no catch observed or modeled)
  mutate(ratio=ifelse((catch_expec==0|catch_pred==0), 1, catch_expec/catch_pred)) -> calc_ratios

###-------------------------------###
### Scale the mFC input values from
### the reference model by the ratio
###-------------------------------###

new_init_harvest_prm <- list.files(current_version, pattern="CalCurrentV4Harvest")

### Read the mFC and extract in a table

harvest_prm <- readLines(paste0(current_version, new_init_harvest_prm))

mFC_loc <- grep("^mFC_", harvest_prm)  
mFC_val <- harvest_prm[mFC_loc+1]
mFC_vec <- str_split(
  gsub("\t|   ", " ", mFC_val),
  pattern=" "
)

mFC_sp <- gsub(" ", "", gsub("[.^0-9 ]"," ", gsub("\t", "", harvest_prm[mFC_loc])))
mFC_mat <- t(sapply(
  seq(1, length(mFC_vec)),
  function(x){
    hop <- matrix(unlist(mFC_vec[x]), 1,length(unlist(mFC_vec[x])))
    #colnames(hop) <- as.vector(expected_Y_per_fl_read$fleet)
    #hop <- as.data.frame(hop)
    return(hop)
  }
))
mFC_mat <- as.tibble(mFC_mat)
colnames(mFC_mat) <- expected_Y_per_fl_read$fleet

mFC_mat %>%
  mutate(FG=mFC_sp) %>%
  dplyr::select(c("FG", colnames(mFC_mat))) %>%
  mutate(FG=gsub("mFC_", "", FG)) %>%
  pivot_longer(2:(ncol(mFC_mat)+1), values_to="mFC", names_to="fleet") -> mFC_old

mFC_old %>%
  left_join(calc_ratios, by=c("fleet","FG")) %>%
  mutate(ratio=ifelse(is.na(ratio), 0, ratio)) %>%
  mutate(mFC=as.numeric(mFC)) %>%
  mutate(mFC=mFC*ratio) %>%
  mutate(FG=paste0("mFC_", FG)) %>%
  dplyr::select(FG, fleet, mFC) %>%
  pivot_wider(names_from=fleet, values_from=mFC) %>%
  dplyr::select(c("FG", expected_Y_per_fl_read$fleet)) -> mFC_new_ready

###-------------------------------###
### Format the new mFC values as text  
### lines and save as a .prm
###-------------------------------###

mFC_for_harvest_prm <- unlist(lapply(seq(1, nrow(mFC_new_ready)),
                                     FUN=function(x){
                                       
                                       valmFC <- paste(unlist(mFC_new_ready[x,2:ncol(mFC_new_ready)]), collapse="   ")
                                       
                                       namemFC <- paste(unlist(mFC_new_ready[x,1]), 54, sep="   ")
                                       
                                       return(c(namemFC, valmFC))
                                       
                                     })
)

frommodel <- gsub("AtlantisCalCurrV4_S4_0", "", new_init_model)
tomodel <- as.character(as.numeric(frommodel) + 1) # !! Or replace by another name

write(mFC_for_harvest_prm,
      file=paste0(repcalibF, "fishing_tuning/", "mFC_calib_", frommodel, "_to_", tomodel, "_", Sys.time(),".prm"), append=F)

###-------------------------------------------------------------------------###
### --------------------------- ETC. ETC. ETC.? --------------------------------
###-------------------------------------------------------------------------###

# As long as divergences are important between the predicted catch and expected
# catch, the procedure needs to be reiterated


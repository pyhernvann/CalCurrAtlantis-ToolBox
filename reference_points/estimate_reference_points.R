################################################################################
################################################################################
################## Estimate reference points in Atlantis #######################
################################################################################
################################################################################

### The following script provides the main pipeline to estimate reference points 
# in the California Current Atlantis model, with application to CPS
# It consists of first generating mFC vectors exploring a range of fishing 
# mortality to explore, and then earlier version of the model

###-----------------------------------------------------------------------------
### Required packages
library(tidyr)
library(dplyr)
library(stringr)
library(tibble)
### Define working directories
repcalibF <- "fishing_tuning/"
reprefpt <- "reference_points/"
repglob <- "C:/Users/phernvan/Documents/CalCurrAtlantis-ToolBox/data/model_runs/"
###-----------------------------------------------------------------------------

###-------------------------------------------------------------------------###
### ------------------------ Generate mFC ranges ------------------------------
###-------------------------------------------------------------------------###

# We generate the fishing mortality ranges to explore by scaling up
#or down the mFC that have been calibrated through the fishing tuning step

# Define the base model. This is supposed to be your current reference run


tuned_model <- "AtlantisCalCurrV4_S4_0211" # Replace here with your latest version!!!

current_version <- paste0(repglob, tuned_model, "/")

###-------------------------------###
### read the realized Harvest rates
### in the tuned model
###-------------------------------###

B_init <- list.files(path = current_version, pattern = "outputCCV4_testBiomIndx", recursive = TRUE, full.names = T) %>%
  read.table(header=T) %>%
  filter(Time==0) %>%
  pivot_longer(cols=-1, names_to="FG", values_to="B") %>%
  filter(!grepl("Rel|HabitCover", FG)) %>%
  select(-Time)

Y_init <- list.files(path = current_version, pattern = "outputCCV4_testCatch.txt", recursive = TRUE, full.names = T) %>%
  read.table(header=T) %>%
  filter(Time==365) %>%
  pivot_longer(cols=-1, names_to="FG", values_to="Y") %>%
  filter(!grepl("TsAct", FG)) %>%
  select(-Time)

HR_init <- B_init %>%
  left_join(Y_init, by="FG") %>%
  mutate(HR=Y/B) %>%
  select(FG, HR)


###-------------------------------###
### Scale the mFC input values from
### the tuned model by realized HR
### and by target Harvest Rate for
### simulations
###-------------------------------###

tuned_harvest_prm <- list.files(current_version, pattern="CalCurrentV4Harvest")

# Retrieving fleet infos

expected_Y_per_fl_read <- read.csv(paste0(repcalibF, "fishing_tuning_data/", "catch_per_fisheries.csv"))

### Read the mFC and extract in a table

harvest_prm <- readLines(paste0(current_version, tuned_harvest_prm))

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
    return(hop)
  }
))

mFC_mat <- as.tibble(mFC_mat)
colnames(mFC_mat) <- expected_Y_per_fl_read$fleet

mFC_mat %>%
  mutate(FG=mFC_sp) %>%
  dplyr::select(c("FG", colnames(mFC_mat))) %>%
  mutate(FG=gsub("mFC_", "", FG)) %>%
  pivot_longer(2:(ncol(mFC_mat)+1), values_to="mFC", names_to="fleet") -> mFC_tuned


### Define the range of Species for which Reference points are to be estimated

focus_sp <- c("SAR", "ANC", "MSQ", "HER", "FPL", "FPS", "JAC")

### Define the range of Harvest Rates to cover

my_HR_range <- seq(0, 1, by=0.05)

for (mult in my_HR_range){
  
  mFC_tuned %>%
    left_join(HR_init, by=c("FG")) %>%
    # We compute the scalar that is used to cover the range of desired HR
    # It uses the observed HR and the target HR
    mutate(ratio=ifelse(FG %in% focus_sp, as.numeric(mult)/HR, 1)) %>%
    mutate(mFC=as.numeric(mFC)) %>%
    mutate(mFC=mFC*ratio) %>%
    mutate(FG=paste0("mFC_", FG)) %>%
    dplyr::select(FG, fleet, mFC) %>%
    pivot_wider(names_from=fleet, values_from=mFC) %>%
    dplyr::select(c("FG", expected_Y_per_fl_read$fleet)) -> mFC_new_for_range
  
  mFC_for_harvest_prm <- unlist(lapply(seq(1, nrow(mFC_new_for_range)),
                                       FUN=function(x){
                                         
                                         valmFC <- paste(unlist(mFC_new_for_range[x,2:ncol(mFC_new_for_range)]), collapse="   ")
                                         
                                         namemFC <- paste(unlist(mFC_new_for_range[x,1]), 54, sep="   ")
                                         
                                         return(c(namemFC, valmFC))
                                         
                                       })
  )

  write(mFC_for_harvest_prm,
        file=paste0(reprefpt, "mFC_vector_ranges/", "mFC_range_for_refpt_HR=", mult, "_from_run", gsub("AtlantisCalCurrV4_","", tuned_model), ".prm"), append=F)

}






################################################################################
################################################################################
################## Assembling mFC for simulations at Fmsy ######################
################################################################################
################################################################################

### The following script provides the main pipeline to collect the outputs of 
# the models run to estimate the reference points in the California Current
# Atlantis model. Based on the user-specified selection of reference HR matching
# Fmsy, the script then selects the corresponding mFC vector for each species of
# interest to finally assemble the mFC chunk that needs to be pasted in the 
# Harvest.prm file to be used in the Fmsy simulations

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
reprangeHRout <- "data/model_runs/ref_points_explo_outputs/"

###-------------------------------------------------------------------------###
### ------------- Collect outputs of the HR range explorations -----------------
###-------------------------------------------------------------------------###

# Identify the HR range simulations available

HR_range_out <- list.files(path = reprangeHRout, pattern = "HR", recursive = F, full.names = T)

my_HR_range <- HR_range_out %>%  
  str_subset("HR") %>%
  str_extract("HR.*")

# Retrieving fleet infos (calls a file used during the F tuning procedure)

repcalibF <- "fishing_tuning/"
expected_Y_per_fl_read <- read.csv(paste0(repcalibF, "fishing_tuning_data/", "catch_per_fisheries.csv"))

# Extract all mFC info for the entire mFC range

mFC_mat_HRrange <- bind_rows(lapply(
  
  my_HR_range,
  
  function(x){
    
    HR_out <- HR_range_out[endsWith(HR_range_out, x)]
    
    HR_out_harvest_prm <- list.files(path = HR_out, pattern = "Harvest", recursive = F, full.names = T)
    
    harvest_prm <- readLines(HR_out_harvest_prm)
    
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
    
    #hop <- matrix(unlist(mFC_vec[x]), 1,length(unlist(mFC_vec[x])))
    #return(hop)
    
    mFC_mat <- as.tibble(mFC_mat)
    colnames(mFC_mat) <- expected_Y_per_fl_read$fleet
    
    mFC_mat %>%
      mutate(FG=mFC_sp) %>%
      dplyr::select(c("FG", colnames(mFC_mat))) %>%
      mutate(FG=gsub("mFC_", "", FG)) %>%
      pivot_longer(2:(ncol(mFC_mat)+1), values_to="mFC", names_to="fleet") %>%
      mutate(range_sim=x )-> mFC_range_sim

    mFC_range_sim
    
  }
)
)

###-------------------------------------------------------------------------###
### ----------------- Define the mFC vecors at Fmsy ---------------------------
###-------------------------------------------------------------------------###

###-------------------------------###
### Select the mFC used for the
### HR range and matching the 
### identified HRmsy
###-------------------------------###

### Define the range of Species for which Reference points are to be estimated

focus_sp <- c("SAR", "ANC", "MSQ", "HER", "FPL", "FPS", "JAC")

### Load the Fmsy reference points identified by the modeler from the outputs
# of the model runs exploring the HR range

msy_HR <- read.csv2("reference_points/estimated_ref_points.csv")

msy_HR %>%
  filter(FG %in% focus_sp) %>%
  left_join(mFC_mat_HRrange, by=c("FG", "sim_batch_HR"="range_sim")) %>%
  dplyr::select(FG, fleet, mFC) -> mFC_msy
  

###-------------------------------###
### Combining with the mFC vectors
### of the tuned model for other 
### species
###-------------------------------###

### Combining with the mFC vector for other functional groups, based on the
# fishing tuned model

# This step requires to load the tuned model files

###final_tuned_model <- *****
###tuned_harvest_prm <- list.files(current_version, pattern="CalCurrentV4Harvest")

### Read the mFC and extract in a table

#harvest_prm <- readLines(paste0(final_tuned_version, tuned_harvest_prm))

# WARNING : @ROBERT AND @ISAAC we should have the files of the tuned model
# somewhere, but I instead use one of the models you provided me, knowing that
# the species that are not our CPS of interest have their mFC that are directly 
# taken from the tuned model
x<- "HR0.1"
harvest_prm <- readLines(list.files(path = HR_range_out[endsWith(HR_range_out, x)], pattern = "Harvest", recursive = F, full.names = T))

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

### Merging the tuned mFC vectors and the CPS mFC vectors matching HRmsy
  
mFC_tuned %>%
  filter(!FG %in% focus_sp) %>%
  bind_rows(mFC_msy) -> mFC_for_HCR_sim
  
###-------------------------------------------------------------------------###
### ----------------- Format back into .prm file -----------------------------
###-------------------------------------------------------------------------###
  
mFC_for_HCR_sim %>%
  dplyr::select(FG, fleet, mFC) %>%
  pivot_wider(names_from=fleet, values_from=mFC) %>%
  dplyr::select(c("FG", expected_Y_per_fl_read$fleet)) -> mFC_new_for_HCR_sim

mFC_for_harvest_prm_HCR_sim <- unlist(lapply(seq(1, nrow(mFC_new_for_HCR_sim)),
                                     FUN=function(x){
                                       
                                       valmFC <- paste(unlist(mFC_new_for_HCR_sim[x,2:ncol(mFC_new_for_HCR_sim)]), collapse="   ")
                                       
                                       namemFC <- paste(unlist(mFC_new_for_HCR_sim[x,1]), 54, sep="   ")
                                       
                                       return(c(namemFC, valmFC))
                                       
                                     })
)

write(mFC_for_harvest_prm_HCR_sim,
      file=paste0(reprefpt, "final_mFC_for_simu/", "mFC_CPS_HRmsy_for_refpt_HR_", Sys.Date(), ".prm"), append=F)

###-------------------------------------------------------------------------###
### ----- Preparing the other sections of the Harvest.prm file ----------------
###-------------------------------------------------------------------------###  

###-------------------------------###
### Fref = reference point used for 
### the HCRs
###-------------------------------###

### Fref needs to be updated for the species of interest. As we initialize the 
# spin-up period under Fmsy conditions, we can use the mFC vectors defined above
# to compute Fref
  
Fref_for_HCR <- mFC_msy %>%
  group_by(FG) %>%
  summarize(maxmFC=max(as.numeric(mFC), na.rm=T)) %>%
  mutate(Fref_update=-log(1-maxmFC)*365) %>%
  dplyr::select(FG,Fref_update)

###-------------------------------###
### estB0 = reference point used for 
### the HCRs
###-------------------------------###

### Copy the functions and data from the main Atlantis CalCurr working repo
#### !!!!!!!!!!!
#### @ROBERT AND @ISAAC, HERE YOU SPECIFY THE FOLDER THAT YOU USE WHEN YOU WORK
#### ON HCR OUTPUTS, THAT SHOULD CONTAIN THE FUNCTIONS TAKEN FROM THE GITHUB
#### REPOSITORY PREVIOUSLY SHARED

atlantis_fun_rep <- "C:/Users/phernvan/Documents/FutureSeas_Atlantis_MSE/"

if(!dir.exists("data")){dir.create("data")}
datatocopy <- list.files(paste0(atlantis_fun_rep, "data"), recursive=T, full.names=T)
datatocopy <- datatocopy[!grepl("AtlantisCalCurr", datatocopy)]
for (i in dirname(datatocopy)){
  if(!dir.exists(gsub(atlantis_fun_rep, "", i))){dir.create(gsub(atlantis_fun_rep, "", i))}
}
file.copy(from=datatocopy, to=gsub(atlantis_fun_rep, "", datatocopy), overwrite = TRUE)

atlantis_fun <- list.files(paste0(atlantis_fun_rep, "R/fun"), full.names = T)
for (i in atlantis_fun){
source(i)
}

# Collecting info on functional groups from the Group.csv input file
grp_info <- read.csv(list.files(atlantis_fun_rep, pattern = "CalCurrentV4Groups_May2023.csv", recursive = TRUE, full.names=T)[1])
# Collecting info on fleets from the Fisheries.csv input file
fleet_info <- read.csv(list.files(atlantis_fun_rep, pattern = "CalCurrentV4Fisheries.csv", recursive = TRUE, full.names=T)[1])


### Extract the predicted biomass

repsc <- "reference_points/ref_points_explo_outputs/"
allsimu <- "AtlantisCalCurrV4_0516_HR0"
mainrep <- reprangeHRout
len_spinup <- 0
run_charac <- data.frame(run_name=allsimu, blank=0)

biomass_allsc <- load_Atlantis_biomass(models = allsimu, ref_grp = grp_info, spinup = len_spinup)

### This is me doing stupid things since it's HR=0 scenario
catch_allsc <- load_Atlantis_catch(models = allsimu, ref_grp = grp_info, spinup = len_spinup)
# Merging
biomass_allsc %>%
  left_join(catch_allsc[, c("FG","Y", "Year")]) -> annual_out_allsc
annual_out_allsc %>%
  mutate(HR=ifelse(is.na(Y),0,Y/B)) %>%
  pivot_longer(cols=c("B","Y","HR")) %>%
  filter(FG %in% focus_sp) %>%
  ggplot(aes(x=Year, y=value)) +
    geom_line() +
    facet_grid(name~FG, scale="free_y")
###

# We need to base the estBo on the dynamics after a given spinup
# I suggest here to compute the estB0 as the average biomass after 2035

start_per_for_B0 <- 2035 
end_per_for_B0 <- Inf

estB0_for_HCR <- biomass_allsc %>%
  filter(FG %in% focus_sp) %>%
  filter(Year >=start_per_for_B0,
         Year<end_per_for_B0) %>%
  group_by(FG) %>%
  summarize(estB0_update=mean(B, na.rm=T)) ### Remember that estB0 is in tones

###-------------------------------###
### Reformating for .prm
###-------------------------------###


# Fref

Fref_loc <- grep("^Fref ", harvest_prm)  
Fref_val <- harvest_prm[Fref_loc+1]
Fref_vec <- str_split(
  gsub("\t|   ", " ", Fref_val),
  pattern=" "
) %>% unlist()

Fref_sp <- grp_info %>%
  filter(IsFished==1) %>%
  dplyr::select(GroupType) %>%
  unlist() %>%
  c()

names(Fref_sp) <- NULL

bind_cols("FG"=Fref_sp, "Fref"=Fref_vec) %>%
  left_join(Fref_for_HCR, by="FG") %>%
  mutate(Fref_new=ifelse(FG %in% focus_sp, Fref_update, Fref)) %>% 
  dplyr::select(FG, Fref_new) %>%
  dplyr::rename(Fref=Fref_new) %>%
  dplyr::select(Fref) %>%
  unlist() %>%
  c() -> Fref_vec_for_prm
names(Fref_vec_for_prm) <- NULL

final_Frefline <- c(harvest_prm[Fref_loc-1],
                    harvest_prm[Fref_loc],
paste(Fref_vec_for_prm, collapse="   ")
)

write(final_Frefline,
      file=paste0(reprefpt, "final_mFC_for_simu/", "Fref_vec_", Sys.Date(), ".prm"), append=F)


# estB0

estBo_loc <- grep("^estBo ", harvest_prm)  
estBo_val <- harvest_prm[estBo_loc+1]
estBo_vec <- str_split(
  gsub("\t|   ", " ", estBo_val),
  pattern=" "
) %>% unlist()

estBo_sp <- grp_info %>%
  dplyr::select(GroupType) %>%
  unlist() %>%
  c()
names(estBo_sp) <- NULL

bind_cols("FG"=estBo_sp, "estBo"=estBo_vec) %>%
  left_join(estB0_for_HCR, by="FG") %>%
  mutate(estBo_new=ifelse(FG %in% focus_sp, estB0_update, estBo)) %>% 
  dplyr::select(FG, estBo_new) %>%
  dplyr::rename(estBo=estBo_new) %>%
  dplyr::select(estBo) %>%
  unlist() %>%
  c() -> estBo_vec_for_prm
names(estBo_vec_for_prm) <- NULL

final_estBoline <- c(harvest_prm[estBo_loc-1],
                     harvest_prm[estBo_loc],
                    paste(estBo_vec_for_prm, collapse="   ")
)

write(final_estBoline,
      file=paste0(reprefpt, "final_mFC_for_simu/", "estBo_vec_", Sys.Date(), ".prm"), append=F)





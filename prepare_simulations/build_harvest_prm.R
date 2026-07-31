################################################################################
################################################################################
############# Generating the Harvest.prm files for alternative #################
######## management rules within an ensemble of Atlantis simulations ##########
################################################################################
################################################################################

### The following script provides the main pipeline to write harvest.prm files
# for a set of simulations using as a basis a harvest.prm file of 


###-----------------------------------------------------------------------------
### Base material

### Required packages
library(tidyr)
library(dplyr)
library(stringr)
library(tibble)

# Loading and functions data and functions from the Atlantis MSE repo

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

impacted_grp <- grp_info$GroupType[which(grp_info$IsImpacted==1)]
fleetsID <- fleet_info$Code



################################################################################
########### Reference Harvest.prm for constant F simulations
################################################################################

### This script aims to prepare harvest.prm for a diversity of simulations 
#files from a mother harvest prm. This ensure the harvest.prm files inherits most
#parameters and modify only the required ones.
# This could help generate a great number of simulations harvest.prm files for 
#extensive simulation plans

# Define the reference harvest prm file, copy it, and store it locally

reprefharvest <- "data/reference_prm/"

ref_run_prm <- "data/model_runs/ref_points_explo_outputs/AtlantisCalCurrV4_0517/"

harvesttocopy <- grep("prm|xml", list.files(ref_run_prm, pattern="Harvest|management", recursive=T, full.names=T), value=T)

file.copy(from=harvesttocopy, to=paste0("data/reference_prm/", gsub(paste0(ref_run_prm, "|", "outputFolder/"), "", harvesttocopy)), overwrite = TRUE)

managexml <- readLines(paste0(path = reprefharvest, pattern = "outputCCV4_test_management.xml"))
harvestxml <- readLines(grep("xml", list.files(reprefharvest, pattern="Harvest", full.names=T), value=T))

harvestprm <- readLines(grep("Harvest", list.files(reprefharvest, pattern="prm", full.names=T), value=T))

rep_prm_out <- "prepare_simulations/formatted_prm/"

#################################################
########### MSY management
#################################################

### In the previous steps first steps of model development, we conducted a
# fishing tuning procedure consisting of mFC calibrations.
### Then, prior fishing scenario simulations, reference points of the functional
# groups have been estimated.
# From all this framework, we inherit one mFC vector and one Fref value for all
# functional groups that is fished, and a estBo value for each functional group 

# Here, we use the calibrated .prm formated files containing the mFC vectors 
#matching Fmsy for CPS and calibrated mFC for other groups 

# We define our new prm file from the reference one
harvestprm_msy <- harvestprm

cps_msy_mFC <- readLines("reference_points/final_mFC_for_simu/mFC_CPS_HRmsy_for_refpt_HR_2026-07-18.prm")
Fref_vec <- readLines("reference_points/final_mFC_for_simu/Fref_vec_2026-07-19.prm")
estBo_vec  <- readLines("reference_points/final_mFC_for_simu/estBo_vec_2026-07-19.prm")

### Here, I generate the Harvest.prm files using 2 main functions, called in 
# R/fun/modify_prm.R
source("R/fun/modify_prm.R")

# - replace_chunk_prm: changes pieces of the prm file and replace it with chunks
# of prm files already formatted separately
# It works for mFC, Fref, and estBo

# - change_val_prm: changes a single or several values of the prm file based on 
# provided argument values


# mFC
harvestprm_msy <- replace_chunk_prm(prm_lines=harvestprm_msy,
                  parameter="mFC",
                  replace_by=cps_msy_mFC)
# estB0
harvestprm_msy <- replace_chunk_prm(prm_lines=harvestprm_msy,
                                    parameter="Fref",
                                    replace_by=Fref_vec)
#Fref
harvestprm_msy <- replace_chunk_prm(prm_lines=harvestprm_msy,
                                    parameter="estBo",
                                    replace_by=estBo_vec)

### Ensure no HCR are turned on
# tier
# Here we set the tierXXX of all groups to 0
harvestprm_msy <- change_val_prm(prm_lines=harvestprm_msy,
                                 parameter="tier",
                                 new_val=0,
                                 forFG=unique(grp_info$GroupType),
                                 tabfg=grp_info)

### !!!! Be careful, this new functions that I designed doesn't mean one can 
# define harvest.prm files without checking afterwards how they look

write(harvestprm_msy,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_Fmsy_for_CPS", ".prm"), append=F)

#################################################
########### Simple HCR(s) 
#################################################

# Here we work from the MSY harvest prm file above and just turn on and
# parameterize the HCR for SAR and ANC

harvestprm_HCR <- harvestprm_msy

# tier
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="tier",
                                 new_val=1,
                                 forFG=c("ANC","SAR"),
                                 tabfg=grp_info)
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="whichref",
                                 new_val=1)

# HCR parameters
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="targ_refA",
                                 new_val=0.8)
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="targ_refB",
                                 new_val=0.8)
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="lim_ref",
                                 new_val=0.15)

# % of F allowed when fishing reopens after a closure
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="Frestart_scalar",
                                 new_val=0.1)

# Turn off the guilds
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="DoSumBiomForHCR",
                                 new_val=0)


# Define when the HCR are implemented
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="start_manage",
                                 new_val=5475)
harvestprm_HCR <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="reinit_pop_day",
                                 new_val=5475)

write(harvestprm_HCR,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_base_HCR", ".prm"), append=F)

#################################################
########### Tier species-based HCR
#################################################

# For the tier-species dependent runs, we can start from 
# the HCR harvest file, and add the parameters on tier-sp dependency

harvestprm_HCRprey <- harvestprm_HCRpred <- harvestprm_HCR

#------------ Prey Based
# Change the tier option
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="tier",
                                     new_val=7,
                                     forFG=c("ANC","SAR"),
                                     tabfg=grp_info)

# Define the tier species
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="flagendangered",
                                     new_val=1)
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="SP_Concern",
                                     forFG="ZL",
                                     new_val="1",
                                     new_val_othFG="0",
                                     tabfg=grp_info)

# Set up the F reduction and the B threshold of the tier-species under which it's 
#triggered
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="FC_restrict",
                                     new_val="0.4")
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="FC_thresh",
                                     forFG="ZL",
                                     new_val="1",
                                     new_val_othFG="0",
                                     tabfg=grp_info)

# Identify the groups to which the tier-species F reduction is applied
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="co_sp",
                                     option="tier_sp",
                                     forFG="ZL",
                                     new_val=c("ANC","SAR"),
                                     new_val_othFG="-1",
                                     tabfg=grp_info)
harvestprm_HCRprey <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="max_co_sp",
                                     new_val=6)


write(harvestprm_HCRprey,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_HCR_prey_ZL", ".prm"), append=F) 

#------------ Predator Based
# here we can simply update the concerned functional group info
harvestprm_HCRpred <- change_val_prm(prm_lines=harvestprm_HCRprey,
                                     parameter="SP_Concern",
                                     forFG="BP",
                                     new_val="1",
                                     new_val_othFG="0",
                                     tabfg=grp_info)
harvestprm_HCRpred <- change_val_prm(prm_lines=harvestprm_HCRpred,
                                     parameter="FC_thresh",
                                     new_val="1",
                                     forFG="BP",
                                     new_val_othFG="0",
                                     tabfg=grp_info)
harvestprm_HCRpred <- change_val_prm(prm_lines=harvestprm_HCRpred, 
                                     parameter="co_sp",
                                     option="tier_sp",
                                     forFG="BP",
                                     new_val=c("ANC","SAR"),
                                     new_val_othFG="-1",
                                     tabfg=grp_info)

write(harvestprm_HCRpred,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_HCR_prey_BP", ".prm"), append=F) 


#################################################
########### Guild-based HCR
#################################################


harvestprm_HCRguild1 <- harvestprm_HCRguild2 <- harvestprm_HCR

#------------ Guild (ANC+SAR)

# Turn on the guilds
harvestprm_HCRguild1 <- change_val_prm(prm_lines=harvestprm_HCR,
                                 parameter="DoSumBiomForHCR",
                                 new_val=1)

# Change the esBo so that it equals the sum of the guild species estBo
estBo_vec_guild1 <- estBo_vec
guildsp <- c("ANC","SAR")
guildrk <- which(grp_info$GroupType %in% guildsp)
estBoval <- unlist(str_split(estBo_vec[3], "   "))
sumBguild <- sum(as.numeric(estBoval[guildrk]))
estBoval[guildrk] <- sumBguild
estBo_vec_guild1[3] <- paste0(c(estBoval), collapse="   ")

harvestprm_HCRguild1 <- replace_chunk_prm(prm_lines=harvestprm_HCRguild1,
                                    parameter="estBo",
                                    replace_by=estBo_vec_guild1)

# Define the cospecies
harvestprm_HCRguild1  <- change_val_prm(prm_lines=harvestprm_HCRguild1, 
                                     parameter="co_sp",
                                     option="guild",
                                     forFG=c("ANC","SAR"),
                                     new_val_othFG="-1",
                                     tabfg=grp_info)

write(harvestprm_HCRguild1,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_HCR_guild_ANCSAR", ".prm"), append=F) 

#------------ Guild (CPS)

# Turn on the guilds
harvestprm_HCRguild2 <- change_val_prm(prm_lines=harvestprm_HCR,
                                       parameter="DoSumBiomForHCR",
                                       new_val=1)

# Change list of tier species
harvestprm_HCRguild2 <- change_val_prm(prm_lines=harvestprm_HCRguild2,
                                 parameter="tier",
                                 new_val=1,
                                 forFG=c("ANC","SAR", "JAC", "FPL", "MSQ"),
                                 tabfg=grp_info)

# Change the esBo so that it equals the sum of the guild species estBo
# Change the esBo so that it equals the sum of the guild species estBo
estBo_vec_guild2 <- estBo_vec
guildsp <- c("ANC","SAR", "JAC", "FPL", "MSQ")
guildrk <- which(grp_info$GroupType %in% guildsp)
estBoval <- unlist(str_split(estBo_vec[3], "   "))
sumBguild <- sum(as.numeric(estBoval[guildrk]))
estBoval[guildrk] <- sumBguild
estBo_vec_guild2[3] <- paste0(c(estBoval), collapse="   ")

harvestprm_HCRguild2 <- replace_chunk_prm(prm_lines=harvestprm_HCRguild2,
                                          parameter="estBo",
                                          replace_by=estBo_vec_guild2)

# Define the cospecies
harvestprm_HCRguild2  <- change_val_prm(prm_lines=harvestprm_HCRguild2, 
                                        parameter="co_sp",
                                        option="guild",
                                        forFG=c("ANC","SAR", "JAC", "FPL", "MSQ"),
                                        new_val_othFG="-1",
                                        tabfg=grp_info)

write(harvestprm_HCRguild2,
      file=paste0(rep_prm_out, "CalCurrentV4Harvest_HCR_guild_CPS", ".prm"), append=F) 

################################################################################


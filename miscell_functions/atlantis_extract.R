#########################################################
##### Functions for HCRs
#########################################################

grps <- readRDS("data/key.RDS")

###### Load Atlantis outputs from .nc files ----

load_Atlantis_out_nc <- function(models){
  
  #grps <- readRDS(grps, file="C:/Users/pyher/Documents/FutureSeas_Atlantis_MSE/data/key.RDS")
  #grps <- readRDS("data/key.RDS")
  
  bind_rows(
    lapply(models,
           
           function(x){
             
             fl <- list.files(paste0(mainrep, x), pattern="CalCurrentV3_utm_testvertmix.bgm", full.names = T, recursive=T)
             fl <- fl[-grep("output", fl)]
             # load the file
             bgm <- read_bgm(fl)
             # names(bgm)
             emocc_sf <- box_sf(bgm)
             #st_crs(emocc_sf) <- st_crs(attr(emocc_sf$geometry, "crs")$proj)
             coaststates <- ne_countries(continent="North America",returnclass = 'sf') %>% 
               filter(name %in% c('Canada','United States','Mexico'))
             
             #grp_info <- read_csv(here::here(dir_input,'CalCurrentV4Groups.csv'))
             grp_info <- readr::read_csv(grep(".csv", list.files(paste0(mainrep, x), pattern="CalCurrentV4Groups", full.names = T, recursive = TRUE), value=T)[1])
             
             # set up a functional group types table
             #vertebrate_groups <- grp_info %>%
             vertebrate_groups <- grps %>%
               filter(GroupType%in%c("FISH","SHARK","BIRD","MAMMAL")) %>%
               mutate(BiomassType="vertebrate")
             
             plankton_groups <- grps %>%#grp_info %>%
               filter(GroupType %in% c("PWN",'CEP','LG_ZOO','MED_ZOO','SM_ZOO','LG_PHY','SM_PHY')) %>% 
               mutate(BiomassType="plankton")
             
             bottom_groups <- grps %>%#grp_info %>%
               filter(GroupType %in% c("MOB_EP_OTHER",'SED_EP_FF','SED_EP_OTHER','SEAGRASS','PHYTOBEN')) %>% 
               mutate(BiomassType="2D")
             
             other_groups <- grps %>%#grp_info %>%
               filter(GroupType %in% c("LG_INF","MICROPHTYBENTHOS","SED_BACT","PL_BACT","SM_INF","CARRION","LAB_DET","REF_DET")) %>% 
               mutate(BiomassType="other")
             
             biomass_groups <- bind_rows(vertebrate_groups,plankton_groups,bottom_groups,other_groups)
             grps <- grps %>% left_join(biomass_groups)
             
             #out_fl <- here::here(paste0(mainrep, run_charac$run_name), "outputFolder", "outputCCV4_test.nc")
             out_fl <- list.files(paste0(mainrep, x), pattern="outputCCV4_test.nc", full.names = T, recursive=TRUE)
             out <- tidync(out_fl)
             this.nc <- ncdf4::nc_open(out_fl)
             
             # volumes
             volumes <- out %>% hyper_filter(t=t==0) %>% hyper_tibble(select_var="volume") #%>% dplyr::select(-t)
             
             # time dimension
             ts <- ncdf4::ncvar_get(this.nc,varid = "t") %>% as.numeric()
             tyrs <- ts/(60*60*24*365)
             areas <- volumes %>% filter(z==max(z)) %>% dplyr::select(b,volume) %>% rename(area=volume)
             
             fg_dimensions <- hyper_grids(out) %>% 
               pluck("grid") %>% 
               purrr::map_df(function(x){
                 out %>%
                   activate(x) %>%
                   hyper_vars() %>% 
                   mutate(grd=x)
               })
             
             verts <- grps %>% filter(GroupType%in%c("FISH","SHARK","BIRD","MAMMAL")) %>% pluck('Name')
             
             verts_nage <- verts_wage <- c()
             
             for (vert in verts){
               outweight <- wage_timeseries(vert, this.nc, out)
               verts_wage <- bind_rows(verts_wage, outweight)
               outnumb <- nage_timeseries(vert, this.nc, out)
               verts_nage <- bind_rows(verts_nage, outnumb)
             }
             
             #verts_wage <- bind_rows(purrr::map(verts, ~ wage_timeseries(.)))
             #hop <- verts_wage %>% filter(Code=="SAR", t==40.2, age==1)
             #verts_nage <- bind_rows(purrr::map(verts, ~ nage_timeseries(.)))
             
             verts_wage %>%
               bind_rows(verts_nage) %>%
               dplyr::rename("FG"="Code") %>%
               mutate(Year=2013+trunc(t)) %>%
               mutate(simu=x) %>%
               left_join(run_charac, by=c("simu"="run_name")) -> out_nc
             print(x)
             return(out_nc)
             #print(hop)
             
           }
           
    )
  )
  
  
  
}

###### Load Atlantis weight-at-age info ----

wage_timeseries <- function(fg, this.nc, out){
  
  # get the attributes associated with each functional group
  fg_atts <- grps %>% filter(Name==fg)
  
  if(fg_atts$BiomassType!="vertebrate") stop("weight at age only for vertebrates.")
  
  #Extract from the output .nc file the appropriate reserve N time series variables
  resN_vars <- hyper_vars(out) %>% # all variables in the .nc file active grid
    filter(grepl("_ResN",name)) %>% # filter for abundance variables
    filter(grepl(fg,name)) # filter for specific functional group
  
  # time dimension
  ts <- ncdf4::ncvar_get(this.nc,varid = "t") %>% as.numeric()
  tyrs <- ts/(60*60*24*365)
  
  if(nrow(resN_vars)!=0){
    # 
    # # Actually pull the data from the .nc
    # resN1 <- out %>% hyper_tibble(select_var=resN_vars$name)
    resN1 <- purrr::map(resN_vars$name,ncdf4::ncvar_get, nc=this.nc) %>% 
      lapply(na_if,y=0) %>% 
      purrr::map(apply,MARGIN=3,FUN=mean,na.rm=T) %>% # mean reserve N by time
      bind_cols() %>% 
      suppressMessages() %>% 
      set_names(resN_vars$name)%>% 
      mutate(t=tyrs[seq(1, n())])
    resN2 <- resN1 %>%
      pivot_longer(cols = contains(fg_atts$Name),names_to = 'age_group',values_to = 'resN') %>%
      mutate(age=parse_number(age_group)) %>% 
      mutate(weight=resN*20*5.7*(3.65/2.65)/1000000) %>%   # convert ResN to weight/individual
      dplyr::filter(t>0)
    
    resN2 %>%
      dplyr::select(-resN) %>%
      mutate(variable="weight") %>%
      dplyr::rename("values"="weight") %>%
      mutate(age_group=gsub(paste0(seq(1, 10) , collapse="|"), "", gsub("_ResN", "", age_group))) %>%
      left_join(grps[, c("Code", "Name", "LongName")], by=c("age_group"="Name"))-> resN2
    
    return(resN2)
    
  }
  
}

nage_timeseries <- function(fg, this.nc, out){
  # get the attributes associated with each functional group
  fg_atts <- grps %>% filter(Name==fg)
  
  #Extract from the output .nc file the appropriate time series variables
  abun_vars <- hyper_vars(out) %>% # all variables in the .nc file active grid
    filter(grepl("_Nums",name)) %>% # filter for abundance variables
    filter(grepl(fg,name)) # filter for specific functional group
  
  # time dimension
  ts <- ncdf4::ncvar_get(this.nc,varid = "t") %>% as.numeric()
  tyrs <- ts/(60*60*24*365)
  
  if(nrow(abun_vars)!=0){
    
    # Actually pull the data from the .nc
    abun1 <- purrr::map(abun_vars$name,ncdf4::ncvar_get,nc=this.nc) %>% 
      purrr::map(apply,MARGIN=3,FUN=sum) %>% 
      bind_cols() %>% 
      suppressMessages() %>% 
      set_names(abun_vars$name) %>% 
      mutate(t=tyrs[seq(1, n())])
    
    abun2 <- abun1 %>%
      pivot_longer(cols = contains(fg_atts$Name),names_to = 'age_group',values_to = 'abun') %>%
      mutate(age=parse_number(age_group))
    
    abun2 %>%
      mutate(variable="abun") %>%
      dplyr::rename("values"="abun") %>%
      mutate(age_group=gsub(paste0(seq(1, 10) , collapse="|"), "", gsub("_Nums", "", age_group))) %>%
      left_join(grps[, c("Code", "Name", "LongName")], by=c("age_group"="Name")) -> abun2
    
    return(abun2)
    
  }
}

###### Subset nc file to only keep round years  ----

nc_sub_years <- function(nc_df){
  
  nc_df %>%
    mutate(check=(t%%1)) %>%
    filter(check==0)
  
}



###### Load Atlantis biomass estimates from BiomIndx file  ----

load_Atlantis_biomass <- function(models, ref_grp, spinup=15, spec_grp=NULL){
  
  biomass_outputs <- bind_rows(
    
    lapply(models,
           
           function(x){
             repsc <- paste0(mainrep, x)
             find_biomass <- list.files(path = repsc, pattern = "outputCCV4_testBiomIndx", recursive = TRUE)
             if(length(find_biomass)>0){
               bioout <- read.table(paste0(mainrep ,x, "/", find_biomass), header=T)
               bioout <- cbind.data.frame(bioout, simu=x)
             }
           }
    )
  )
  
  biomass_outputs_lag <- biomass_outputs %>%
    mutate(Time=Time-365) %>%
    filter(Time!=-365) %>%
    pivot_longer(2:which(colnames(biomass_outputs)=="HabitCover"), names_to="FG", values_to="B") %>%
    filter(!grepl("Rel", FG)) %>% 
    dplyr::rename("B_end_y"="B")
  
  biomass_outputs %>%
    pivot_longer(2:which(colnames(biomass_outputs)=="HabitCover"), names_to="FG", values_to="B") %>%
    filter(!grepl("Rel", FG)) -> biomass_outputs
  
  biomass_outputs %>%
    left_join(biomass_outputs_lag, by=c("Time", "simu", "FG")) %>%
    group_by(Time, simu, FG) %>%
    mutate(meanB=(B+B_end_y)/2) %>%
    dplyr::select(-B,-B_end_y) %>%
    dplyr::rename("B"="meanB") %>%
    ungroup() -> biomass_outputs_mean
  
  biomass_outputs_mean %>%
    filter(Time>0) %>%
    mutate(Year=Time/365+2012) %>%
    left_join(run_charac, by=c("simu"="run_name")) %>%
    # This is the option to compute the final 
    #filter(Year > (2013 +spinup-1) ) %>%
    # Option to compute the average biomass over the year interval
    filter(Year > (2013 +spinup-1) ) %>%
    mutate(Year = Year-spinup ) %>%
    left_join(ref_grp[,c("GroupType","LongName","InvertType")], by=c("FG"="GroupType")) -> mybio
  
#  biomass_outputs %>%
#    pivot_longer(2:which(colnames(biomass_outputs)=="HabitCover"), names_to="FG", values_to="B") %>%
#    filter(!grepl("Rel", FG))%>%
#    filter(Time>0) %>%
#    mutate(Year=Time/365+2012) %>%
#    left_join(run_charac, by=c("simu"="run_name")) %>%
#    # This is the option to compute the final 
#    #filter(Year > (2013 +spinup-1) ) %>%
#    # Option to compute the average biomass over the year interval
#    filter(Year >= (2013 +spinup-1) ) %>%
#    mutate(Year = Year-spinup ) %>%
#    left_join(ref_grp[,c("GroupType","LongName","InvertType")], by=c("FG"="GroupType")) -> mybio
  
  #### Subsetting a group
  
  if(!is.null(spec_grp)){
    
    mybio %>%
      filter(FG %in% spec_grp)-> mybio
    
  }
  
  return(mybio)
  
}

###### Load Atlantis catch estimates from Catch file  ----

load_Atlantis_catch <- function(models, ref_grp, spinup=15, spec_grp=NULL){
  
  catch_outputs <- bind_rows(
    
    lapply(models,
           
           function(x){
             repsc <- paste0(mainrep, x)
             find_catch <- list.files(path = repsc, pattern = "outputCCV4_testCatch.txt", recursive = TRUE)
             if(length(find_catch)>0){
               catchout <- read.table(paste0(mainrep ,x, "/", find_catch), header=T)
               catchout <- cbind.data.frame(catchout, simu=x)
             }
           }
    )
  )
  
  catch_outputs%>%
    pivot_longer(2:which(colnames(catch_outputs)=="TsActZL"), names_to="FG", values_to="Y") %>%
    filter(!grepl("TsAct", FG))%>%
    filter(Time>0) %>%
    mutate(Year=Time/365+2012) %>%
    left_join(run_charac, by=c("simu"="run_name")) %>%
filter(Year > (2013 +spinup-1) ) %>%
mutate(Year = Year-spinup ) %>%
    left_join(grp_info[,c("GroupType","LongName","InvertType")], by=c("FG"="GroupType")) -> mycatch
  
  #### Subsetting a group
  
  if(!is.null(spec_grp)){
    
    mycatch %>%
      filter(FG %in% spec_grp)-> mycatch
    
  }
  
  return(mycatch)
  
}

###### Load Atlantis catch per fleet estimates from CatchPerFishery file  ----

load_Atlantis_catch_per_fleet <- function(models, ref_grp, spinup=15, spec_grp=NULL){
  
  catch_fleet_outputs <- bind_rows(
    
    lapply(models,
           
           function(x){
             repsc <- paste0(mainrep, x)
             find_catch <- list.files(path = repsc, pattern = "outputCCV4_testCatchPerFishery.txt", recursive = TRUE)
             if(length(find_catch)>0){
               catchout <- read.table(paste0(mainrep ,x, "/", find_catch), header=T)
               catchout <- cbind.data.frame(catchout, simu=x)
             }
           }
    )
  )
  
  catch_fleet_outputs %>%
    pivot_longer(3:which(colnames(catch_fleet_outputs)=="ZL"), names_to="FG", values_to="Y") %>%
    #filter(!grepl("TsAct", FG))%>%
    filter(Time>0) %>%
    mutate(Year=Time/365+2012) %>%
    left_join(run_charac, by=c("simu"="run_name")) %>%
    filter(Year > (2013 +len_spinup-1) ) %>%
    mutate(Year = Year-len_spinup ) %>%
    left_join(grp_info[,c("GroupType","LongName","InvertType")], by=c("FG"="GroupType")) -> mycatch_per_fleet
  
  #### Subsetting a group
  
  if(!is.null(spec_grp)){
    
    mycatch_per_fleet %>%
      filter(FG %in% spec_grp)-> mycatch_per_fleet
    
  }
  
  return(mycatch_per_fleet)
  
}

###### Load management scenario info from xml files  ----

load_HCR <- function(models, ref_grp, ref_fleet, ref_run_for_Fref){
  
  
  HCRinfo <- load_HCR_info_from_xml(models, ref_grp, ref_fleet)
  
  # Biomass predictions
  biomass_ref <- load_Atlantis_biomass(models = ref_run_for_Fref, ref_grp = grp_info, spinup = 0)
  # Catch predictions
  catch_ref <- load_Atlantis_catch(models = ref_run_for_Fref, ref_grp = grp_info, spinup = 0)
  # Merging
  biomass_ref %>%
    left_join(catch_ref[, c("FG","Y", "Year", "fishing_sc", "climate_sc")]) -> annual_out_ref
  
  # Compute initial harvest rates by FG
  annual_out_ref %>%
    mutate(HR=Y/B) %>%
    filter(Time%/%365 %in% seq(0,4)) %>%
    group_by(FG) %>%
    summarize(val=mean(HR, na.rm=T)) %>%
    mutate(param="HRref_init") -> HRref_init
  
  # Compute initial harvest rates by guild when needed
  HCRinfo %>%
    filter(param=="guild" & val==1) -> guild_simu
  HCRinfo %>%
    filter(param=="tier" & val==1 & simu %in% unique(guild_simu$simu)) %>%
    mutate(guild=1) %>%
    mutate(simu_guild=simu) %>%
    dplyr::select(simu_guild, FG, guild) -> guild_grp
  
  annual_out_ref %>%
   left_join(guild_grp, by=c("FG")) %>%
    filter(guild==1) %>%
    #mutate(HR=Y/B) %>%
    filter(Time%/%365 %in% seq(0,4)) %>%
    group_by(simu_guild) %>%
    mutate(Yguild=sum(Y, na.rm=T),
           Bguild=sum(B, na.rm=T)) %>%
    ungroup() %>%
    mutate(val=Yguild/Bguild) %>%
    mutate(param="HRref_guild_init") %>%
    dplyr::select(simu_guild, param, FG, val)-> HRref_guild_init
  
  #annual_out_ref %>%
  #  left_join(guild_grp, by=c("FG")) %>%
  #  #filter(guild==1) %>%
  #  #mutate(HR=Y/B) %>%
  #  filter(Time%/%365 %in% seq(0,4)) %>%
  #  dplyr::select(-simu_guild) %>%
  #  #group_by(simu_guild) %>%
  #  mutate(Yguild=sum(Y, na.rm=T),
  #         Bguild=sum(B, na.rm=T)) %>%
  #  ungroup() %>%
  #  mutate(val=Yguild/Bguild) %>%
  #  mutate(param="HRref_guild_init") %>%
  #  dplyr::select(simu_guild, param, FG, val)-> HRref_guild_init
  
  HCRinfo %>%
    pivot_wider(names_from="param", values_from="val") %>%
    dplyr::select(simu, FG, fleet, fishing_sc, period, climate_sc) %>%
    right_join(HRref_init, by="FG") %>%
    mutate(val=as.character(val)) -> HRref_init
  
  HCRinfo %>%
    pivot_wider(names_from="param", values_from="val") %>%
    dplyr::select(simu, FG, fleet, fishing_sc, period, climate_sc) %>%
    right_join(HRref_guild_init, by=c("simu"="simu_guild", "FG")) %>%
    mutate(val=as.character(val)) -> HRref_guild_init
  
  HCRinfo %>%
    bind_rows(HRref_init) %>%
    bind_rows(HRref_guild_init) -> HCRinfo
  

}

load_HCR_info_from_xml <- function(models, ref_grp, ref_fleet){
  
  
  management_info <- bind_rows(
    
    lapply(models,
           
           function(x){
             
             impacted_grp <- ref_grp$GroupType[which(ref_grp$IsImpacted==1)]
             fleetsID <- ref_fleet$Code
             
             repsc <- paste0(mainrep, x)
             find_manage <- list.files(path = repsc, pattern = "outputCCV4_test_management.xml", recursive = TRUE)
             find_harvest <- grep("xml", list.files(path = repsc, pattern = "V4Harvest", recursive = TRUE), value=T)
             
             mymanage <- c()
             
             if(length(find_manage)>0){
               
               managexml <- readLines(paste0(repsc,"/", find_manage))
               harvestxml <- readLines(paste0(repsc,"/", find_harvest))
               
               
               Attriball <- grep('AttributeName=',managexml)
               Attriball_harvest <- grep('AttributeName=',harvestxml)
               SPconcernloc <- grep('AttributeName="SP_Concern"', managexml)
               
               if(length(SPconcernloc)!=0){
                 
                 SPconcernchunk <- managexml[SPconcernloc:(Attriball[which(Attriball==SPconcernloc)+1]-1)]
                 
                 if(length(grep('AttributeValue=\"1\"', SPconcernchunk, value=T))>0){
                   
                   SPconcern <- str_extract(grep('AttributeValue=\"1\"', SPconcernchunk, value=T), grp_info$GroupType)
                   SPconcern <- SPconcern[which(!is.na(SPconcern))]
                   
                   FCthreshloc <- grep('ProportionEffortRestricted',managexml)
                   FCthreshchunk <- managexml[FCthreshloc:(Attriball[which(Attriball==FCthreshloc)+1]-1)]
                   FCthresh <- unique(
                     unlist(str_split(
                       gsub(paste0('      <GroupValue GroupName=\"', SPconcern, '\" AttributeValue=\"'),
                            "",
                            gsub('\"/>', "", grep(paste0('\"', SPconcern,'\" '), FCthreshchunk, value=T))),
                       pattern="  "
                     )
                     )
                   )
                   
                 }else{
                   
                   SPconcern <- NA
                   FCthresh <- NA
                   
                 }
                 
                 
               }
               
               
               FCrestrictloc <- grep('AttributeName="EndangeredRestrictedEffortProportion"',managexml)
               FCrestrictchunk <- managexml[FCrestrictloc:(Attriball[which(Attriball==FCrestrictloc)+1]-1)]
               #FCrestrict <- gsub("\"/>", "", gsub(" ","", gsub('<FisheryValue FisheryName=\"midwcCEP\" AttributeValue=\"',"",grep('midwcCEP', FCrestrictchunk, value=T),grp_info$GroupType)))
               
               FCrestrict <- str_split(gsub(" |\"/>", "", gsub('\" AttributeValue=\"',"@", gsub('<FisheryValue FisheryName=\"',"", gsub("&#9;", " ", FCrestrictchunk)))), pattern="@")
               
               FCrestrictdf <- do.call(rbind, FCrestrict[2:(length(FCrestrict)-1)]) %>%
                 as.data.frame(stringsAsFactors = FALSE) %>%
                 mutate(param="FCrestrict", simu=x) %>%
                 dplyr::rename("fleet"="V1", "val"="V2") %>%
                 mutate(FG=NA) %>%
                 dplyr::select(param, val, simu, FG, fleet)
               #FCrestrict <- gsub(" ","", gsub('\"/>', "", gsub(paste0(fleet_info$Code, collapse="|"), "", gsub('\" AttributeValue=\"',"@", gsub('<FisheryValue FisheryName=\"',"", gsub("&#9;", " ", FCrestrictchunk))))))
               #bind_cols(FCrestrict[2:(length(FCrestrict)-1)])

               estBoloc <- grep('AttributeName="estBo"',managexml)
               estBochunk <- managexml[estBoloc:(Attriball[which(Attriball==estBoloc)+1]-1)]
               estBo <- gsub("[^0-9. ]","", gsub('ArrayLength=\"90\"', "", estBochunk))
               estBo <- unlist(str_split(
                 estBo,
                 pattern="   "
               ))
               estBo <- estBo[estBo!=""]
               estBo <- gsub(" ","", estBo)
               estBo %>%
                 bind_cols(ref_grp$GroupType) %>%
                 dplyr::rename('val'='...1', 'FG'='...2') %>%
                 mutate(param="estBo") %>%
                 mutate(simu=x, fleet=NA) %>%
                 dplyr::select(param, val, simu, FG, fleet) -> estBo
               
               refAloc <- grep('Attribute AttributeName="targ_refA"',managexml)
               refAchunk <- managexml[refAloc:(Attriball[which(Attriball==refAloc)+1]-1)]
               refA <- gsub('\" AttributeType=\"Float\" AttributeRecommendedValue=\"\"/>', '',
                            gsub('    <Attribute AttributeName=\"targ_refA\" AttributeDescription=\"Target reference point - tier1\" AttributeValue=\"', "", refAchunk)
               )
               
               reflimloc <- grep('Attribute AttributeName="lim_ref"',managexml)
               reflimchunk <- managexml[reflimloc:(Attriball[which(Attriball==reflimloc)+1]-1)]
               reflim <- gsub('\" AttributeType=\"Float\" AttributeRecommendedValue=\"\"/>', '',
                              gsub('    <Attribute AttributeName=\"lim_ref\" AttributeDescription=\"Limit reference point\" AttributeValue=\"', "", reflimchunk)
               )
               
               Frefloc <- grep('Attribute AttributeName="Fref"',managexml)
               Frefchunk <- managexml[Frefloc:(Attriball[which(Attriball==Frefloc)+1]-1)]
               Fref <- gsub("[^0-9. ]","", gsub("i.e.F","", gsub("&#9;", " ", Frefchunk)))
               Fref <- unlist(str_split(
                 Fref,
                 pattern=" "
               ))
               Fref <- Fref[Fref!=""]
               Fref <- Fref[Fref!=(length(Fref)-1)]
               Fref <- cbind.data.frame(param="Fref",
                                        val=Fref,
                                        simu=x,
                                        FG=ref_grp$GroupType[ref_grp$IsImpacted==1],
                                        fleet=NA)
               
               
               tierloc <- grep('Attribute AttributeName="GroupHarvestStrategyTier"',managexml)
               tierchunk <- managexml[tierloc:(Attriball[which(Attriball==tierloc)+1]-1)]
               tierchunk <- tierchunk[-grep("Lookup", tierchunk)]
               tierchunk <- tierchunk[-length(tierchunk)]
               
               tierdf <- data.frame(
                 param="tier",
                 val = as.numeric(
                   sub('.*AttributeValue="([0-9.]+)".*', '\\1', tierchunk)
                 ),
                 simu=x,
                 FG = sub('.*GroupName="([A-Z]{2,3})".*', '\\1', tierchunk),
                 fleet=NA
                )
               
               
               SPconcern <- ifelse(!is.na(SPconcern), SPconcern[which(!is.na(SPconcern))], NA)
               
               mFCloc <- grep('AttributeName="ForcedFishingMortality"', harvestxml)
               mFCchunk <- harvestxml[(mFCloc+1):(Attriball_harvest[which(Attriball_harvest==mFCloc)+1]-1)]
               lengthmFC <- length(mFCchunk)-1
               #mFC <- gsub("[^0-9. ]","", gsub("&#9;", " ", mFCchunk))
               mFC <- gsub('\"/>', "", gsub(paste0(ref_grp$GroupType, collapse="|"), "", gsub('\" AttributeValue=\"',"", gsub('<GroupValue GroupName=\"',"", gsub("&#9;", " ", mFCchunk)))))
               mFCdf <- bind_rows(lapply(seq(1,length(mFC)-1),
                                         function(t){
                                           hop <- unlist(str_split(
                                             mFC[t],
                                             pattern=" "
                                           ))
                                           hop <- hop[hop!=""]
                                           return(as.data.frame(t(as.matrix(hop))))
                                         })
               )
               colnames(mFCdf) <- fleetsID
               targetsp <- gsub('\"AttributeValue=\"\"/>',"",
                                gsub('E-', "",
                                     gsub('e-', "",
                                          gsub('\"AttributeValue=\"E-E-E-E-E-E-E-E-E-E-E-E-E-\"/>',"", gsub('\"AttributeValue=\"\"/>', "", gsub( "<GroupValueGroupName=\"","", gsub("[.^0-9 ]","", gsub("&#9;", " ", mFCchunk[-length(mFCchunk)]))))))))
               mFCdf %>%
                 mutate_all(function(x){as.numeric(x)}) %>%
                 mutate(target=targetsp) %>%
                 dplyr::select(target,colnames(mFCdf)) %>%
                 group_by(target) %>%
                 mutate(maxmFC=max(c_across(fleetsID[1]:fleetsID[length(fleetsID)]))) %>%
                 mutate(summFC=rowSums(across(fleetsID))) -> mFCdf
               
               mFCdf %>%
                 #filter(target=="SAR") %>%
                 ungroup() %>%
                 dplyr::select(target, maxmFC, summFC) %>%
                 pivot_longer(2:3, names_to="param", values_to="val") %>%
                 mutate(simu=x) %>%
                 dplyr::rename("FG"="target") %>%
                 dplyr::select(param, val, simu, FG) %>%
                 mutate(fleet=NA) -> max_mFC# %>%%>%
               # -> max_mFC# %>%
               #as.numeric() %>%
               #unlist() -> max_mFC
               
               #  mFCchunk <- harvestxml[mFCloc:(mFCloc+lengthmFC)]
               #   mFC <- gsub("[^0-9. ]","", gsub('ArrayLength=\"90\"', "", mFCchunk))
               #   mFC <- unlist(str_split(
               #     mFC,
               #     pattern="   "
               #   ))
               #   mFC <- mFC[mFC!=""]
               
               cosploc <- grep('AttributeName="CompanionSpecies"',managexml)
               cospchunk <- managexml[cosploc:(Attriball[which(Attriball==cosploc)+1]-1)]
               #lengthcosp <- length(cospchunk)-1
               cospchunk <- cospchunk[-c(1,length(cospchunk))]
               cosp <- gsub('\"/>', "", gsub(paste0(ref_grp$GroupType, collapse="|"), "", gsub('\" AttributeValue=\"',"", gsub('<GroupValue GroupName=\"',"", gsub("&#9;", " ", cospchunk)))))
               #cospdf <- bind_rows(lapply(seq(1,length(cosp)),
               #                          function(t){
               #                            hop <- unlist(str_split(
               #                              cosp[t],
               #                              pattern=" "
               #                            ))
               #                            hop <- hop[hop!=""]
               #                            return(as.data.frame(t(as.matrix(hop))))
               #                          })
               #)
               n_terms <- max(lengths(regmatches(cosp, gregexpr("-?\\d+", cosp))))
               cospdf <- t(sapply(cosp, co_sp_split, n_terms = n_terms))
               rownames(cospdf) <- NULL
               cospdf <- as.data.frame(cospdf)

               colnames(cospdf) <- paste0("cosp", seq(1, ncol(cospdf)))#gsub("V", "cosp", colnames(cospdf))
               
               #cospdf$cosp_vec <- split(cospdf[1:ncol(cospdf)], seq(nrow(cospdf)))
               cospdf$cosp_vec <- apply(cospdf, 1, paste, collapse = ",")
               
               cospdf %>%
                 dplyr::select(cosp_vec) %>%
                 mutate(FG=sub('.*GroupName="([A-Z]{2,3})".*', '\\1', cospchunk)) %>%
                 dplyr::rename("val"="cosp_vec") %>%
                 ungroup() %>%
                 #pivot_longer(1:ncol(cospdf), names_to="param", values_to="val") %>%
                 #pivot_longer(1:ncol(cospdf), names_to="param", values_to="val") %>%
                 mutate(simu=x,
                        fleet=NA,
                        param="cosp") %>%
                 dplyr::select(param, val, simu, FG, fleet)  -> cospdf #%>%
                 #mutate(val=ifelse(val==(-1), NA, as.numeric(as.character(val))+1)) -> cospdf
               
               
               guildloc <- grep('Attribute AttributeName="DoSumBiomForHCR"',managexml)
               if(grepl('AttributeValue=\"1\"', managexml[guildloc])==T){
                 guild <- 1
               }else{
                 guild <- 0
               }


               mymanage <- cbind.data.frame(param=c("FCthresh", "refA", "reflim", "SPconcern", "guild"),
                                            val=c(FCthresh, refA ,reflim, SPconcern, guild),
                                            simu=x, 
                                            FG=NA,
                                            fleet=NA)
               
               mymanage <- rbind.data.frame(mymanage, max_mFC, estBo, Fref, FCrestrictdf, tierdf, cospdf) 
               
               FCrestrictdf
               
               mymanage %>%
                 left_join(run_charac, by=c("simu"="run_name")) -> mymanage
               
               
               #return(mymanage)
               
             }
             
             
             
           }
           
    )
    
  )
  
}

co_sp_split <- function(s, n_terms){
  
  nums <- regmatches(s, gregexpr("-?\\d+", s))[[1]]
  
  # déjà complet
  if(length(nums) == n_terms)
    return(as.integer(nums))
  
  # rien trouvé
  if(length(nums) == 0)
    return(rep(NA_integer_, n_terms))
  
  glued <- nums[length(nums)]
  
  missing <- n_terms - length(nums) + 1
  
  sizes <- rep(nchar(glued) %/% missing, missing)
  
  remainder <- nchar(glued) %% missing
  
  if(remainder > 0)
    sizes[1:remainder] <- sizes[1:remainder] + 1
  
  ends <- cumsum(sizes)
  starts <- c(1, head(ends + 1, -1))
  
  split_vals <- substring(glued, starts, ends)
  
  prefix <- head(nums, -1)
  
  as.integer(c(prefix, split_vals))
}


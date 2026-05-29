PlotDiets<- function()
{
#---------------
#   This R code plots outputDietCheck.txt Atlantis file. 

#  CALLS:  PlotDietsOneSpeciesOneCohort ( )
#
#  INPUTS: No input arguments required, but need  
#    1. List of functional groups like FuncGroupsBigGroups.csv
#   2.  Atlantis output diet file outputCCV3DietCheck.txt
#  Note these input files must also be specified in  helper functoin PlotDietsOneSpeciesOneCohort ( ). 
#
# NOTES:        THIS IS VERY SLOW, LIKE 1 HOUR TO PLOT.  !!!!
# Isaac Kaplan isaac.kaplan@noaa.gov 
#---------




#---------
FuncGroupsBigGroups <- read.table("../FuncGroupsBigGroups.csv", as.is = TRUE, header = TRUE, sep = ",")
dietsAll<-read.table("outputCCV4_testDietCheck.txt",as.is = TRUE,header=TRUE,sep=" ") # For the Biomass vs. Time plots here. Any order is ok, but that order will specify plot order. "NA" will leave a subplot blank. 

#-------------

 DietPlotNameString<-paste("DietPlot",".pdf",sep="") # create a string to use as the file name
 


ListOfSpeciesAndCohorts<-dietsAll[dietsAll$Time == 365,2:3 ]   # test columns are: Time Group Cohort Stock FDP etc. till column 89 is the last species. 
numDietsToPlot <-dim(ListOfSpeciesAndCohorts)[1]


pdf(DietPlotNameString)
#windows()

#works for single plot per page: par(mfrow=(5,2),xpd = T, mar = par()$mar + c(0,0,0,10))


#-------------

species <-"FDP"

par(mfrow=c(5,2),xpd = T, mar = par()$mar + c(0,0,0,10))


 for (dietPlotNum in 1:numDietsToPlot) # loop over all diet plots to make, as listed in year 0 rows of the DietCheck.txt file. 
     {
     
        species <- ListOfSpeciesAndCohorts[dietPlotNum ,1 ]
        cohort <- ListOfSpeciesAndCohorts[dietPlotNum ,2  ]
        print(species)
        print('Cohort number: ')
        print(cohort)
        
	PlotDietsOneSpeciesOneCohort(species,cohort)
     }
     
     
     

#---------------

dev.off()

} # end function

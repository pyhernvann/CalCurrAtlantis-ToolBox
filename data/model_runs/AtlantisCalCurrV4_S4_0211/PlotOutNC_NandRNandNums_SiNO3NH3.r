PlotOutNC_NandRNandNums_SiNO3NH3 <- function(this.out.folder){
#---------------
#   This plots Biomass (all groups) and reserve N and Nums (all Vertebrates) over time. 
#   ** See/check/change the user defined block of parameters below. **
#  INPUT:  Uses R ncdf package to read outputCAM.nc, or any Atlantis Biology output.nc file. 
#   It expects two  things in the working directory: 
#    	FuncGroupNamesInPlotOrder.csv  , with 5 columns: 1)NetCDFName (like "Planktiv_S_Fish_N"); 2) CODE, like "FVO"; and 3) commonName, like "Migrating Bird",  4) Virgin Biomass/ Current Biomass, like 10, 5) isFished  TRUE or FALSE,   (WITH headers; Put "NA" if you want some subplots to be blank)
#    	AssessOrSurveyData.csv, with 1st column as year, columns 2-max are biomass of each functional group in each year. NAs are ok. 
  #   
  # In previous VertGroupNamesInPlotOrder.csv was required. It had  with 2 columns: 1) NetCDFVertName, like "Planktiv_S_Fish1_ResN",and 2) commonName, like "Small Planktivore" (No headers)
  #  
  # OUTPUT:  THE LIST OF VARIABLES from the Atlantis output.nc file IS SAVED AS ListOfVarsFromNC.csv. 
#            This list should be used to check the input.csv files to make sure all variable in model are being plotted. 
#
#    Notes: this is just a wrapper around R ncdf4 packages functions: nc_ open,  ncvar_get, and nc_close
# 
# Isaac Kaplan isaac.kaplan@noaa.gov 
#---------

#rm(list=ls())
#remove.packages(something to remove all current packages)

library(ncdf4)
#library(sm)  # for pause()


#library(chron) #added 4/30/12
#remove.packages("compositions") # for mean.row
#remove.packages("fields") # for image.plot()
#library(graphics)
#remove.packages("MASS") # for write.matrix()
#remove.packages("matlab")
#library(grDevices)

#---------------------
# USER CAN DEFINE INPUT FILES, STARTYEAR, TIMESTEP, SAVE DIRECTORY, ETC. HERE:  
#Here are some things that are hardcoded, but change here if you want. 
#boxesToUse<-7
year0<-2013   # 1971or whatever is appropriate. 
fishingStartYear<-2023  #All this does is draw a red vertical line on the plots. 
numStepsPerYear<- 5  #Number of output intervals per year. With output intervals of 73 days, this is = 5. 
wantSubtitle<-TRUE  # Set this to true, to print graph subtitles, allows you to make sure the NetCDF name matches the Common Name used in the title. 
plotRowsPerPage<-3   #number of rows of subplots you want per page
plotColsPerPage<-2   # number of columns of subplots you want per page
#setwd("outputFolder") # set working directory, place with  CSV file (see below)

pathToSavePlots <- this.out.folder

FuncGroupNamesInPlotOrder<-read.table("../SiNO3NH3FuncGroupNamesInPlotOrder.csv",as.is = TRUE,header=TRUE,sep=",") # For the Biomass vs. Time plots here. Any order is ok, but that order will specify plot order. "NA" will leave a subplot blank. 
AssessOrSurveyData<-read.table("../AssessOrSurveyData.csv",as.is = TRUE,header=TRUE,sep=",") # Assessment or survey data. Column 1 is year, other cols are MT biomass per year
print('**** AssessOrSurveyData.csv must have functional groups in same order...')
print('    ...as FuncGroupNamesInPlotOrder.csv (including NAs)***** ')
#VertNamesInPlotOrder<-read.table("VertNamesInPlotOrder.csv",as.is = TRUE,header=FALSE,col.names=c("NetCDFVertName","commonName"),sep=",") # For the rN vs. time plots below. It should have # rows=10*numVertebrates (one per age class). Any order is ok, but that order will specify plot order. "NA" will leave a subplot blank. 
print('**** OPENING THE NETCDF FILE CAN TAKE 5 MINUTES ***** ')
print('**** YOU CAN TRY USING save() and load() TO AVOID THIS IN THE FUTURE***** ')

ThisNC.nc<-nc_open("AMPS_OUT.nc") #EmoccOut169HistoricalIdentical EmoccOutHistoricalIdentical F2MSY EmoccOutF2MSY.nc EmoccOut169longer EmoccOutRun1  EmoccOutSept29a.nc NewCodeStatQuoMortC 18quadB.nc   EmoccOutSept29aItQStatusQuoLowRec.nc Oct3b EmoccOutOct3bPart EmoccOutOct2a  moccOutOct1aPart EmoccOutSept29a EmoccOutSept28a EmoccOut40yrSpinupNoFish.nc EmoccOutHydro3.nc") #) EmoccOutAug28.nc")  #AMS: amsFCoutput12Mar.nc "EmoccOutJan30bNoFish.nc EmoccOutFeb2BF.nc EmoccOutJan24a.nc Open NetCDF file

save(ThisNC.nc,file="AMPS_OUT.Rdata")
#load (file="outputCCV3.Rdata") 

 # END OF DEFINITION BLOCK. USER CAN PROBABLY IGNORE EVERYTHING BELOW
 #-------------------------------



print(" IF YOU SEE ERRORS ABOUT X AND Y COORDS, ITS A PROBLEM WITH OVERLOADED FUNCTION NAMES IN PACKAGES. QUIT R, RESTART, AND RUN THIS PLOTOUTNC() FUNCTION AGAIN")

#--------------------------------

VirginBToCurrentB <- FuncGroupNamesInPlotOrder$VirgBToCurrentB

plotsPerPage<-plotRowsPerPage*plotColsPerPage

graphics.off()

volumeData <- ncvar_get( ThisNC.nc,"volume") # extract the data from the variable. The variable contains lots of other metainfo like units, name, etc.
volDims<-dim(volumeData)  # Just use volume to see how many time steps are in the data
volBottomCells<-volumeData[volDims[1],,] # Because dz (height) of lowest boxes is 1m,I can say that Area is equal to the volume of the lowest boxes 
dz <- ncvar_get( ThisNC.nc,"dz") 
numDepths<-dim(dz)[1]
zBottomCell<- dz[numDepths,1,1]
areaData<-volBottomCells/zBottomCell

#-----------------------------------------------------
# MAKE PLOTS OF ABUNDANCE OVER TIME


numTimeSteps<-volDims[3]
print(numTimeSteps)
rowscols<-dim(FuncGroupNamesInPlotOrder) # count how many species are in this data
numFuncGroups<-rowscols[1]

plotNum<-0
simYears<-(year0+(seq(1,numTimeSteps)/numStepsPerYear))  # Get some x values for the plot (time)



 BiomassPlotNameString<-paste(pathToSavePlots, "BiomassPlotForNUTS",".pdf",sep="") # create a string to use as the file name
 pdf(BiomassPlotNameString)

#LOOP OVER ALL FUNCTIONAL GROUPS
for (funcGroup in 1:numFuncGroups )      
{ 
     print(FuncGroupNamesInPlotOrder$Long.Name[funcGroup])
     
   # If we are on Functional Group number 1, 7, 13,19, [i.e. want a fresh page for subplots], set up the plot page 
    if (((funcGroup-1)%%plotsPerPage)==0)  
    {  
    plotNum<-plotNum+1  
      #Outfile <- paste("Biomass_Plots_", dirname, ".pdf", sep="")
      #pdf(Outfile) 
    #BiomassPlotNameString<-paste(pathToSavePlots, "BiomassPlot",plotNum,".eps",sep="") # create a string to use as the file name
    #postscript(file=BiomassPlotNameString, onefile=FALSE, horizontal=FALSE) # give the plot that filename
    #BiomassPlotNameString<-paste(pathToSavePlots, "BiomassPlot",plotNum,".pdf",sep="") # create a string to use as the file name
    #pdf(BiomassPlotNameString)
   par(mfrow=c(plotRowsPerPage,plotColsPerPage)) # lay out the 3x2 blank plots
    }
     
     
     #NOW DEFINE Y VALUES AND LABELS FOR THE PLOT, AS LONG AS THE SPECIES NAME IS NOT "NA" ( the .csv input file, FuncGroupNamesInPlotOrder, could contain NA's in place of a species name, if you wanted for instance 5 plots on one page, plus a blank square. In these instances, skip the plotting below 
     if (!is.na(FuncGroupNamesInPlotOrder$Name[funcGroup]))  
     {
        maxYForPlot<-1    # set up a y limit max, which will change below
        thisData <- ncvar_get( ThisNC.nc,FuncGroupNamesInPlotOrder$Name[funcGroup])  # Extract data from variable
        # IF WE HAVE A 2D SPECIES LIKE AN INVERT....
        if (length(dim(thisData))==2)  
        {
            thisY<-apply(thisData*areaData,2,sum)*(5.7*20/10^9)
            yLabString<-'Biomass, metric tons'
        }
             # IF WE HAVE A 3D THING THAT IS NH3, N03, Chla, Carrion, we leave it in mg N/m^3  
        if( FuncGroupNamesInPlotOrder$Name[funcGroup]=='NH3'| FuncGroupNamesInPlotOrder$Name[funcGroup]=='NO3'| FuncGroupNamesInPlotOrder$Name[funcGroup]=='Chl_a' | FuncGroupNamesInPlotOrder$Name[funcGroup]=='Carrion_N' | FuncGroupNamesInPlotOrder$Name[funcGroup]=='Si')  
         {
            thisY<-apply(thisData*volumeData,3,sum)/apply(volumeData,3,sum)
            yLabString<-'mg N/m^3'
         }
          # IF WE HAVE A 3D SPECIES LIKE A FISH (not Nuts,Chla, or Carrion)...
        if( length(dim(thisData))==3 & (FuncGroupNamesInPlotOrder$IsVertebrate[funcGroup]==1)   )  
        {
            thisY<-apply(thisData*volumeData*(5.7*20/10^9),3,sum)  #*(5.7*20/10^9) NOTE RECENT VERSION OF ATLANTIS HAVE VERTEBRTES_N AS WET WEIGH MT/M^3
            yLabString<-'Biomass, metric tons'
            print(FuncGroupNamesInPlotOrder$Name[funcGroup])
            #print(thisY)
            #pause()
        }
        
        # IF WE HAVE 3D THING THAT IS LIKE PLANTKON, NOT VERTEBRATE
                if( length(dim(thisData))==3 & !(FuncGroupNamesInPlotOrder$IsVertebrate[funcGroup]==1) &  !FuncGroupNamesInPlotOrder$Name[funcGroup]=='NH3' &  !FuncGroupNamesInPlotOrder$Name[funcGroup]=='NO3' &  !FuncGroupNamesInPlotOrder$Name[funcGroup]=='Chl_a' &  !FuncGroupNamesInPlotOrder$Name[funcGroup]=='Carrion_N' & ! FuncGroupNamesInPlotOrder$Name[funcGroup]=='Si' )  
	        {
	            thisY<-apply(thisData*volumeData,3,sum)*(5.7*20/10^9) #NOTE RECENT VERSION OF ATLANTIS HAVE VERTEBRTES_N AS WET WEIGH MT/M^3
	            yLabString<-'Biomass, metric tons'
	            print(FuncGroupNamesInPlotOrder$Name[funcGroup])
	            #print(thisY)
	            #pause()
        }
        
        
        #MAKE THE PLOT
        assessOrSurveyMT<-AssessOrSurveyData[,funcGroup+1]  # add 1 because 1st column is year, and then the columns are in order for the plots. 
        YYear1 <- thisY[1]
        testVec<-c(maxYForPlot,1.1*max(thisY),YYear1*VirginBToCurrentB[funcGroup],assessOrSurveyMT) # Calculate max Y value needed to show in plot       
        maxYForPlot<-max(testVec[!is.na(testVec)])
        
        #line type lty options: (0=blank, 1=solid, 2=dashed, 3=dotted, 4=dotdash, 5=longdash, 6=twodash) or as one of the character strings "blank", "solid", "dashed", "dotted", "dotdash", "longdash", or "twodash", where "blank" uses ?invisible lines? (i.e., doesn't draw them)
        plot(simYears,thisY,lwd=3,type='l',cex.lab=1.1,cex.axis=1.2, col='black',lty='dashed',ylab=yLabString,main=FuncGroupNamesInPlotOrder$Long.Name[funcGroup],xlab='Year',ylim=c(0,maxYForPlot ),cex.main=1.3)
        if (wantSubtitle)
        {
        title(sub=FuncGroupNamesInPlotOrder$Name[funcGroup])
        }
        lines(x=c(0,max(simYears)),y=c(YYear1*VirginBToCurrentB[funcGroup],YYear1*VirginBToCurrentB[funcGroup]),lty='dashed',lwd=2,col='green')
        lines(x=c(fishingStartYear, fishingStartYear ),y=c(0,maxYForPlot),lty='dashed',lwd=2,col='red')
        lines(x=AssessOrSurveyData$Year,y=assessOrSurveyMT,lwd=3,col='black')
       # print(AssessOrSurveyData$Year)
      #  print(assessOrSurveyMT)
     
     }
    
   # If we are on Functional Group number 6, 12, 18,24, [i.e. the plotpage is full], close the plot
   #if (((funcGroup)%%plotsPerPage)==0)    
   #{
   #     dev.off()  # close the device
   #}
    
}

dev.off()



nc_close(ThisNC.nc)

                    
} #END OF FUNCTION







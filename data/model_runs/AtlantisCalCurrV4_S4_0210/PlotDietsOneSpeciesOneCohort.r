PlotDietsOneSpeciesOneCohort <- function( species,cohort)
{

#plot.new()
 DietPlotNameString<-paste("DietPlotOneSpeciesOneCohort",".pdf",sep="") # create a string to use as the file name

 FuncGroupNamesInPlotOrder <- read.table("../FuncGroupNamesInPlotOrder.csv", as.is = TRUE, header = TRUE, sep = ",")

#----------------
print('READ IN AND REFORMAT INPUT DATA')
dietsAll<-read.table("outputCCV4_testDietCheck.txt",as.is = TRUE,header=TRUE,sep=" ") # For the Biomass vs. Time plots here. Any order is ok, but that order will specify plot order. "NA" will leave a subplot blank. 



dietsThisSpecies <- dietsAll[ dietsAll$Predator==species,]
test<-dietsThisSpecies[dietsThisSpecies$Cohort == cohort, ]   # test columns are: Time Predator Cohort Stock FDP etc. till column 89 is the last species. 


myData <- as.matrix(t(test[ ,c(1,6:95)]))    # Extract only  Time and Species composition columns frm Test; transpose so these are on rows. 
timesInDays <- myData[1,]  # extract times for plotting later. 
myData<-myData[-1,] # remove first row, which was times. 
indexPreyAboveMinThreshold <- (rowSums(myData)>0.05)
myDataSubset <- myData[indexPreyAboveMinThreshold, ] 
yearMax <- max(timesInDays)/365

#------------------
print('SET UP PAR MARGINS')
par(mar=c(3.1, 4.1, 2.1, 7.1), xpd=TRUE)
# A numerical vector of the form c(bottom, left, top, right) which gives the number of lines of margin to be specified on the four sides of the plot. The default is c(5, 4, 4, 2) + 0.1


#------
print('SET UP COLORS')
colorsAllPrey <- rep(rainbow(10),9)
colorsAllPrey <- colorsAllPrey[1:85]
colorsSubset <- colorsAllPrey[indexPreyAboveMinThreshold]

#-----------

#dietDataArePresent <- (dim(myDataSubset)[1]>0)
#if (dietDataArePresent)

if (sum(sum(myDataSubset))>0)
{
print(myDataSubset)

print('MAKE BARPLOT')
simpleSpeciesName<- FuncGroupNamesInPlotOrder[ FuncGroupNamesInPlotOrder$Code==species,5] # 5th column is LongName (common name)

barplot( myDataSubset,col=colorsSubset,names.arg= timesInDays/365,cex.lab=1.3,cex.axis=1.3,xlab = "Year",ylab = "Diet fraction",ylim=c(0,1.0),main=paste(simpleSpeciesName, ": Cohort ",cohort),mgp=c(1.7,0.5,0))
title(sub=species)
  #mgp:  the first two numbers can be thought of as the distance between (1) the axis titles and the axes and (2) the axis labels and the axes.

print('ADD LEGEND')
#legend("topright",inset=c(-0.25,0), fill=heat.colors(6), legend=rownames(myDataSubset))
sppNamesSubset <- FuncGroupNamesInPlotOrder$LongName[ indexPreyAboveMinThreshold]
#sppNamesSubset<-sppNamesSubset[2:length( sppNamesSubset )]
##legend("topright",inset=c(-0.25,0), fill= colorsSubset, legend=sppNamesSubset) 
legend(1.3*yearMax,1.0, fill= colorsSubset, legend=sppNamesSubset,cex=0.5) 
#par(mar=c(5, 4, 4, 2) + 0.1)
}
else   # If there were no diet data for this cohort or species
{
barplot(1,main=paste(species, ": Cohort ",cohort, "NO DATA"))
}  # end else statment

return(myData)

} #end function
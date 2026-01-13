Remove manually blacklist regions and Scaffold chromosome before diffbind analisis, this help with the DB.
source("/wistar/sarma/pwulfridge/gr_functions.R")
setwd("/wistar/sarma/Jimmy/Bioinformatics_tools/Shachin_ChIP/20251114/Diffbind")
samples <- read.csv(file = "ADNP_diffbind_8hr_compared_DMSO.csv")
dbObj <- dba(sampleSheet = samples, minOverlap=2)
# set this because we have paired-end data
dbObj$config$singleEnd <- FALSE
# Get count information using BAM files - we do this once just to get a "consensus peak set" to filter through
dbObj <- dba.count(dbObj, bUseSummarizeOverlaps = TRUE, minOverlap=2)
# Filter out blacklist/scaffold peaks - this is the same as what my functions readPeak do
peaks <- dbObj$peaks[[1]]
w <- grep("_",peaks$Chr)
peaks <- peaks[-w,]
peaks <- GRanges(peaks$Chr, IRanges(peaks$Start, peaks$End))
bl <- read.table("/wistar/sarma/Genomics/blacklists/mm10-blacklist.v2.bed", sep="\t")

bl <- GRanges(bl$V1, IRanges(bl$V2, bl$V3))
peaks <- peaks[-queryHits(findOverlaps(peaks, bl))]
# write peaks out to some sort of bed file - load in my peak functions to use writePeak
writePeaks(peaks, "all_8hr_compared_DMSO_ADNP.bed")
# Now edit the sample sheet's peaks to that file and redo the DB object + counting
samples$Peaks <- "all_8hr_compared_DMSO_ADNP.bed"
dbObj <- dba(sampleSheet = samples, minOverlap=2)
dbObj$config$singleEnd <- FALSE
dbObj <- dba.count(dbObj, bUseSummarizeOverlaps = T, minOverlap=2)
# Define contrasts for differential analysis (KO vs WT)

dbObj <- dba.contrast(dbObj, categories = DBA_CONDITION, minMembers = 2)
# analyze and view results
dbObj <- dba.analyze(dbObj, method = DBA_EDGER, bFullLibrarySize=FALSE)
#dbObj <- dba.analyze(dbObj, method = DBA_DESEQ2, bFullLibrarySize=FALSE)
#to see if it works and how many DB EDGER (because i use EDGER) find use this code below
dba.show(dbObj, bContrasts = TRUE, th = 0.05)
Report <- dba.report(dbObj,1, DBA_EDGER)
Loss = Report[Report$Fold>0,] 
Gained  = Report[Report$Fold<0,] 


writePeaks(Gained, "Gain_all_8hr_compared_DMSO_ADNP.bed")
writePeaks(Loss, "Loss_all_8hr_compared_DMSO_ADNP.bed")



#to have all binding site (significative and not) run the code below:


Report_1 <- dba.report(dbObj,1, DBA_EDGER, th=1) #th=1 means that the final report will have all DBA, see the manual of the function for more details. 


# All sites, including non-significant
Report_all <- dba.report(dbObj, contrast = 1,
                         method = DBA_EDGER,
                         th = 1)    # th=1 = no FDR filter

# Convert GRanges to data.frame for plotting
df <- as.data.frame(Report_all)
head(df)

alpha <- 0.05   # FDR cutoff

df$Status <- "NS"  # non-significant by default

# your sign convention: Fold < 0 = Gain, Fold > 0 = Loss
df$Status[df$FDR < alpha & df$Fold < 0] <- "Gain"
df$Status[df$FDR < alpha & df$Fold > 0] <- "Loss"

table(df$Status)

library(ggplot2)

ggplot(df, aes(x = Conc, y = Fold, color = Status)) +
  geom_point(size = 0.6, alpha = 0.6) +
  scale_color_manual(values = c(
    "Gain" = "red",
    "Loss" = "blue",
    "NS"   = "grey70"
  )) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_bw() +
  labs(
    title = "CTCF 24h vs 8h – MA plot (DiffBind/edgeR)",
    x = "Mean concentration (Conc, A)",
    y = "log2 Fold change (M)",
    color = "Region"
  )

write.csv(df, "ADNP_24hr_DMSO_MA.csv", row.names = FALSE)


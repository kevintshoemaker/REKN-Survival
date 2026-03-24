## REKN Survival Analysis 
##   K Shoemaker
##      new version for manuscript for submission

rm(list=ls())

# Functions ----------------

makeTransparent<-function(someColor, alpha=100)
{
  newColor<-col2rgb(someColor)
  apply(newColor, 2, function(curcoldata){rgb(red=curcoldata[1], green=curcoldata[2],
                                              blue=curcoldata[3],alpha=alpha, maxColorValue=255)})
}


# Load packages --------------------

library(R2ucare)
library(IPMbook)
library(readxl)
library(lubridate)
library(Hmisc)

library(ggplot2)
library(hexbin)

library(rstan)
# library(shinystan)
library(bayesplot)
library(posterior)
library(cmdstanr)

options(mc.cores=4)
rstan_options(auto_write=T)

# Set global vars --------------------

datadir <- "data"
figsdir <-  "figs"
codedir <- "rcode"

banddir <- sprintf("%s/banding",datadir)
countdir <- sprintf("%s/counts",datadir)
scandir <- sprintf("%s/ratio_scans",datadir)   # NOTE: not currently used
resightdir <- sprintf("%s/resight",datadir)

allyears <- 2003:2025   # now through 2025


# Load data**** ------------------

## Banding data ----------

    # older banding data: start with NJ, then add DE, then add newer banding data...
banddf <- read_excel(sprintf("%s/BandingData.xlsx",banddir),sheet="NJ_REKNbanding")

colnames(banddf)
coldat = sapply(banddf,function(t) class(t)[1])

coldat[coldat=="character"] <- "text"
coldat[coldat=="POSIXct"] <- "guess"
types <- coldat

    # add DE data
temp <- read_excel(sprintf("%s/BandingData.xlsx",banddir),sheet="DE_REKNbanding",col_types = types)
banddf <- rbind(banddf,temp)   # add DE data

    # add new NJ data
temp <- read_excel(sprintf("%s/BandingData_newyears.xlsx",banddir),sheet="NJ_REKN_Banding_2022thru2025")
names(temp)
names(coldat)
temp <- temp[,intersect(names(coldat),names(temp))]
setdiff(names(coldat),names(temp))  # missing StateProvince
unique(banddf$StateProvince)
temp$StateProvince = "New Jersey"
banddf <- rbind(banddf,temp[,names(coldat)])   # add new NJ data

# add new DE data
temp <- read_excel(sprintf("%s/BandingData_newyears.xlsx",banddir),sheet="DE_REKN_Banding_2022thru2025")
names(temp)
names(coldat)
temp <- temp[,intersect(names(coldat),names(temp))]
setdiff(names(coldat),names(temp))  # missing StateProvince
temp$StateProvince = "Delaware"
banddf <- rbind(banddf,temp[,names(coldat)])   # add new DE data

names(banddf)
nrow(banddf)  # 31,767 captured and banded in DB (both NJ and DE)
names(banddf)

sort(unique(banddf$SpeciesID))   # only REKN

length(unique(banddf$BirdID))  # 28,348 unique birds
# length(unique(banddf$MetalID))  

banddf$YEAR <- year(banddf$CaptureDate) 
sort(unique(banddf$YEAR)) 
length(sort(unique(banddf$YEAR)))  # starting in 1997, ends in 2025

table(banddf$LocationID)    
temp <- sort(table(banddf$LocationID),decreasing = T)
png("figs/obspersite_banddf_2025.png",5,4,units="in",res = 300)
par(mai=c(1.5,.8,0.1,0.1))
barplot(temp[temp>25]/1000,las=2,ylab="# obs. (thousands)")
dev.off()

png("figs/obsperstate_banddf_2025.png",5,4,units="in",res = 300)
barplot(table(banddf$StateProvince))   # more leg flags (~2x) deployed in NJ fairly even distribution between Delaware and NJ
dev.off()

sort(unique(banddf$FlagID))      # FELG most common FlagID, followed by FEDG  
length(unique(banddf$FlagCode))   # 15687 flag codes
temp <- banddf[!is.na(banddf$FlagID),]   # remove observations without a leg flag
temp2 <- temp[!is.na(temp$FlagCode),]   # same as above- all observations must have flagID and flag Code
temp3 <- subset(temp2,YEAR%in%allyears)  # remove obs prior to 2003
banddf_f <- temp3     # final data frame of all birds captured and flagged in DB since 2003

nrow(banddf_f)  # 19,801 observations starting 2003

length(unique(banddf_f$BirdID))  # 17,485 w flags since 2003)
# length(unique(banddf$MetalID))  

sort(unique(temp3$StateProvince))  # both DE and NJ now included

rm(temp,temp2,temp3,types)

   ### assess recap rate ------
# banddf_f = banddf_f[order(banddf_f$CaptureDate),]
# length(which(duplicated(banddf_f$BirdID))) / nrow(banddf_f)  ## 11% recapture rate

a = table(banddf_f$BirdID,banddf_f$YEAR)
a2 = apply(as.matrix(a),1,sum)
length(which(a2>1))/nrow(a)


## summaries of capture/banding data

table(banddf_f$LocationID)
temp <- sort(table(banddf_f$LocationID),decreasing = T)
png("figs/obspersite_banddf_f_2025.png",5,4,units="in",res = 300)
par(mai=c(1.5,.8,0.1,0.1))
barplot(temp[temp>25]/1000,las=2,ylab="# obs. (thousands)")
dev.off()

png("figs/obsperstate_banddf_f_2025.png",5,4,units="in",res = 300)
barplot(table(banddf_f$StateProvince))   # more leg flags (~2x) deployed in NJ 
dev.off()

# !grepl("mispill",banddf$LocationID)

# names(banddf_f)   # banding dataset for all leg-flagged individuals

banddf_nm <- subset(banddf,!grepl("mispill",LocationID,ignore.case = T))     # same as above- not subsetted for having leg flags and being within the study period
banddf_mispill <- subset(banddf,grepl("mispill",LocationID,ignore.case = T))
banddf_nj <- subset(banddf,StateProvince=="New Jersey")
banddf_de <- subset(banddf,StateProvince=="Delaware")

# unique(banddf_f$StateProvince)
banddf_f_nm <- subset(banddf_f,!grepl("mispill",LocationID,ignore.case = T))   # all capture events NOT in mispillion harbor
banddf_f_mispill <- subset(banddf_f,grepl("mispill",LocationID,ignore.case = T))   # all capture events IN mispillion harbor
banddf_f_nj <- subset(banddf_f,StateProvince=="New Jersey")     # NJ captures only
banddf_f_de <- subset(banddf_f,StateProvince=="Delaware")     # DE captures only

nrow(banddf_f_nj)
length(unique(banddf_f_nj$BirdID))

## Resightings data ---------

# "skip", "guess", "logical", "numeric", "date", "text" or "list"
coltypes <- c("guess","guess","guess","guess","guess","guess","skip",
              "text","text","text","text","text","text",
              "guess","guess","guess","text","text","skip")

temp <- lapply(paste0("NJ",2004:2022),function(t) read_excel(sprintf("%s/NJ_resights.xlsx",resightdir),col_types=coltypes,sheet=t) )
temp <- do.call(rbind,temp)
head(temp)

temp2 <- lapply(paste0("DE",2003:2022),function(t) read_excel(sprintf("%s/DE_resights.xlsx",resightdir),col_types=coltypes,sheet=t) )
temp2 <- do.call(rbind,temp2)
head(temp2)

names(temp)
names(temp2)

# tokeep <- names(temp)[!names(temp)%in%c("dbo_Resightings.Comments")]

sapply(temp,class)[1:5]
sapply(temp2,class)[1:5]

# rbind(temp,temp2)
resightdf <- rbind(temp,temp2)  

unique(resightdf$StateProvince)

## add recent data --------

    # add new NJ data
temp <- read_excel(sprintf("%s/BandingData_newyears.xlsx",banddir),sheet="NJ_REKN_Resights_2022thru2025")
names(temp)
names(resightdf)
temp$StateProvince = "New Jersey"
incommon = intersect(names(resightdf),names(temp))
setdiff(names(resightdf),names(temp))  # missing start and end time, and some other unused variables. seems okay
 
resightdf = rbind(resightdf[,incommon], temp[,incommon]) 

   # add new DE data
temp <- read_excel(sprintf("%s/BandingData_newyears.xlsx",banddir),sheet="DE_REKN_Resights_2022thru2025")
names(temp)
names(resightdf)
temp$StateProvince = "Delaware"
incommon = intersect(names(resightdf),names(temp))

resightdf = rbind(resightdf[,incommon], temp[,incommon]) 

nrow(resightdf)   # 275,944 resighting observations

length(unique(resightdf$BirdID)) # 24,460 unique individuals

table(resightdf$FlagID)

# resightdf$StartTime   # NOTE: start and end time did not come out right...

unique(resightdf$SpeciesID)   # only REKN

unique(resightdf$StateProvince) # okay

resightdf$YEAR <- year(resightdf$ResightDate)   # interesting-  has dropped off in recent years
table(resightdf$YEAR)

    # secondary occasions.
resightdf$jday <- yday(resightdf$ResightDate)
dates <- sort(unique(resightdf$jday))
# table(thisresightdat$jday[thisresightdat$YEAR==2007])

# define 3-day periods

# ?cut
cutpoints <- c(0,131.5,134.5,137.5,140.5,143.5,146.5,149.5,152.5,300)
resightdf$sec <- as.numeric(cut(resightdf$jday,breaks=cutpoints))
occasions <- sort(unique(resightdf$sec))
nocc <- length(occasions)


## summaries of resightings data

table(banddf$LocationID)
temp <- sort(table(resightdf$LocationID),decreasing = T)
png("figs/resightings_per_site_2025.png",5,4,units="in",res = 300)
par(mai=c(1.5,.8,0.1,0.1))
barplot(temp[temp>50]/1000,las=2,ylab="# obs. (thousands)")
dev.off()

png("figs/resightings_per_state_2025.png",5,4,units="in",res = 300)
barplot(table(resightdf$StateProvince))
dev.off()

names(resightdf)
resightdf_nm <- subset(resightdf,!grepl("mispill",LocationID,ignore.case = T))   # remove all mispillion observations
resightdf_mispill <- subset(resightdf,grepl("mispill",LocationID,ignore.case = T))    # only mispillion observations
resightdf_nj <- subset(resightdf,StateProvince=="New Jersey")    # only new jersey observations (for alignment with egg density surveys)
resightdf_de <- subset(resightdf,StateProvince=="Delaware") 

nrow(resightdf_nj)  # 96,740
length(unique(resightdf_nj$BirdID))  # 18,170


# yday(mdy("5/25/2015"))
# yday(mdy("5/28/2015"))

table(resightdf$StateProvince)  # most counts are in DE
length(unique(resightdf_de$BirdID))  # 17217 unique birds
length(unique(resightdf_nj$BirdID))  # 18170 unique birds

library(tidyverse)
summa = resightdf |> 
  group_by(YEAR,StateProvince) |> 
  summarize(uniqueID=length(unique(BirdID)) )

temp = subset(summa,StateProvince=="New Jersey")
temp2 = subset(summa,StateProvince=="Delaware")
temp3= left_join(temp,temp2,by=c("YEAR"))

### assess recap rate ------
# resightdf = resightdf[order(resightdf$ResightDate),]
# length(which(duplicated(resightdf$BirdID))) / nrow(resightdf)  ## 91% recapture rate

a = table(resightdf$BirdID,resightdf$YEAR)
a2 = apply(as.matrix(a),1,sum)
length(which(a2>1))/nrow(a)




## Covariate data   ----------------------

covars_df <- read_excel("data/REKN_YearCovars.xlsx",1,na = c("","NA"))   # time-varying covariates
covars_df$EGGDENS2_log

# covars_df3 <- covars_df[covars_df$Year%in%2005:2018,]   # used in ARM
# armcovars <- c(2,3,4)
# covars_df3[,armcovars]
# cor(covars_df3[,armcovars])   # no strong evidence for multicollinearity

hist(covars_df$HSC_CMSA2)
plot(covars_df$Year,covars_df$HSC_CMSA2)

names(covars_df)

forcor = c("HSC_CMSA2","VT_TOT","DE_CPUE","DE_CPUE2","NJ_CPUE","NJ_CPUE2","VT_CPUE","VT_CPUE2", "EGGDENS5_log")
forcor_mat = covars_df |> filter(Year %in% allyears) |> select(all_of(forcor))

library(ggcorrplot)
library(corrplot)
library(RColorBrewer)

R_mat <- cor(forcor_mat, method = "pearson", use = "pairwise.complete.obs")
P_mat <- ggcorrplot::cor_pmat(forcor_mat)   # matrix of p-values

# Pretty variable labels (replace with yours)
c("HSC_CMSA2","VT_TOT","DE_CPUE","DE_CPUE2","NJ_CPUE","NJ_CPUE2","VT_CPUE","VT_CPUE2", "EGGDENS5_log")
var_labels <- c(
  "CMSA",
  "VT Trawl, est. N",
  "DE Trawl CPUE",
  "DE Trawl CPUE (adj.)",
  "NJ Trawl CPUE",
  "NJ Trawl CPUE (adj.)",
  "VT Trawl CPUE",
  "VT Trawl CPUE (adj.)",
  "HSC Egg Dens."
  
)
rownames(R_mat) <- colnames(R_mat) <- var_labels
rownames(P_mat) <- colnames(P_mat) <- var_labels

png("corrplot_combo.png", width = 6, height = 6,
    units = "in", res = 500, bg = "white")

col_ramp <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(200)

corrplot(
  R_mat,
  method      = "ellipse",
  type        = "upper",
  col         = col_ramp,
  tl.col      = "grey20",
  tl.srt      = 40,
  tl.cex      = 0.88,
  cl.cex      = 0.78,
  p.mat       = P_mat,
  sig.level   = 0.05,
  insig       = "pch",
  pch.col     = "grey60",
  pch.cex     = 1.2,
  diag        = FALSE,
  mar         = c(0, 0, 2, 0),
  title       = "Correlation, HSC Metrics"
)


dev.off()


## Count data ------------------------ 

count_df <- read_excel(sprintf("%s/Superpop_and_Peak.xlsx",countdir),1) 

nrow(count_df)



# Specify STAN models ***** ----------

## CJS_bandonly.stan  ----------

# this is the phidot model - too simple to report on

## CJS_bandonly3.stan ------------

  # this is the phit model - good model to report

## CJS: bandresight_db3.stan ------------

# different detection prob for birds captured one year ago vs 2 years ago vs. 3+ years ago .
   # try different way of representing this?

# year-specific transience effect


## CJS: bandresight_db_cov.stan ------------

# Run Models***** -------------------

## Model1: only banding data ------------------

### Set global params ---------

maindf = "flagged"  #   "all"  # 
region = "all"  #   "nj"  # "all", "de", "mispill

if(maindf == "all") part1 = "banddf" else if(maindf=="flagged") part1 = "banddf_f" else part1=NA
if(region=="all") obj = part1 else obj=paste0(part1,"_",region) 
thisdat <- get(obj)

### Set up model --------

inds <- sort(unique(thisdat$BirdID))
ninds <- length(inds)            # 27061 unique ids (very few recaps)

years <- sort(unique(thisdat$YEAR))
nyears <- length(years)     # 26 years of data

caphist <- matrix(0,nrow=ninds,ncol=nyears)
i=1
for(i in 1:ninds){
  temp <- subset(thisdat,BirdID==inds[i])
  caphist[i,match(unique(temp$YEAR),years)] <- 1
}
caphist <- IPMbook::cleanCH(caphist)
saveRDS(caphist,sprintf("output/caphist_%s.rds",obj) )
ninds <- dim(caphist)[1]

### run ucare tests ---------
test3sr(as.matrix(caphist),rep(1,times=nrow(caphist)))   # no transience detected
test2ct(as.matrix(caphist),rep(1,times=nrow(caphist)))   # no 'trap dependence' detected
test3sm(as.matrix(caphist),rep(1,times=nrow(caphist)))   # no overdispersion detected
test2cl(as.matrix(caphist),rep(1,times=nrow(caphist)))   # overdispersion detected... interesting!

# write INP file

temp <- do.call(c,lapply(1:nrow(caphist),function(t) paste0(paste(caphist[t,],collapse="")," 1;\n"  ) ))
cat(do.call(paste,list(temp,collapse="")),file=sprintf("output/inp_%s.inp",obj))

# temp <- caphist[apply(caphist,1,sum)>2,]  # check

### Run stan model ------------

    ## KTS: try running transience model to make sure about survival estimate

marr <- IPMbook::marray(caphist)
temp <- IPMbook::marrayAge(caphist,age=1,mAge=2)
dim(marr2)
marr1 <- temp[,,1]
marr2 <- temp[,,2]

Rvec <- rowSums(marr) 
Rvec1 <- rowSums(marr1)
Rvec2 <- rowSums(marr2)

stan.dat <- list(
  nyears=dim(marr)[2],
  marr=marr
)
# stan.dat

stan.dat2 <- list(
  nyears=dim(marr)[2],
  marr1=marr1,
  marr2=marr2
)
# stan.dat2

stan.model = "CJS_bandonly3"
stan.model2 = "CJS_bandonly3_tr"

fit1 <- cmdstan_model(sprintf("rcode/%s.stan",stan.model))  # stan_model(sprintf("rcode/%s.stan",stan.model),model_name = sprintf("%s_%s",stan.model,obj))  
fit2 <- cmdstan_model(sprintf("rcode/%s.stan",stan.model2))

# MCMC settings
ni <- 2000
nc <- 4
system.time(                                                # 24 seconds with time varying survival and 4 chains
  fit <- fit1$sample(stan.dat,iter_warmup=1000,iter_sampling = ni, chains=nc ) # sampling(fit1,stan.dat,iter=ni,chains=nc)      # 12 seconds to run with no hierarchical component  
)

system.time(                                                # 24 seconds with time varying survival and 4 chains
  fit2 <- fit2$sample(stan.dat2,iter_warmup=1000,iter_sampling = ni, chains=nc ) # sampling(fit1,stan.dat,iter=ni,chains=nc)      # 12 seconds to run with no hierarchical component
)

# small number of divergent transitions...

draws1 = fit$draws(format="draws_df")
draws2 = fit2$draws(format="draws_df")   # has transience term...

saveRDS(draws1,sprintf("output/%s_%s_stan.rds",stan.model,obj) )
saveRDS(draws2,sprintf("output/%s_%s_stan.rds",stan.model2,obj) )

# draws1 = readRDS(sprintf("output/%s_%s_stan.rds",stan.model,obj))

# launch_shinystan(testfit)
fit   # stan- mean survival from 0.76 to 0.83
# fit2    # same survival for transient and later- 

# rstan::stan_diag(testfit)
# rstan::stan_plot(testfit,pars=c("p"),ci_level = 0.80)

# ss = extract(fit)

ss = draws1
ss2 = draws2

fit=draws1
fit2 = draws2

### visualizations ----------

color_scheme_set("viridis")
mcmc_trace(fit, pars = c("phi0_mean"))

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("phi[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

mean(fit$phi0_mean)  # mean of 0.79 for phi_t with all band data
mean(fit2$phi0_mean)
mean(fit2$phitr1_mean)  # still mean of around 0.79

mcmc_hist(
  fit,
  pars=c("phi0_mean"),
  bins=20
)

mcmc_hist(
  fit2,
  pars=c("phi0_mean"),
  bins=20
)

mcmc_dens_overlay(
  fit,
  pars=c("phi0_mean")
)

mcmc_areas(
  fit, 
  pars = paste0("p[",1:(nyears-1),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

mcmc_areas(
  fit, 
  pars = paste0("phi[",1:(nyears-1),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

# names(fit2)
# mcmc_areas(
#   fit2, 
#   pars = paste0("phi[",1:(nyears-2),"]"),
#   prob = 0.8, # 80% intervals
#   prob_outer = 0.99, # 99%
#   point_est = "mean"
# )

color_scheme_set("gray")
p <- mcmc_scatter(fit, pars = c("fit1", "fit2"), 
             size = 2, alpha = 0.5) 

# p <- mcmc_hex(testfit, pars = c("fit1", "fit2"))

png(sprintf("%s/gof1_%s_%s.png",figsdir,stan.model,obj),5,4,units = "in",res=300)
p +
  geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
  labs(x='Discrepancy, real data',
       y='Discrepancy, sim data') 
dev.off()
mean(ss$fit2>ss$fit1)   # Pval of 0.01 for phidot model. Bayes p-val of 0.1 for phit pt model (okay, not great though) Best we can do?

mean(ss2$phi0_mean)
quantile(ss2$phi0_mean,c(0.05,0.5,0.95))   # quantiles on base survival
# 5%       50%       95% 
# 0.7536754 0.7883761 0.8311666    # for full model

mean(ss2$phitr1_mean)
quantile(ss2$phitr1_mean,c(0.05,0.5,0.95))   # quantiles on base survival

these=paste0("phi[",1:28,"]")
q1 <- t(sapply(these,function(t) quantile(fit[[t]],c(0.05,0.5,0.95)) ))
# q2 <- t(apply(mod$sims.list[["phi2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))

png(sprintf("%s/survbytime_new_%s_%s.png",figsdir,stan.model,obj),5,4,units = "in",res=300)
tyears <- years[-c(length(years)-1,length(years))]
Hmisc::errbar(tyears-0,q1[1:(nyears-2),2],q1[1:(nyears-2),3],q1[1:(nyears-2),1],ylab="Phi",xlab="years",ylim=c(0.4,1),col="darkred",errbar.col = "darkred")
# Hmisc::errbar(tyears+0.2,q2[1:(nyears-2),2],q2[1:(nyears-2),3],q2[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# legend(2006,.8,bty="n",col=c("darkred","darkblue"),pch=c(20,20),legend=c("Year of first cap","All other years"))
dev.off()

mean(q1[1:(nyears-1),2])   # mean survival of 0.777   # first year survival is higher...  (aging?)  (0.75 for mispillion)


## Model2: basic CJS, banding data plus resights ------------------
   # not used: deleted in this version (see previous code versions to resurrect) 

## Model 3: only use inds banded and leg-flagged in DB ---------------
#             only use resight data for recaps, only use banding data for initial captures...

### Set global params ---------

region = "all"    # "nj"  #    #  "de", "mispill
capdf = "flagged"  # "all"  # 
remove_singlets = T     
if(remove_singlets) rm = "cor" else rm = "uncor"

if(capdf == "all") part1 = "banddf" else if(capdf=="flagged") part1 = "banddf_f" else part1=NA
if(region=="all") obj1 = part1 else obj1=paste0(part1,"_",region) 
if(region=="all") obj2 = "resightdf" else obj2=paste0("resightdf_",region) 

thisbanddat <- get(obj1)
thisresightdat <- get(obj2)  #  resightdf   #  resightdf_nm   # resight_mispill    #  

### Set up model ----------

years <- sort(unique(thisresightdat$YEAR ) )
# years <- c(min(years)-1,years)  # start with birds marked in 2003- almost no resighting occurred in 2003 (and only in DE)
nyears <- length(years)     # 23 yrs of data (22 years of data for NJ)

banddf2 <- subset(thisbanddat,YEAR%in%years)   # only flagged birds captured since 2003
min(banddf2$YEAR)   # start in 2003

inds <- sort(unique(c(banddf2$BirdID)))   # only use birds banded in DB
ninds <- length(inds)            # 17485 unique birds marked and flagged in DB since 2003

# make caphist for CJS model

## run some checks
# temp1 <- subset(banddf2,YEAR==2002)
# tempinds <- sort(unique(temp1$BirdID))   # birds banded in 2002
# tempinds%in%sort(unique(resightdf$BirdID))   # several were resighted
# tempndx = tempinds[tempinds%in%sort(unique(resightdf$BirdID))]
# temp <- subset(resightdf,BirdID%in%tempndx)
# table(resightdf$YEAR)

caphist <- matrix(0,nrow=ninds,ncol=nyears)   # NOTE: takes a minute or two to run this

if(remove_singlets){
  i=4
  for(i in 1:ninds){
    temp1 <- subset(banddf2,BirdID==inds[i])[1,]
    firstyr <- temp1$YEAR
    caphist[i,match(firstyr,years)] <- 1
    temp2 <- subset(thisresightdat ,(BirdID==inds[i])&(YEAR>firstyr))
    if(nrow(temp2)>0){
      temp3 <- table(temp2$YEAR)
      if(any(temp3>1)){
        theseyrs <- sort(as.numeric(names(temp3[temp3>1])))
        caphist[i,match(theseyrs,years)] <- 1
      }
    }
  }
}else{
  i=4
  for(i in 1:ninds){
    temp1 <- subset(banddf2,BirdID==inds[i])[1,]
    firstyr <- temp1$YEAR
    caphist[i,match(firstyr,years)] <- 1
    temp2 <- subset(thisresightdat ,(BirdID==inds[i])&(YEAR>firstyr))
    if(nrow(temp2)>0){
      temp3 <- table(temp2$YEAR)
      if(any(temp3>0)){
        theseyrs <- sort(as.numeric(names(temp3[temp3>0])))
        caphist[i,match(theseyrs,years)] <- 1
      }
    }
  }
}

caphist <- IPMbook::cleanCH(caphist)
saveRDS(caphist,sprintf("output/caphist_new_%s_%s.rds",obj2,rm))

# caphist <- readRDS(sprintf("output/caphist_new_%s_%s.rds",obj2,rm))

ninds <- dim(caphist)[1]
nrow(caphist)

# write INP file
temp <- do.call(c,lapply(1:nrow(caphist),function(t) paste0(paste(caphist[t,],collapse="")," 1;\n"  ) ))
cat(do.call(paste,list(temp,collapse="")),file=sprintf("bandresight_new_%s_%s.inp",obj2,rm) )

# run ucare tests
test3sr(as.matrix(caphist),rep(1,times=nrow(caphist)))   # very strong transience detected
test2ct(as.matrix(caphist),rep(1,times=nrow(caphist)))   # very strong 'trap dependence' detected
test3sm(as.matrix(caphist),rep(1,times=nrow(caphist)))   # overdispersion detected
test2cl(as.matrix(caphist),rep(1,times=nrow(caphist)))   # strong overdispersion detected...                   

# subset(banddf,BirdID==inds[length(inds)])
# temp <- subset(resightdf,BirdID==inds[length(inds)])

# temp <- caphist[apply(caphist,1,sum)>2,]  # check


### run stan model ----------

marr_age2 <- marrayAge(caphist,age=1,mAge=2)
# dim(marr_age2)
marr1 <- marr_age2[,,1]
Rvec1 <- rowSums(marr1)
marr2 <- marr_age2[,,2]
Rvec2 <- rowSums(marr2)

# marr_age3 <- marrayAge(caphist,age=1,mAge=3)
# marr1 <- marr_age3[,,1]
# Rvec1 <- rowSums(marr1)
# marr2 <- marr_age3[,,2]
# Rvec2 <- rowSums(marr2)
# marr3 <- marr_age3[,,3]
# Rvec3 <- rowSums(marr3)

stan.dat <- list(
  marr1=marr1,
  marr2=marr2,
  #marr3=marr3,
  nyears=dim(marr1)[2]
)
stan.dat

stan.model = "CJS_bandresight_db5"
fit1 <- cmdstan_model(sprintf("rcode/%s.stan",stan.model)) # stan_model(sprintf("rcode/%s.stan",stan.model),model_name = sprintf("%s_%s_%s",stan.model,obj2,rm) )  # CJS_bandonly.stan is the phidot model

# MCMC settings
ni <- 2000
nc <- 4                                                 # 85 seconds with 3 marrays
system.time(                                           # 35-38 seconds with posterior predictive checks                                         
  fit <- fit1$sample(stan.dat,chains=nc,iter_warmup = 1000,iter_sampling = ni) #sampling(fit1,stan.dat,iter=ni,chains=nc)      # 33-35 seconds 2000 reps with time varying survival and 4 chains
)
fit   # tiny number of divergent transitions (<1/1000) 

draws=fit$draws(format="draws_df")
fit=draws
saveRDS(fit,sprintf("output/%s_%s_%s_stan_new.rds",stan.model,obj2,rm) )

# launch_shinystan(testfit)

ss <- draws #extract(fit)

   # for debugging
# stanmod <- readLines(sprintf("rcode/%s.stan",stan.model))
# stanmod <- stanmod[stanmod != ""]
# stanmod[104:106] ## what rstan calls line xx:


### visualizations ----------

color_scheme_set("viridis")
mcmc_trace(fit, pars = c("phi_mean"))

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_prev1[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_prev2[",1:(nyears-2),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_noprev[",1:(nyears-3),"]"),
  prob = 0.8,
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("phi[",1:(nyears-2),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("phi_tr1[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

# color_scheme_set("red")
# bayesplot::mcmc_intervals(
#   fit,
#   pars = paste0("phi_tr2[",1:(nyears-2),"]"), 
#   prob = 0.8,  
#   prob_outer = 0.99
# )

mean(ss$phi_mean)  # mean of 79% survival   ## 77% after accounting for time-dependent transient surv

mcmc_hist(
  fit,
  pars=c("phi_mean"),
  bins=20
)

mcmc_dens_overlay(
  fit,
  pars=c("phi_mean")
)

mcmc_dens_overlay(
  fit,
  pars=c("phi_sd_t")
)

mean(ss$phitr1_mean)  # mean of 67% survival on first capture 

# mean(ss$phitr2_mean)  # mean of 82% survival at second year

mcmc_hist(
  fit,
  pars=c("phitr1_mean"),
  bins=20
)

# mcmc_hist(
#   fit,
#   pars=c("phitr2_mean"),
#   bins=20
# )

mcmc_dens_overlay(
  fit,
  pars=c("phitr_sd_t")
)

mcmc_areas(
  fit, 
  pars = paste0("phi[",1:(nyears-2),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

mcmc_areas(   # transients
  fit, 
  pars = paste0("phi_tr1[",1:(nyears-1),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

# mcmc_areas(   # transients
#   fit, 
#   pars = paste0("phi_tr2[",1:(nyears-2),"]"),
#   prob = 0.8, # 80% intervals
#   prob_outer = 0.99, # 99%
#   point_est = "mean"
# )

ss$fit1_1
ss$fit1_2
ss$fit2_1
ss$fit2_2

color_scheme_set("gray")
p1 <- mcmc_scatter(fit, pars = c("fit1_1", "fit2_1"), 
                  size = 2, alpha = 0.5) 
p2 <- mcmc_scatter(fit, pars = c("fit1_2", "fit2_2"), 
                   size = 2, alpha = 0.5) 
# p3 <- mcmc_scatter(fit, pars = c("fit1_3", "fit2_3"), 
#                    size = 2, alpha = 0.5)

# p <- mcmc_hex(testfit, pars = c("fit1", "fit2"))

png(sprintf("%s/gof1_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
p1 +
  geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
  labs(x='Discrepancy, real data',
       y='Discrepancy, sim data') 
dev.off()
mean(ss$fit2_1>ss$fit1_1)   # Bayes p-val of 0.17  # now 0.09

png(sprintf("%s/gof2_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
p2 +
  geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
  labs(x='Discrepancy, real data',
       y='Discrepancy, sim data') 
dev.off()
mean(ss$fit2_2>ss$fit1_2)   # Bayes p-val of 0.01 - not great...

# png(sprintf("%s/gof2_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
# p3 +
#   geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
#   labs(x='Discrepancy, real data',
#        y='Discrepancy, sim data') 
# dev.off()
# mean(ss$fit2_3>ss$fit1_3)   # Bayes p-val of 0.01 - not great...


hist(ss$phi_mean)
mean(ss$phi_mean)
quantile(ss$phi_mean,c(0.05,0.5,0.95))   # quantiles on base survival
# 5%       50%       95% 
# 0.7526656 0.7889803 0.8360440    # nj: 0.7582322 0.7735728 0.7881388

# names(ss)
mean(ss$phitr1_mean)
quantile(ss$phitr1_mean,c(0.05,0.5,0.95))   # quantiles on transient survival

names(ss)
these_rs = paste0("phi[",1:(nyears-2),"]")
q1 <- t(sapply(these_rs,function(t) quantile(ss[[t]],c(0.05,0.5,0.95)) ))
# q2 <- t(apply(mod$sims.list[["phi2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
dim(q1)

  # note: fix year
png(sprintf("%s/survbytime_new_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
tyears <- years[-c(length(years)-1,length(years))]; length(tyears)
Hmisc::errbar(tyears-0,q1[1:(nyears-2),2],q1[1:(nyears-2),3],q1[1:(nyears-2),1],ylab="Phi",xlab="years",ylim=c(0.6,0.95),col="darkred",errbar.col = "darkred")
# Hmisc::errbar(tyears+0.2,q2[1:(nyears-2),2],q2[1:(nyears-2),3],q2[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# legend(2006,.8,bty="n",col=c("darkred","darkblue"),pch=c(20,20),legend=c("Year of first cap","All other years"))
dev.off()

mean(q1[1:(nyears-2),2])   # mean survival of 0.777   # first year survival is higher...  (aging?)  (0.75 for mispillion)


# plot survival over time (transient)
names(ss)
these_rs = paste0("phi_tr1[",1:(nyears-1),"]")
q1 <- t(sapply(these_rs,function(t) quantile(ss[[t]],c(0.05,0.5,0.95)) ))
# q2 <- t(apply(mod$sims.list[["phi2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
# q3 <- t(apply(mod$sims.list[["phi3"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
png(sprintf("%s/survtrbytime_new_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
tyears <- years[-c(length(years))]
Hmisc::errbar(tyears-0,q1[1:(nyears-1),2],q1[1:(nyears-1),3],q1[1:(nyears-1),1],ylab="Phi_tr",xlab="years",ylim=c(0.3,1),col="darkred",errbar.col = "darkred")
# Hmisc::errbar(tyears+0,q2[1:(nyears-2),2],q2[1:(nyears-2),3],q2[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# Hmisc::errbar(tyears+0.2,q3[1:(nyears-2),2],q3[1:(nyears-2),3],q3[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# legend(2006,.6,bty="n",col=c("darkred","darkblue"),pch=c(20,20),legend=c("Year of first cap","All other years"))
dev.off()

nyears=21
mean(q1[2:(nyears-1),2])   # mean survival of 0.66 for non-mispillion (0.86 with misreads), 0.77(check) for mispillion (and good fit) with many years higher than that.. showing increase over time?
# mean(q3[2:(nyears-1),2])




##### THIS SECTION NOT UPDATED -----------

### plot survival for misreads vs no-misreads [NOT DONE YET]

mod <- readRDS("output/CJS_bandresight_db_misreads.rds")
sims <- mod$sims.list
q1_misreads <- t(apply(sims[["phi"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))

mod <- readRDS("output/CJS_bandresight_db.rds")
sims <- mod$sims.list
q1_corrected <- t(apply(sims[["phi"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))



tyears <- years[-c(length(years)-1,length(years))]

png(sprintf("%s/survbytime_mr_db_misreadvscorrected2.png",figsdir),8,4,units = "in",res=600)
par(mfrow=c(1,2))
par(mai=c(0.8,0.8,0.1,0.1))
Hmisc::errbar(tyears-0,q1_corrected[1:(nyears-2),2],q1_corrected[1:(nyears-2),3],q1_corrected[1:(nyears-2),1],ylab="Phi",xlab="Years",ylim=c(0.6,1),col="darkred",errbar.col = "darkred",xlim=c(2003,2021.5))
par(mai=c(0.8,0.1,0.1,0.8))
Hmisc::errbar(tyears-0.25,q1_corrected[1:(nyears-2),2],q1_corrected[1:(nyears-2),3],q1_corrected[1:(nyears-2),1],ylab="",xlab="Years",ylim=c(0.6,1),col=makeTransparent("darkred"),errbar.col = makeTransparent("darkred"),xlim=c(2003,2021.5),yaxt="n")
Hmisc::errbar(tyears+0.25,q1_misreads[1:(nyears-2),2],q1_misreads[1:(nyears-2),3],q1_misreads[1:(nyears-2),1],add=T,pch=15,col="darkblue",errbar.col = "darkblue")
# Hmisc::errbar(tyears+0.2,q3[1:(nyears-2),2],q3[1:(nyears-2),3],q3[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
legend(2005,.7,bty="n",col=c(makeTransparent("darkred"),"darkblue"),pch=c(20,15),legend=c("Corrected","Including pot. misreads"))
dev.off()

mean(q1_corrected[,2])

# plot detection probability over time

names(ss)

q1 <- t(apply(ss[["p_noprev"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
q2 <- t(apply(ss[["p_prev1"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
q3 <- t(apply(ss[["p_prev2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
png(sprintf("%s/pbytime_mr_db_nj.png",figsdir),5,4,units = "in",res=300)
tyears <- years[-c(length(years))]
Hmisc::errbar(tail(tyears,nyears-3)-0.2,q1[1:(nyears-3),2],q1[1:(nyears-3),3],q1[1:(nyears-3),1],ylab="P",xlab="years",ylim=c(0,1),col="darkred",errbar.col = "darkred", xlim=c(min(years),max(years)))
Hmisc::errbar(tyears+0,q2[1:(nyears-1),2],q2[1:(nyears-1),3],q2[1:(nyears-1),1],add=T,col="darkblue",errbar.col = "darkblue")
Hmisc::errbar(tail(tyears,nyears-2)+0.2,q3[1:(nyears-2),2],q3[1:(nyears-2),3],q3[1:(nyears-2),1],add=T,col="darkgreen",errbar.col = "darkgreen")
legend(2006,.35,bty="n",col=c("darkred","darkgreen","darkblue"),pch=c(20,20,20),legend=c("Not seen recently","Seen 2 yrs ago","Seen last year"))
dev.off()

## interesting- the double-trap-effect model seems to fit better, but I'm not sure it makes sense. And the survival estimates are much higher (with potential misread errors I think...)!!

## Model 5: REKN CJS models with covariates -------------------

### Set global params ---------

region =  "all"    #  "nj"  #    #  "de", "mispill
capdf = "flagged"  # "all"  # 
remove_singlets = T     
if(remove_singlets) rm = "cor" else rm = "uncor"

if(capdf == "all") part1 = "banddf" else if(capdf=="flagged") part1 = "banddf_f" else part1=NA
if(region=="all") obj1 = part1 else obj1=paste0(part1,"_",region) 
if(region=="all") obj2 = "resightdf" else obj2=paste0("resightdf_",region) 

thisbanddat <- get(obj1)
thisresightdat <- get(obj2)  #  resightdf   #  resightdf_nm   # resight_mispill    #  
years <- sort(unique(thisresightdat$YEAR ) )
# years <- c(min(years)-1,years)  # start with birds marked in 2003- almost no resighting occurred in 2003
nyears <- length(years)     # 22 years of data (23 for DE included)

### Set up data ---------

# caphist = readRDS(sprintf("output/caphist_new_%s_%s.rds","resightdf_nj","cor"))  # load the right capture history
caphist = readRDS(sprintf("output/caphist_new_%s_%s.rds","resightdf","cor"))  # load the right capture history

dim(caphist)
marr_age <- marrayAge(caphist,age=1,mAge=2)
# dim(marr_age)
marr1 <- marr_age[,,1]
Rvec1 <- rowSums(marr1) 
marr2 <- marr_age[,,2]
Rvec2 <- rowSums(marr2) 

### Set up model ----------

    ## get capture history and other setup vars from this block in model 3

ninds <- dim(caphist)[1]
nrow(caphist)

### Prepare covars ----------
years
length(years)  # 22 years using NJ data (23 using full data)
covars_df2 <- subset(covars_df,Year%in%years)
nrow(covars_df2)
covars_df2$Year

names(covars_df2)  # hsc_racovars_df

cov = "NJ_CPUE2"  # "NJ_CPUE"   # "DE_CPUE2"  # "DE_CPUE"  # "VT_CPUE2" # "VT_CPUE"   # "VT_TOT"  # "VT_N"  #   "HSC_CMSA2"   # "EGGDENS5_log"    # 

hsc_raw <- as.numeric(covars_df2[[cov]])

# hsc_raw <- as.numeric(covars_df2$HSC_CMSA2)  # try new CMSA data
# hsc_raw <- as.numeric(covars_df2$VT_CPUE)  # covars_df2$HSC_VT # covars_df2$HSC_CMSA #
# hsc_raw <- as.numeric(covars_df2$SURF_EGG_DENS1)

# hsc_raw <- as.numeric(covars_df2$EGGDENS5_log)   # this is the corrected egg dens (Eggdens4 is for may only, eggdens3 is for full dataset, eggdens5 is for only original sites)
hist(hsc_raw)  # determine if there's a need for a log transform
hsc_log <- hsc_raw  #  log(hsc_raw+1) #log(hsc_raw+0.01) # hsc_raw 
hsc_log <- log(hsc_raw+1)
hist(hsc_log)
hsc_mean <- mean(hsc_log,na.rm=T)
hsc_sd <- sd(hsc_log,na.rm=T)
hsc <- (hsc_log-hsc_mean)/hsc_sd   # covariate to use

### run stan model ----------

stan.dat <- list(
  nyears=dim(marr1)[2],
  marr1=marr1,
  marr2=marr2,
  nhsc_nm = length(na.omit(hsc)),
  nhsc_m = length(which(is.na(hsc))), 
  hsc_nm = as.numeric(na.omit(hsc))  
)
# stan.dat

stan.model = "CJS_bandresight_db_cov2"
fit1 <- cmdstan_model(sprintf("rcode/%s.stan",stan.model))   #  stan_model(sprintf("rcode/%s.stan",stan.model),model_name = sprintf("%s_%s_%s",stan.model,obj2,rm) )  

# MCMC settings
ni <- 2000
nc <- 4                                                 # 85 seconds with 3 marrays
system.time(                                           # 35-38 seconds with posterior predictive checks                                         
  fit <- fit1$sample(stan.dat,chains=nc,iter_warmup = 1000,iter_sampling = ni) # sampling(fit1,stan.dat,iter=ni,chains=nc)      # 33-35 seconds 2000 reps with time varying survival and 4 chains
)

fit

draws = fit$draws(format="draws_df")

saveRDS(draws,sprintf("output/%s_%s_%s_%s_stan_new.rds",stan.model,obj2,cov,rm) )

# draws = readRDS(sprintf("output/%s_%s_%s_stan_new_cmsa.rds",stan.model,obj2,rm))

# for debugging
# stanmod <- readLines(sprintf("rcode/%s.stan",stan.model))
# stanmod <- stanmod[stanmod != ""]
# stanmod[92] ## what rstan calls line xx:


# launch_shinystan(testfit)
fit = draws
ss = draws
# ss <- extract(fit)

ss$hsc_eff

### visualizations ----------

color_scheme_set("viridis")
mcmc_trace(fit, pars = c("phi_mean"))

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_prev1[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_prev2[",1:(nyears-2),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("p_noprev[",1:(nyears-3),"]"),
  prob = 0.8,
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("phi[",1:(nyears-2),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

color_scheme_set("red")
bayesplot::mcmc_intervals(
  fit,
  pars = paste0("phi_tr1[",1:(nyears-1),"]"), 
  prob = 0.8,  
  prob_outer = 0.99
)

mean(ss$phi_mean)  # mean of 79% survival   ## 77% after accounting for time-dependent transient surv for NJ

mcmc_hist(
  fit,
  pars=c("phi_mean"),
  bins=20
)

mcmc_dens_overlay(
  fit,
  pars=c("phi_mean")
)

mcmc_dens_overlay(
  fit,
  pars=c("phi_sd_t")
)

mcmc_dens_overlay(
  fit,
  pars=c("hsc_eff")
)

mean(fit$hsc_eff)
quantile(fit$hsc_eff,c(0.05,0.5,0.95))  

mean(fit$hsc_eff_tr)
quantile(fit$hsc_eff_tr,c(0.05,0.5,0.95))  

sum(fit$hsc_eff>0)/length(fit$hsc_eff)   # 95.25% posterior above 0.  Not as good as before but still worth reporting.  

### okay- stronger effect if only use the original sites.

mcmc_dens_overlay(
  fit,
  pars=c("hsc_eff_tr")
)

mean(ss$phitr1_mean)  # mean of 67% survival on first capture 

# mean(ss$phitr2_mean)  # mean of 82% survival at second year

mcmc_hist(
  fit,
  pars=c("phitr1_mean"),
  bins=20
)

# mcmc_hist(
#   fit,
#   pars=c("phitr2_mean"),
#   bins=20
# )

mcmc_dens_overlay(
  fit,
  pars=c("phitr_sd_t")
)

mcmc_areas(
  fit, 
  pars = paste0("phi[",1:(nyears-2),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

mcmc_areas(   # transients
  fit, 
  pars = paste0("phi_tr1[",1:(nyears-1),"]"),
  prob = 0.8, # 80% intervals
  prob_outer = 0.99, # 99%
  point_est = "mean"
)

ss$fit1_1
ss$fit1_2
ss$fit2_1
ss$fit2_2

color_scheme_set("gray")
p1 <- mcmc_scatter(fit, pars = c("fit1_1", "fit2_1"), 
                   size = 2, alpha = 0.5) 
p2 <- mcmc_scatter(fit, pars = c("fit1_2", "fit2_2"), 
                   size = 2, alpha = 0.5) 
# p3 <- mcmc_scatter(fit, pars = c("fit1_3", "fit2_3"), 
#                    size = 2, alpha = 0.5)

# p <- mcmc_hex(testfit, pars = c("fit1", "fit2"))

png(sprintf("%s/gof1_new_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
p1 +
  geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
  labs(x='Discrepancy, real data',
       y='Discrepancy, sim data') 
dev.off()
mean(ss$fit2_1>ss$fit1_1)   # Bayes p-val of 0.17

png(sprintf("%s/gof2_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
p2 +
  geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
  labs(x='Discrepancy, real data',
       y='Discrepancy, sim data') 
dev.off()
mean(ss$fit2_2>ss$fit1_2)   # Bayes p-val of 0.01 - not great...

# png(sprintf("%s/gof2_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
# p3 +
#   geom_abline(slope=1,intercept = 0, linetype = "dashed", color="Red", lwd=2) +
#   labs(x='Discrepancy, real data',
#        y='Discrepancy, sim data') 
# dev.off()
# mean(ss$fit2_3>ss$fit1_3)   # Bayes p-val of 0.01 - not great...

quantile(ss$phi_mean,c(0.05,0.5,0.95))   # quantiles on base survival
# 5%       50%       95% 
# 0.7526656 0.7889803 0.8360440 

q1 <- t(apply(ss[["phi"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
# q2 <- t(apply(mod$sims.list[["phi2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))

# note: fix year
png(sprintf("%s/survbytime_new_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
tyears <- years[-c(length(years)-1,length(years))]
Hmisc::errbar(tyears-0,q1[1:(nyears-2),2],q1[1:(nyears-2),3],q1[1:(nyears-2),1],ylab="Phi",xlab="years",ylim=c(0.6,0.9),col="darkred",errbar.col = "darkred")
# Hmisc::errbar(tyears+0.2,q2[1:(nyears-2),2],q2[1:(nyears-2),3],q2[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# legend(2006,.8,bty="n",col=c("darkred","darkblue"),pch=c(20,20),legend=c("Year of first cap","All other years"))
dev.off()

mean(q1[1:(nyears-2),2])   # mean survival of 0.777   # first year survival is higher...  (aging?)  (0.75 for mispillion)


# plot survival over time

these_rs
q1 <- t(sapply(these_rs,function(t) quantile(ss[[t]],c(0.05,0.5,0.95)) ))
# q2 <- t(apply(mod$sims.list[["phi2"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
# q3 <- t(apply(mod$sims.list[["phi3"]],2,function(t) quantile(t,c(0.05,0.5,0.95)) ))
png(sprintf("%s/survtrbytime_new_%s_%s_%s.png",figsdir,stan.model,obj2,rm),5,4,units = "in",res=300)
tyears <- years[-c(length(years)-1,length(years))]
Hmisc::errbar(tyears-0,q1[1:(nyears-2),2],q1[1:(nyears-2),3],q1[1:(nyears-2),1],ylab="Phi",xlab="years",ylim=c(0.3,0.9),col="darkred",errbar.col = "darkred")
# Hmisc::errbar(tyears+0,q2[1:(nyears-2),2],q2[1:(nyears-2),3],q2[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# Hmisc::errbar(tyears+0.2,q3[1:(nyears-2),2],q3[1:(nyears-2),3],q3[1:(nyears-2),1],add=T,col="darkblue",errbar.col = "darkblue")
# legend(2006,.6,bty="n",col=c("darkred","darkblue"),pch=c(20,20),legend=c("Year of first cap","All other years"))
dev.off()

mean(q1[2:(nyears-2),2])   # mean survival of 0.66 for non-mispillion (0.86 with misreads), 0.77(check) for mispillion (and good fit) with many years higher than that.. showing increase over time?
# mean(q3[2:(nyears-1),2])













jagsUI::traceplot(mod,"phi0")    # convergence better now... 
jagsUI::densityplot(mod,"phi0")    # convergence better now...
# jagsUI::traceplot(mod,"phi20")
# jagsUI::traceplot(mod,"phi30")
# jagsUI::traceplot(mod,"phi.tsd") 
jagsUI::traceplot(mod,"phitr")    # lower than baseline with corrected numbers (and more rigorously correcting for misreads)
# jagsUI::traceplot(mod,"ptr") 

jagsUI::traceplot(mod,"phi[15]")    # last 3 years extremely high survival, low detection probability
# jagsUI::traceplot(mod,"phi2[12]")    # 
jagsUI::traceplot(mod,"phi.teff[15]")    # early years above zero, later years below. Clear negative trend
# jagsUI::traceplot(mod,"phitr.teff[15]")
# jagsUI::traceplot(mod,"tr_eff")
jagsUI::traceplot(mod,"phi.tsd")
# jagsUI::traceplot(mod,"phitr.tsd")
jagsUI::traceplot(mod,"p_prev[15]")
jagsUI::traceplot(mod,"p_prev2[15]")
jagsUI::traceplot(mod,"p_noprev[15]")
# jagsUI::traceplot(mod,"p_prev2[15]")

jagsUI::traceplot(mod,"phi.hsceff")
round(quantile(sims$phi.hsceff,c(0.5,0.025,0.975)),2)

png(sprintf("%s/hsc_eggdens_eff_plot_cjs_db_nj.png",figsdir),width=4,height=4,units="in",res=300)
jagsUI::densityplot(mod,"phi.hsceff")
dev.off()



### Visualize effect of HSC on REKN survival -------------

newdata <- data.frame(
  hsc = seq(min(hsc,na.rm=T),max(hsc,na.rm=T),length=50)
)

temp <- sapply(1:nrow(newdata),function(t) plogis(qlogis(mod$sims.list$phi0) + mod$sims.list$phi.hsceff*newdata$hsc[t]) )
temp2 <- t(apply(temp,2,function(t) quantile(t,c(0.5,0.025,0.975))))
newdata <- cbind(newdata,temp2)
names(newdata) <- c("hsc","med","lb","ub")
newdata$hsc2 <- exp(newdata$hsc*hsc_sd+hsc_mean)/1000

covars_df2$EGGDENS2 <- exp(as.numeric(covars_df2$EGGDENS2_log))/1000
library(ggplot2)
library(cowplot)

gg1 = ggplot(newdata,aes(hsc2,med))+
  coord_trans(x="log") +
  geom_ribbon(aes(ymin=lb,ymax=ub),fill=gray(0.7)) +
  geom_rug(data=covars_df2,aes(x=EGGDENS2),inherit.aes = FALSE) +
  geom_path() +
  labs(x="Surface egg density, NJ (thousands per m2)",y="REKN survival",subtitle = "(only NJ REKN data used)")
gg1

gg2 = ggplot(newdata,aes(hsc2,med))+
  # coord_trans(x="log") +
  geom_ribbon(aes(ymin=lb,ymax=ub),fill=gray(0.7)) +
  geom_rug(data=covars_df2,aes(x=EGGDENS2),inherit.aes = FALSE) +
  geom_path() +
  labs(x="Surface egg density, NJ (thousands per m2)",y="REKN survival",subtitle = "(only NJ REKN data used)")
gg2

png("figs/eggdens_vs_surv_nj2.png",4,5,units = "in",res=300)
cowplot::plot_grid(gg1,gg2,nrow=2,labels="auto")
dev.off()
### Try visualizing REKN survival over time, along with HSC indices...   ------------

# mod <- readRDS("output/CJS_bandresight_db.rds")
mod <- readRDS("output/CJS_bandresight_db_cov_eggdens1_nm.rds")
sims <- mod$sims.list

png("figs/REKNsurv_by_time_withHSC_eggdens1_nm.png",5,5,units = "in",res=300)
par(mfrow=c(2,1))
t1 <- t(apply(sims$phi,2,function(t) quantile(t,probs=c(0.025,0.5,0.975))))
par(mai=c(0.4,0.8,0.1,0.1))
errbar(allyears[-nyears],t1[,2],t1[,3],t1[,1],ylab="Phi",xlab="Year")
lines(allyears[-nyears],t1[,2])
par(mai=c(1,0.8,0.1,0.1))
# plot(allyears[-nyears],covars_df2$HSC_CMSA[-nyears],type="l",col="brown",ylab="HSC abund",xlab="Year")
plot(allyears[-nyears],log(covars_df2$SURF_EGG_DENS1[-nyears]+1),type="l",col="brown",ylab="Egg Dens",xlab="Year")
# lines(allyears[-nyears],covars_df2$HSC_VT[-nyears],lty=2,lwd=2,col="darkblue")
# legend("topleft",bty="n",col=c("brown","darkblue"),lty=c(1,2),lwd=c(1,2),legend=c("CMSA","VT"))
dev.off()

# 


# Simulated data tests  ----------------

# IPMbook::simPop()

n.occ <- 20
marked <- rep(2000,n.occ-1)
phi <- rep(0.8,n.occ-1)
p <- rep(0.5,n.occ-1)
PHI <- matrix(phi,ncol=n.occ-1,nrow=sum(marked))
P <- matrix(p,ncol=n.occ-1,nrow=sum(marked))
simul.cjs <- function(PHI,P,marked){
  n.occ <- dim(PHI)[2]+1
  CH <- matrix(0,ncol=n.occ,nrow=sum(marked))
  mark.occ <- rep(1:length(marked),marked[1:length(marked)])
  for(i in 1:sum(marked)){
    CH[i,mark.occ[i]] <- 1
    if(mark.occ[i]==n.occ) next
    for(t in (mark.occ[i]+1):n.occ){
      sur <- rbinom(1,1,PHI[i,t-1])
      if(sur==0) break
      rp <- rbinom(1,1,P[i,t-1])
      if(rp==1) CH[i,t] <- 1
    }
  }
  return(CH)
}
ch <- simul.cjs(PHI,P,marked)
marr.sim2 <- marray(ch)

Rvec <- rowSums(marr.sim2) 

jags.dat <- list(
  marr=marr.sim2,
  nyears=dim(marr.sim2)[2],
  r = Rvec
)

## very poor fit..  try variable survival?  try transient model?


inits <- function(){
  list(
    phi0=runif(1,0,1),
    # tr0=runif(1,0,1),
    # phi=runif(dim(marr)[2]-1,0.7,0.9),
    # phi.sd = runif(1,0.5,1),
    p=runif(dim(marr.sim2)[2]-1,0,1)
  )
}
parameters <- c("phi0","p","fit","fit.new")  #"tr0",

# MCMC settings
ni <- 10000
nt <- 3
nb <- 5000
nc <- 3

# ?jags

#jagsfile="rcode/CJS_phitr_pt.txt"
jagsfile="rcode/CJS_phi0_pt.txt"

mod <- jags(jags.dat, inits, parameters, jagsfile,
            n.chains=nc, n.adapt=1000, n.iter=ni, n.burnin=nb, n.thin=nt,
            parallel=TRUE, n.cores=3, DIC=TRUE)

sims <- mod$sims.list

jagsUI::traceplot(mod,"phi0")
# jagsUI::traceplot(mod,"tr0")
jagsUI::densityplot(mod,"phi0")

jagsUI::traceplot(mod,"p[10]")

plot(sims$fit,sims$fit.new,xlab="Discrepancy, real data",
     ylab="Discrepancy, simulated data",
     las=1,bty="n")   # ,xlim=c(0,2200),ylim=c(0,2200)
abline(0,1,col="black",lwd=2)




# Useful summaries for ms  ----------------


## Fraction of data that are singlet observations

library(tidyverse)
names(resightdf)
temp1 <- resightdf %>% 
  group_by(BirdID,YEAR) %>% 
  summarise(nobs=n())
temp1$singlet <- ifelse(temp1$nobs==1,1,0)
temp1$nonsinglet <- ifelse(temp1$nobs>1,1,0)
nrow(resightdf)  # 264,185 total resighting observations
sum(temp1$singlet)  # 23,942 singlet observations
sum(temp1$nonsinglet)
sum(temp1$singlet)/nrow(resightdf)  # 9% of total observations are singlets

sum(temp1$singlet)/nrow(temp1)  # 38% of total 

temp2 <- temp1 %>% 
  group_by(YEAR) %>% 
  summarize(
    totobs = sum(nobs),
    singlets = sum()
  )

# try running analysis with only the singlet observations (per Ben's suggestion) --------------

thisbanddat <-  banddf_f   # banddf_nj  #  banddf_nm  #   banddf_mispill   #   banddf_mispill   #  banddf_nm  #   
thisresightdat <- resightdf   #  resightdf_nj  #   resightdf_nm   # resight_mispill    #  

years <- sort(unique(thisresightdat$YEAR ) )
# years <- c(min(years)-1,years)  # start with birds marked in 2003- almost no resighting occurred in 2003
nyears <- length(years)     # 20 years of data (was 26)

banddf2 <- subset(thisbanddat,YEAR%in%years)   # only flagged birds captured since 2003

inds <- sort(unique(c(banddf2$BirdID)))   # only use birds banded in DB
ninds <- length(inds)            # 16204 unique birds marked and flagged in DB since 2003

# make caphist for CJS model

## run some checks
# temp1 <- subset(banddf2,YEAR==2002)
# tempinds <- sort(unique(temp1$BirdID))   # birds banded in 2002
# tempinds%in%sort(unique(resightdf$BirdID))   # several were resighted
# tempndx = tempinds[tempinds%in%sort(unique(resightdf$BirdID))]
# temp <- subset(resightdf,BirdID%in%tempndx)
# table(resightdf$YEAR)

caphist <- matrix(0,nrow=ninds,ncol=nyears)   # NOTE: takes a minute or two to run this
i=4
for(i in 1:ninds){
  temp1 <- subset(banddf2,BirdID==inds[i])[1,]
  firstyr <- temp1$YEAR
  caphist[i,match(firstyr,years)] <- 1
  temp2 <- subset(thisresightdat ,(BirdID==inds[i])&(YEAR>firstyr))
  if(nrow(temp2)>0){
    temp3 <- table(temp2$YEAR)
    if(any(temp3==1)){  # only singlets
      theseyrs <- sort(as.numeric(names(temp3[temp3>1])))
      caphist[i,match(theseyrs,years)] <- 1
    }
  }
}
caphist <- IPMbook::cleanCH(caphist)
saveRDS(caphist,"output/caphist_bandresight_onlysinglet.rds")

ninds <- dim(caphist)[1]
nrow(caphist)
# write INP file

temp <- do.call(c,lapply(1:nrow(caphist),function(t) paste0(paste(caphist[t,],collapse="")," 1;\n"  ) ))
cat(do.call(paste,list(temp,collapse="")),file="bandresight_onlysinglet.inp")

# run ucare tests
test3sr(as.matrix(caphist),rep(1,times=nrow(caphist)))   # very strong transience detected
test2ct(as.matrix(caphist),rep(1,times=nrow(caphist)))   # very strong 'trap dependence' detected
test3sm(as.matrix(caphist),rep(1,times=nrow(caphist)))   # overdispersion detected
test2cl(as.matrix(caphist),rep(1,times=nrow(caphist)))   # strong overdispersion detected...                   

# subset(banddf,BirdID==inds[length(inds)])
# temp <- subset(resightdf,BirdID==inds[length(inds)])

# temp <- caphist[apply(caphist,1,sum)>2,]  # check

marr <- IPMbook::marray(caphist,unobs=0,freq=1,groups=NULL)
Rvec <- rowSums(marr) 

marr_age <- marrayAge(caphist,age=1,mAge=2)
# dim(marr_age)
marr1 <- marr_age[,,1]
Rvec1 <- rowSums(marr1) 
marr2 <- marr_age[,,2]
Rvec2 <- rowSums(marr2) 

jags.dat <- list(
  marr1=marr1,
  marr2=marr2,
  nyears=dim(marr1)[2],
  r1 = Rvec1,
  r2 = Rvec2
)

inits <- function(){
  list(
    phi0=runif(1,0.6,0.9),
    # phi20=runif(1,0.6,0.9),
    # phi30=runif(1,0.6,0.9),
    # phitr=runif(1,0,1),
    # ptrs=runif(2,0.1,0.15),
    # ptr=runif(1,0.1,0.15),
    phitr=runif(1,0.6,0.9),
    phi.tsd = runif(1,0.2,0.3),
    # phitr.tsd = runif(1,0.2,0.3),
    # phi=runif(dim(marr)[2]-1,0.7,0.9),
    # phi.sd = runif(1,0.5,1),
    p_prev = runif(nyears-1,0,1),
    p_noprev = runif(nyears-1,0,1),
    p_prev2 = runif(nyears-1,0,1)
    # p_nolyeff = runif(1,-0.4,-0.3),
    # p_nopreveff = runif(1,-0.4,-0.3)
    # p.tsd = runif(1,0.2,0.3)
    # p0=runif(dim(marr)[2]-1,0,1)
  )
}
parameters <- c("phi0","phi","phitr","phi.teff","phi.tsd","p_prev","p_prev2","p_noprev","fit1","fit1.new","fit2","fit2.new") # "phi1","phi2","phi3","tr0","fit3","fit3.new", "p_nolyeff","p_nopreveff","p0","phi20","phi30","phi","phitr","p_preveff","ptrs","trcat",

# MCMC settings
ni <- 10000
nt <- 4
nb <- 5000
nc <- 3

# ?jags

# jagsfile="rcode/CJS_phitr_pt.txt"
# jagsfile="rcode/CJS_phi0_pt.txt"
# jagsfile="rcode/CJS_phitr_pt_td.txt"
# jagsfile="rcode/CJS_trap_tr_phit_pt.txt"
jagsfile="rcode/CJS_bandresight_db.txt" 

mod <- jags(jags.dat, inits, parameters, jagsfile,
            n.chains=nc, n.adapt=NULL, n.iter=ni, n.burnin=nb, n.thin=nt,
            parallel=T, n.cores=3, DIC=TRUE)
saveRDS(mod,"output/CJS_bandresight_onlysinglet.rds")


sims <- mod$sims.list

jagsUI::traceplot(mod,"phi0")    # convergence better now... 
# jagsUI::traceplot(mod,"phi20")
# jagsUI::traceplot(mod,"phi30")
# jagsUI::traceplot(mod,"phi.tsd") 
jagsUI::traceplot(mod,"phitr")    # lower than baseline with corrected numbers (and more rigorously correcting for misreads)
# jagsUI::traceplot(mod,"ptr") 

jagsUI::traceplot(mod,"phi[15]")    # last 3 years extremely high survival, low detection probability
# jagsUI::traceplot(mod,"phi2[12]")    # 
jagsUI::traceplot(mod,"phi.teff[15]")    # early years above zero, later years below. Clear negative trend
# jagsUI::traceplot(mod,"phitr.teff[15]")
# jagsUI::traceplot(mod,"tr_eff")
jagsUI::traceplot(mod,"phi.tsd")
# jagsUI::traceplot(mod,"phitr.tsd")
jagsUI::traceplot(mod,"p_prev[15]")
jagsUI::traceplot(mod,"p_prev2[15]")
jagsUI::traceplot(mod,"p_noprev[15]")
# jagsUI::traceplot(mod,"p_prev2[15]")

# png(sprintf("%s/survplot_bandresight2_tr_td.png",figsdir),width=4,height=4,units="in",res=300)
# jagsUI::densityplot(mod,"phi0")
# dev.off()

mean(sims$phi)    # mean of 0.79 with singlets removed  # mean of 0.86 with potential misreads
# mean(sims$phi20)
# mean(sims$phi30)

png(sprintf("%s/gof1_bandresight1_db_nj.png",figsdir),5,4,units = "in",res=300)
plot(sims$fit1,sims$fit1.new,xlab="Discrepancy, real data (pot. tr.)",
     ylab="Discrepancy, simulated data (pot. tr.)",
     las=1,bty="n",xlim=c(0,100),ylim=c(0,100))   # xlim=c(0,2200),ylim=c(0,2200)
abline(0,1,col="black",lwd=2)
dev.off()
mean(sims$fit1.new>sims$fit1)   

png(sprintf("%s/gof2_bandresight2_db_nj.png",figsdir),5,4,units = "in",res=300)
plot(sims$fit2,sims$fit2.new,xlab="Discrepancy, real data",
     ylab="Discrepancy, simulated data",
     las=1,bty="n",xlim=c(0,200),ylim=c(0,200))   # xlim=c(0,2200),ylim=c(0,2200)
abline(0,1,col="black",lwd=2)
dev.off()
mean(sims$fit2.new>sims$fit2)   

# overall this analysis doesn't make sense- do not report... 










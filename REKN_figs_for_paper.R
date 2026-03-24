

# load packages -------

library(ggplot2)
library(tidyverse)
library(cmdstanr)


allyears_resight <- 2005:2024   # now through 2025
allyears_band <- 1997:2024


# figure: survival estimates over time for banding only, band-resight data  ---------

## load stan fitted models

   # load all key models that do NOT use covariates (just for visualizing survival over time)

draws_bandonly = readRDS(sprintf("output/%s_%s_stan.rds","CJS_bandonly3","banddf") )   # use full dataset with all years
draws_bandonly_tr = readRDS(sprintf("output/%s_%s_stan.rds","CJS_bandonly3_tr","banddf") )   # use full dataset with all years
draws_resight = readRDS(sprintf("output/%s_%s_%s_stan_new.rds","CJS_bandresight_db5","resightdf","cor") )
draws_resight_nj = readRDS(sprintf("output/%s_%s_%s_stan_new.rds","CJS_bandresight_db5","resightdf_nj","cor") )
draws_resight_misread = readRDS(sprintf("output/%s_%s_%s_stan_new.rds","CJS_bandresight_db5","resightdf","uncor") )

dat_fig1 = NULL

   ## add band only data
# names(draws_bandonly)
these=paste0("phi[",1:28,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_bandonly[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "Band only"
q1$year = allyears_band  
dat_fig1 = rbind(dat_fig1,q1)

these=paste0("phi[",1:28,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_bandonly_tr[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "Band only*"
q1$year = allyears_band  
dat_fig1 = rbind(dat_fig1,q1)

    # all band-resight
# names(draws_resight)
these=paste0("phi[",2:21,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "Band-resight"
q1$year = allyears_resight  
dat_fig1 = rbind(dat_fig1,q1)

   # band-resight (NJ)
names(draws_resight_nj)
these=paste0("phi[",1:20,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight_nj[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "Band-resight (NJ)"
q1$year = allyears_resight  
dat_fig1 = rbind(dat_fig1,q1)

 
# dat_fig1 <- subset(dat_fig1,panel!="Band-resight (w.misreads)")

unique(dat_fig1$panel)

dat_fig1$panel = factor(dat_fig1$panel,levels=c("Band only","Band only*","Band-resight","Band-resight (NJ)"))

fig1 = ggplot(dat_fig1) + 
  geom_ribbon(aes(x=year,ymin=`5%`,ymax=`95%` ),fill=gray(0.6),alpha=0.5) +
  geom_point(aes(x=year,y=`50%`)) +
  geom_errorbar(aes(x=year,ymin=`5%`,ymax=`95%`)) +
  facet_wrap(~panel) +
  labs(x="Year",y="Phi (apparent survival)") + 
  coord_cartesian(ylim = c(0.5, 1)) +
  theme_classic()


ggsave("figs/fig1.png", plot = fig1, width = 6, height = 5, dpi = 600)


# figure: survival estimates over time with and without misread errors ---------

dat_fig2 = NULL

# all band-resight
# names(draws_resight)
these=paste0("phi[",2:21,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "phi"
q1$year = allyears_resight
q1$source = "Misreads excluded"
dat_fig2 = rbind(dat_fig2,q1)

# band-resight (misreads)
# names(draws_resight)
these=paste0("phi[",2:21,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight_misread[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "phi"
q1$year = allyears_resight  
q1$source = "Misreads included"
dat_fig2 = rbind(dat_fig2,q1)


these=paste0("phi_tr1[",3:22,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "phi (transient)"
q1$year = allyears_resight  
q1$source = "Misreads excluded"
dat_fig2 = rbind(dat_fig2,q1)

these=paste0("phi_tr1[",3:22,"]")
q1 <- as.data.frame(t(sapply(these,function(t) quantile(draws_resight_misread[[t]],c(0.05,0.5,0.95)) )) )
q1$panel = "phi (transient)"
q1$year = allyears_resight  
q1$source = "Misreads included"
dat_fig2 = rbind(dat_fig2,q1)


fig2 = ggplot(dat_fig2) + 
  geom_ribbon(aes(x=year,ymin=`5%`,ymax=`95%`,fill=source),alpha=0.5) +
  geom_point(aes(x=year,y=`50%`,col=source)) +
  geom_errorbar(aes(x=year,ymin=`5%`,ymax=`95%`,col=source)) +
  facet_wrap(~panel,nrow=2) +
  labs(x="Year",y="Phi (apparent survival)") + 
  # coord_cartesian(ylim = c(0.5, 1)) +
  theme_classic()


ggsave("figs/fig2.png", plot = fig2, width = 6, height = 4, dpi = 600)


# figure: REKN survival as a function of HSC egg density  --------------

draws_eggdens = readRDS(sprintf("output/%s_%s_%s_stan_new.rds","CJS_bandresight_db_cov2","resightdf_nj","cor") )

library(readxl)

allyears_resight <- 2004:2025   # now through 2025
covars_df <- read_excel("data/REKN_YearCovars.xlsx",1,na = c("","NA"))   # time-varying covariates
covars_df2 <- subset(covars_df,Year%in%allyears_resight)
hsc_raw <- as.numeric(covars_df2$EGGDENS5_log)

hist(hsc_raw)  # determine if there's a need for a log transform
hsc_log <- hsc_raw  #  log(hsc_raw+1) #log(hsc_raw+0.01) # hsc_raw 
hsc_mean <- mean(hsc_log,na.rm=T)
hsc_sd <- sd(hsc_log,na.rm=T)
hsc <- (hsc_log-hsc_mean)/hsc_sd   # covariate to use

newdata <- data.frame(
  hsc = seq(min(hsc,na.rm=T),max(hsc,na.rm=T),length=50)
)

temp <- sapply(1:nrow(newdata),function(t) plogis(qlogis(draws_eggdens$phi_mean) + draws_eggdens$hsc_eff*newdata$hsc[t]) )
temp2 <- t(apply(temp,2,function(t) quantile(t,c(0.5,0.05,0.95))))
newdata <- cbind(newdata,temp2)
names(newdata) <- c("hsc","med","lb","ub")
newdata$hsc2 <- exp(newdata$hsc*hsc_sd+hsc_mean)/1000

covars_df2$EGGDENS5 <- exp(as.numeric(covars_df2$EGGDENS5_log))/1000
library(ggplot2)
# library(cowplot)

fig3 = ggplot(newdata,aes(hsc2,med))+
  # coord_trans(x="log") +
  geom_ribbon(aes(ymin=lb,ymax=ub),fill=gray(0.7)) +
  geom_rug(data=covars_df2,aes(x=EGGDENS5),inherit.aes = FALSE) +
  geom_path() +
  labs(x="Surface egg density, NJ (thousands per m2)",y="REKN survival") +  # subtitle = "(only NJ REKN data used)"
  theme_classic()
fig3

ggsave("figs/fig3.png", plot = fig3, width = 5, height = 3, dpi = 600)




# figure: back of envelope population model ----------------


 ## see script: REKN matrix tests 2025 v1



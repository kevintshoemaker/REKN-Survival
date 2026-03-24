
# tests with REKN matrix models ---------------------


rm(list=ls())

makeTransparent<-function(someColor, alpha=100)
{
  newColor<-col2rgb(someColor)
  apply(newColor, 2, function(curcoldata){rgb(red=curcoldata[1], green=curcoldata[2],
                                              blue=curcoldata[3],alpha=alpha, maxColorValue=255)})
}

# Params from ARM report -----------------------


# from table 25:

# annual phi (apparent survival): 0.93 (0.9, 0.96)    max of 0.95 in supplemental
# recruitment rate: 0.075 (0.011,0.15)     supp: 0.063 (0.005,0.149)
# lambda: 1.04 (1.0,1.06)    

# from table 26:

# effect of HSC on survival: 0.38 (0.13, 0.67)    supp: 0.37 (0.13, 0.67)
# effect of HSC on recruitment: -0.08 (-0.4,0.41)  supp: -0.14 (-0.53,0.32)


# from figure 44:   (supp is about the same) (https://apps.automeris.io/wpd/)

# annual survival rates: 0.966,0.972,0.908,0.943,0.883,0.919,0.905,0.932,0.932,0.946,0.897,0.893,0.919 
# recruitment rate: increasing from approx 0.05 to 0.22 through the study...
# recruitment: 0.068,0.063,0.059,0.069,0.095,0.183,0.125,0.139,0.086,0.083,0.100,0.245
# lambda: constant- varying from 0.99 to 1.18 approximately.

# from figure 7 (supplemental)

# annual survival rates and fecundities pretty much the same.


# from figure 47: 

# survival of around 0.925 at 4m HSC. survival of around 0.94 at 12m HSC.  

# WHY is the x-axis non-metric (distance doesn't correspond to actual intervals)

# from figure 9 of supplement

# relationships look pretty much the same...


# real hsc data----------------

realyears = 2003:2024

asmfcyears = 2005:2019

fem_hsc = c(6325870,
            5631950,
            4467994,
            3767508,
            4996200,
            5376730,
            5284300,
            4679863,
            5482120,
            4788610,
            12220150,
            9001454,
            7656130,
            11864790,
            10564380,
            9482930,
            9421450,
            11147770,
            9426890,
            11238280,
            20651240,
            19382940
)/1000000


fem_hsc.l <- log10(fem_hsc)  # log transform- per the actual Tucker model (for 2024 response)

names(fem_hsc) <- realyears
fem_hsc

names(fem_hsc.l) <- realyears
fem_hsc.l

mean_hsc <- mean(fem_hsc)
mean_hsc_asmfc <- mean(fem_hsc[match(asmfcyears,realyears)])
sd_hsc <- sd(fem_hsc)
sd_hsc_asmfc <- sd(fem_hsc[match(asmfcyears,realyears)])

mean_hsc.l <- mean(fem_hsc.l)
mean_hsc.l_asmfc <- mean(fem_hsc.l[match(asmfcyears,realyears)])
sd_hsc.l <- sd(fem_hsc.l)
sd_hsc.l_asmfc <- sd(fem_hsc.l[match(asmfcyears,realyears)])

realdf <- data.frame(
  year=realyears,
  hsc=fem_hsc,
  hsc.l=fem_hsc.l
)

realdf_asmfc <- data.frame(
  year=asmfcyears,
  hsc=fem_hsc[match(asmfcyears,realyears)],
  hsc.l=fem_hsc.l[match(asmfcyears,realyears)]
)

realdf$surv <- NA
realdf$surv[realdf$year%in%c(2005:2017)] <- c(0.966,0.972,0.908,0.943,0.883,0.919,0.905,0.932,0.932,0.946,0.897,0.893,0.919)
realdf$fec[realdf$year%in%c(2005:2016)] <- c(0.068,0.063,0.059,0.069,0.095,0.183,0.125,0.139,0.086,0.083,0.100,0.245)

realdf_asmfc$surv <- NA
realdf_asmfc$surv[realdf_asmfc$year%in%c(2005:2017)] <- c(0.966,0.972,0.908,0.943,0.883,0.919,0.905,0.932,0.932,0.946,0.897,0.893,0.919)
realdf_asmfc$fec[realdf_asmfc$year%in%c(2005:2016)] <- c(0.068,0.063,0.059,0.069,0.095,0.183,0.125,0.139,0.086,0.083,0.100,0.245)

# params ---------------------------

meansurv <- 0.93   # NOTE: this is NOT the intercept of the model. To compute the intercept, we need to do an additional computation
meanrec <- 0.088   # 0.063   # again, this is NOT the intercept.  # I don't know where the 0.63 came from

hsc_eff <- 0.38     # from tucker paper- hsc abundance was log10 transformed for this analysis
hsc_eff.r <- -0.08  # from ASMFC report

intsurv <- qlogis(meansurv) - hsc_eff*log10(mean_hsc_asmfc)    # on logit scale

intfec <- log(meanrec) - hsc_eff.r*log10(mean_hsc_asmfc)    # on logit scale

# plogis(intsurv + hsc_eff*log10(mean_hsc))    # checks out...
# exp(intfec + hsc_eff.r*log10(mean_hsc))

# visualize hsc effect

names(realdf)

newdf <- data.frame(
  hsc = seq(0.1,20,length=100)
)

newdf$year = 2018
newdf$hsc_sc <- (newdf$hsc-mean_hsc)/(sd_hsc)

newdf$hsc.l = log10(newdf$hsc)

newdf$surv <- plogis(intsurv + hsc_eff*newdf$hsc.l)  
newdf$fec <- exp(intfec + hsc_eff.r*newdf$hsc.l)


# visualize orig model  -------------------  

png("REKN_HSC_relationships_revised3.png",6,5,units="in",res=600)

par(mfrow=c(2,2))  # NOTE: this perfectly replicates the tucker et al figure

par(mai=c(0.8,0.8,0.1,0.1))

minx <- 4;maxx <- 13   # in millions
miny <- 0.85; maxy = 1
plot(realdf_asmfc$hsc.l,realdf_asmfc$surv,ylim=c(miny,maxy),xlim=log10(c(minx,maxx)),pch=19,cex=1.8, xlab="HSC fem (millions)",
     ylab="REKN surv.",xaxt="n")
axis(1,at=seq(log10(minx),log10(maxx),length=4),labels = round(10^(seq(log10(minx),log10(maxx),length=4)))  )
lines(newdf$hsc.l,newdf$surv,col="red")  # overlay HSC relationship


minx <- 0.1;maxx <- 20   # in millions
miny <- 0.85; maxy = 1
plot(realdf_asmfc$hsc.l,realdf_asmfc$surv,ylim=c(miny,maxy),xlim=log10(c(minx,maxx)),pch=19,cex=1.8, xlab="HSC fem (millions)",
     ylab="REKN surv.",xaxt="n")
axis(1,at=seq(log10(minx),log10(maxx),length=4),labels = round(10^(seq(log10(minx),log10(maxx),length=4)))  )
lines(newdf$hsc.l,newdf$surv,col="red")

# what about fecundity/recruitment?

minx <- 4;maxx <- 13   # in millions
miny <- 0; maxy = 0.5
plot(realdf_asmfc$hsc.l,realdf_asmfc$fec,ylim=c(miny,maxy),xlim=log10(c(minx,maxx)),pch=19,cex=1.8, xlab="HSC fem (millions)",
     ylab="REKN recruitment",xaxt="n")
axis(1,at=seq(log10(minx),log10(maxx),length=4),labels = round(10^(seq(log10(minx),log10(maxx),length=4)))  )
lines(newdf$hsc.l,newdf$fec,col="red")


minx <- 0.1;maxx <- 20   # in millions
miny <- 0; maxy = 0.5
plot(realdf_asmfc$hsc.l,realdf_asmfc$fec,ylim=c(miny,maxy),xlim=log10(c(minx,maxx)),pch=19,cex=1.8, xlab="HSC fem (millions)",
     ylab="REKN recruitment",xaxt="n")
axis(1,at=seq(log10(minx),log10(maxx),length=4),labels = round(10^(seq(log10(minx),log10(maxx),length=4)))  )
lines(newdf$hsc.l,newdf$fec,col="red")

dev.off()

mod <- lm(surv~hsc,data=realdf_asmfc)  # show slight negative relationship
summary(mod)

# build baseline matrix -----------------------------

# what if we use the "empirical" result to estimate recruitment
realdf_asmfc2 <- na.omit(realdf_asmfc)
meanrec2 <- prod(realdf_asmfc2$fec)^(1/nrow(realdf_asmfc2))  # geometric mean- but does this make sense?
meanrec3 <- mean(realdf_asmfc2$fec)
meanrec4 <- 0.1144  # required to match the reported lambda

intfec2 <- log(meanrec2) - hsc_eff.r*log10(mean_hsc)    
intfec3 <- log(meanrec3) - hsc_eff.r*log10(mean_hsc)
intfec4 <- log(meanrec4) - hsc_eff.r*log10(mean_hsc)

newdf$fec2 <- exp(intfec2 + hsc_eff.r*newdf$hsc.l)
newdf$fec3 <- exp(intfec3 + hsc_eff.r*newdf$hsc.l)
newdf$fec4 <- exp(intfec4 + hsc_eff.r*newdf$hsc.l)

meansurv_firstyear <- meansurv*0.8   #(sort of following mcGowan)
meanfec <- (meanrec3/meansurv_firstyear) #*meanfec_adj
# meanfec*meansurv_firstyear
# meanrec

basematrix <- matrix(c(
  0, meanfec,
  meansurv_firstyear, meansurv
),nrow=2,byrow=T)


library(popbio)

lambda(basematrix)    

# 
# 
lowmats <- list()
# 
# 
# ## Using mean observed recruitment, with HSC effect on recruitment ---------
# 
meansurv_low <- newdf$surv[1]
meanfec_low <- (newdf$fec3[1]/meansurv_firstyear) #*meanfec_adj

lowmats[["ameanrec"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["ameanrec"]])

# 
# ## Using geometric mean observed recruitment, with HSC effect on recruitment ---------
# 
meansurv_low <- newdf$surv[1]
meanfec_low <- (newdf$fec2[1]/meansurv_firstyear) #*meanfec_adj

lowmats[["gmeanrec"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["gmeanrec"]])

# ## Using lambda of 1.04, with HSC effect on recruitment ---------
# 
meansurv_low <- newdf$surv[1]
meanfec_low <- (newdf$fec4[1]/meansurv_firstyear) #*meanfec_adj

lowmats[["lambda4"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["lambda4"]])    # this is still above 1 at HSC abundance of 100,000 (complete collapse)

# ## Using arithmetic mean observed recruitment, with no HSC effect on recruitment ---------
# 

meansurv_low <- newdf$surv[1]
meanfec_low <- (meanrec3/meansurv_firstyear) #*meanfec_adj

lowmats[["ameanrec_noreceff"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["ameanrec_noreceff"]])
# 
# ## Using geometric mean observed recruitment, with no HSC effect on recruitment ---------
# 
meansurv_low <- newdf$surv[1]
meanfec_low <- (meanrec2/meansurv_firstyear) #*meanfec_adj

lowmats[["gmeanrec_noreceff"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["gmeanrec_noreceff"]])

# ## Using highest recruitment, with no HSC effect on recruitment ---------
# 
meansurv_low <- newdf$surv[1]
meanfec_low <- (meanrec4/meansurv_firstyear) #*meanfec_adj

lowmats[["lambda3_noreceff"]] <- matrix(c(
  0, meanfec_low,
  meansurv_firstyear, meansurv_low
),nrow=2,byrow=T)

lambda(lowmats[["lambda3_noreceff"]])


# Make figure of lambda as a function of HSC fem abundance under different possible fecundity values...   ------------

makemat1 <- function(ndx){
  meansurv <- newdf$surv[ndx]
  meanfec <- (newdf$fec3[ndx]/meansurv_firstyear) #*meanfec_adj
  
  matrix(c(
    0, meanfec,
    meansurv_firstyear, meansurv
  ),nrow=2,byrow=T)
}


mats <- list()  # list of matrices
for(i in 1:nrow(newdf)){
  mats[[i]] <- makemat1(i)
}
# lambda(mats[[1]])
lambdas <- sapply(mats,lambda)

graphics.off()

png("REKN_HSC_lambdafig3.png",4,4,units="in",res=600)

par(mai=c(0.8,0.8,0.1,0.1))

minx <- 0.1;maxx <- 20   # in millions
miny <- 0.98; maxy = 1.05

plot(newdf$hsc,lambdas,ylim=c(miny,maxy),xlim=c(minx,maxx),xlab="HSC fem (millions)",
     ylab="REKN Lambda",type="l",col="darkblue",lwd=2)
# polygon(x=c(5,10,10,5,5), y=c(1,1,1.1,1.1,1),col=makeTransparent("darkgreen",50))

polygon(x=c(-10,40,40,-10,-10), y=c(1,1,10,10,1), col=makeTransparent("darkgreen",50),border=NA)
polygon(x=c(-10,40,40,-10,-10), y=c(1,1,-10,-10,1), col=makeTransparent("darkred",50),border=NA)
abline(h=1,col="darkred",lwd=4,lty=2)

dev.off()


names(lambdas) <- newdf$hsc
lambdas


##### Try their way of modeling

initN0 = 40; nyears=50
surv=meansurv_low;rec=meanrec3

simknot <- function(initN0 = 40,nyears=50,surv=meansurv_low,rec=meanrec3){
  N <- numeric(nyears+1)
  N[1] <- initN0
  N[2] <- N[1] - N[1]*(1-surv) + initN0*rec
  for(y in 3:(nyears+1)){
    N[y] <- N[y-1] - N[y-1]*(1-surv) + N[y-2]*rec
  }
  simyears <- 2020:(2020+nyears)
  names(N) <- simyears
  N
}
# 
simyears <- 2020:(2020+nyears)

png("Rekn_growth_hsc_collapse3.png",5,4,units="in",res=500)

par(mfrow=c(1,1))
N=simknot(surv=meansurv_low,rec=newdf$fec3[1])
plot(as.numeric(names(N)),N,type="l",lwd=3,ylab="REKN abundance (thousands)",
     xlab="",ylim=c(0,150),main="Scenario: HSC population collapse")
N=simknot(surv=meansurv_low,rec=newdf$fec4[1])   # lambda = 1.04
lines(simyears,N,col=makeTransparent("blue"),lwd=2)
N=simknot(surv=meansurv_low,rec=newdf$fec2[1])
lines(simyears,N,col=makeTransparent("red"),lwd=2)

legend("topleft",col=c("black",makeTransparent("blue"),makeTransparent("red")),lwd=2,
       legend=c("mean rec.","base lambda = 1.04","geom. mean rec."
                ),bty="n")
dev.off()


# ## Similar analysis using updated model and using egg density relationship

simyears <- 2020:(2020+nyears)
png("figs/Rekn_growth_hsc_collapse4.png",5,4,units = "in",res=600)

par(mfrow=c(1,1))
N=simknot(surv=meansurv_low,rec=newdf$fec3[1])
plot(as.numeric(names(N)),N,type="l",lwd=3,ylab="REKN abundance (thousands)",
     xlab="",ylim=c(0,150),main="Scenario: HSC population collapse")

N=simknot(surv=0.74,rec=0.2)
lines(simyears,N,col=makeTransparent("red"),lwd=3,lty=2)
legend("topleft",col=c("black",makeTransparent("red")),lwd=2,lty=c(1,2),
       legend=c("ASMFC","Re-analysis (egg dens.)"),bty="n")
dev.off()



# ## Similar analysis- this time for REKN recovery- display full range of possibilities
# 
simyears <- 2020:(2020+nyears)
png("figs/Rekn_growth_range4.png",5,4,units = "in",res=600)
par(mfrow=c(1,1))
Nlow=simknot(surv=0.72,rec=0.25)
Nhigh=simknot(surv=0.8,rec=0.25)
plot(as.numeric(names(N)),(Nlow+Nhigh)/2,type="p",pch="",ylab="REKN abundance (thousands)",
     xlab="",ylim=c(0,300),main="Range of HSC, low to high abundance")
polygon(c(simyears,rev(simyears)),c(Nlow,rev(Nhigh)),col=makeTransparent("darkgreen",100),border = makeTransparent("darkgreen",200),lwd=2)
Nlow=simknot(surv=newdf$surv[20],rec=newdf$fec3[20])
Nhigh=simknot(surv=newdf$surv[90],rec=newdf$fec3[90])
# lines(simyears,(Nlow+Nhigh)/2,col=makeTransparent("red"),lwd=3,lty=2)
polygon(c(simyears,rev(simyears)),c(Nlow,rev(Nhigh)),angle=45,density=20,lwd=2)
# Nlow=simknot(surv=meansurv_low,rec=fecs3[1])
# Nhigh=simknot(surv=0.955,rec=fecs3[100])
# polygon(c(simyears,rev(simyears)),c(Nlow,rev(Nhigh)),col=makeTransparent("black",100),border = makeTransparent("black",200),lwd=2)
legend("topleft",border=c("black",makeTransparent("darkgreen",200)),
       fill=c(NA,makeTransparent("darkgreen",100)), density=c(20,NA),
       legend=c("ASMFC","Re-analysis (egg dens.)"),bty="n",cex=c(1.1,1.1),pt.lwd = c(2,2))
dev.off()



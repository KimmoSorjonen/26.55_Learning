

############################# BIENVENUE #############################

############# I SOLEMNLY SWEAR THAT I AM UP TO NO GOOD ##############

## Loading package

library(osfr)
library(haven)
library(metafor)
library(lavaan)

## Retrieving and handling data

file_info <- osf_retrieve_file("uxqbr")
download_info <- osf_download(file_info, conflicts="overwrite")

dftemp <- read_sav(download_info$local_path)
dforg <- dftemp[!is.na(dftemp$T2_LB_Total)&dftemp$T2_Age<156,]

palv <- c("T1_LB_Total","T2_LB_Total")
v.ai <- c(palv,"T1_Inhibitory_Control","T2_Inhibitory_Control")
v.aw <- c(palv,"T1_Working_Memory","T2_Working_Memory")
v.ac <- c(palv,"T1_Cognitive_Flexibility","T2_Cognitive_Flexibility")

df.ai <- data.frame(scale(dforg[,v.ai])) ## ATL and IC
df.aw <- data.frame(scale(dforg[,v.aw])) ## ATL and WM
df.ac <- data.frame(scale(dforg[,v.ac])) ## ATL and CF

dflist <- list(df.ai,df.aw,df.ac) ## list with three combinations

## The three models, with dy = Y2-Y1

m1 <- "dy ~ x1 + y1"
m2 <- "dy ~ x1 + y2"
m3 <- "dy ~ x1"

modlist <- list(m1,m2,m3) ## list with all three models

#################
## Figure

panlab <- c("A: ATL → IC", "B: IC → ATL",
            "C: ATL → WM", "D: WM → ATL",
            "E: ATL → CF", "F: CF → ATL")

slab <- c("4.RMA","","3.no.adj", ## y-labels
          "2.adj.y2", "1.adj.y1")

cx <- 0.8 ## sizing factor
r.low <- -0.4 ## range, lower
r.upp <- 0.4 ## range, upper
f.upp <- r.upp+0.9*(r.upp-r.low) ## room for text
tic1 <- 0.1 ## distance, tics
tic2 <- 0.4 ## distance, labels

if(dev.cur()==2) dev.off() ## removing earlier plots
par(mar=c(1,1,1.2,0), oma=c(1.5,4,0.5,1), mfrow=c(3,2)) ## setting margins and layout

pl <- 1 ## keeping track of panels

for(k in 1:3){ ## three rows of panels
  
  df <- dflist[[k]] ## picking the data
  
  for(i in 1:2){ ## two orders
    
    if(i==1) names(df) <- c("x1","x2","y1","y2") ## order 1
    if(i==2) names(df) <- c("y1","y2","x1","x2") ## order 2
    
    dy <- df$y2 - df$y1 ## difference score
    
    numeff <- length(slab) ## number of rows per panel (one is empty)
    
    plot(c(r.low,f.upp),c(0.5,5.5), type="n",xaxt="n",yaxt="n",xlab="",ylab="") ## empty plot
    
    mtext(panlab[pl],3, line=0.2, cex=cx) ## panel label
    
    axis(1,at=seq(r.low,r.upp,tic1),labels=F, cex.axis=cx) ## x-axis
    if(k==3) axis(1,at=seq(r.low,r.upp,tic2),labels=seq(r.low,r.upp,tic2), cex.axis=cx) ## x-labels
    axis(2,at=1:8,labels=F, las=1, cex.axis=cx) ## y-tics
    if(i==1) axis(2,at=1:5,labels=slab, las=1, cex.axis=cx) ## y-labels
    
    lines(c(0,0),c(-1,15),col="gray") ## vertical gray line at x=0
    
    ball <- vector() ## to be filled with effects below
    seall <- vector() ## to be filled with standard errors below
    
    for(j in 1:3){ ## for the models
      
      fit <- lm(modlist[[j]], data=df) ## fitting the model
      b <- fit$coefficients[2] ## reg. coefficient
      low <- confint(fit)[2,1] ## CI, low
      upp <- confint(fit)[2,2] ## CI, upp
      se <- summary(fit)$coefficients[2,2] ## standard error
      tx <- paste(round(b,2)," [", round(low,2),"; ", 
                  round(upp,2),"]", sep="") ## string with values
      
      ball <- c(ball,b) ## adding effect to object
      seall <- c(seall,se) ## adding se to object
      
      lines(c(-2,r.upp),c(numeff,numeff), col="gray") ## vertical gray line
      arrows(low,numeff,upp,numeff,angle=90,code=3,length=0.05,lwd=2) ## CI
      points(b,numeff,pch=21,col="black",bg="black") ## point for effect
      text(r.upp,numeff,tx,pos=4,cex=cx) ## adding string with values
      
      numeff <- numeff-1 ## next row, please
    }
    
    ## Meta-analysis of the six effects
    
    b.fish <- 0.5*log((1+ball)/(1-ball)) ## Fisher's transformation of effects
    se.fish <- 0.5*log((1+seall)/(1-seall)) ## Fisher's transformation of SE
    
    ###### Following Bartos et al.
    
    we <- rep(1/3,3) ## equal weight to all effects
    
    random1 <- rma(yi=b.fish, vi=se.fish^2)
    res.ma <- rma(yi=b.fish, vi=(se.fish^2)/we, tau=random1$tau2)
    
    ######
    
    pred <- predict(res.ma, transf=transf.ztor) ## transforms back from Fisher's
    metb <- pred$pred ## estimate
    metlow <- pred$ci.lb ## lower CI
    metupp <- pred$ci.ub ## upper CI
    
    ##
    
    lines(c(-2,4),c(2,2),lty=2) ## dashed line
    lines(c(-2,r.upp),c(1,1),col="gray") ## gray vertical line
    
    polygon(c(metlow,metb,metupp,metb), c(1,1.5,1,0.5), ## diamond for RMA 
            col = "black", border = "black", lwd = 1)
    
    tx.ma <- paste(round(metb,2)," [", round(metlow,2),"; ", 
                   round(metupp,2),"]", sep="") ## string with values
    text(r.upp,1,tx.ma,pos=4,cex=cx) ## adding string of values
    
    pl <- pl+1
  }
}

####################
## The SPAM

spam <- "

## latent gx, gy

gx =~ 1*x1 + 1*x2
gy =~ 1*y1 + 1*y2

## second-order trait-variable

t =~ 1*gx+1*gy

"

df <- df.aw ## ATL and WM

names(df) <- c("x1","x2","y1","y2") ## ATL as X and WM as Y

fit <- lavaan::sem(spam, missing="fiml", data=df) ## fitting the SPAM

summary(fit, fit.measures=T, ## let's have a look 
        standardized=T, ci=T, rsq=T)


########################## MISCHIEF MANAGED #########################

############################# AU REVOIR #############################

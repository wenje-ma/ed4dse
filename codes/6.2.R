setwd("D:/Documents/ED4DSE/codes")
if(!dir.exists("data")) dir.create("data")
if(!dir.exists("../figures")) dir.create("../figures")
if(!file.exists("data/6.2-plot.RData")){
  library(SFDesign)
  library(sensitivity)
  set.seed(1)
  f=function(x){
    lower<-c(0.05,100,63070,990,63.1,700,1120,9855)
    upper<-c(0.15,50000,115600,1110,116,820,1680,12045)
    x=lower+x*(upper-lower)
    val=2*pi*x[3]*(x[4]-x[6])/(log(x[2]/x[1])*(1+2*x[7]*x[3]/(log(x[2]/x[1])*x[1]^2*x[8])+x[3]/x[5]))
    return(val)
  }
  borehole=function(X) apply(X,1,f)
  p=8;m=4
  nu=matrix(0,nrow=100,ncol=p)
  for(i in 1:100){
    X=matrix(runif(m*p),ncol=p)
    ad=delsa(model=borehole,X0=X,varprior=rep(1,p))
    nu[i,]=colMeans(ad$deriv^2)
    nu[i,]=nu[i,]/sum(nu[i,])
  }
  colnames(nu)=paste0("x",1:p)
  save(nu,file="data/6.2-plot.RData")
}
load("data/6.2-plot.RData")
draw=function(){
  boxplot(nu,main="Derivative-based Sensitivity Measure",col="lightblue",ylab=expression(bar(nu)))
}
pdf("../figures/6.2.pdf",width=4,height=4)
draw()
dev.off()
svg("../figures/6.2.svg",width=4,height=4)
draw()
dev.off()
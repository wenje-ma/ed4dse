setwd("D:/Documents/ED4DSE/codes")
if(!dir.exists("data")) dir.create("data")
if(!dir.exists("../figures")) dir.create("../figures")
if(!file.exists("data/6.3-plot.RData")){
  library(SFDesign)
  library(sensitivity)
  p=4
  f=function(x){
    val=0
    for(k in 1:4) val=val+sin((k^2+1)*pi*x[k])/k
    return(val)
  }
  f1=function(X) apply(X,1,f)
  X=uniformLHD(10*p,p)$design
  a=delsa(model=f1,X0=X,varprior=rep(1,p))
  nu=colMeans(a$deriv^2)
  nu=nu/sum(nu)
  m=10000
  A=matrix(runif(m*p),nrow=m)
  B=matrix(runif(m*p),nrow=m)
  a.sen=soboljansen(model=f1,X1=data.frame(A),X2=data.frame(B))
  tot=a.sen$T$original
  save(nu,tot,file="data/6.3-plot.RData")
}
load("data/6.3-plot.RData")
draw=function(){
  par(mfrow=c(1,2))
  curve(sin(2*pi*x),from=0,to=1,ylab="y")
  for(k in 2:4) curve(sin((k^2+1)*pi*x)/k,from=0,to=1,add=TRUE,col=k,lty=1)
  legend("topright",legend=paste("x",sep="",1:4),col=1:4,lty=1,bty="n")
  plot(1:4,tot,col="blue",axes="F",pch=16,xlab="",ylab="sensitivity measure",main="Variance-based vs Derivative-based")
  axis(1,at=1:4,labels=paste("x",sep="",1:4))
  axis(2,seq(0,.8,.1))
  points(1:4,nu,col="red",pch=4)
  legend("topright",legend=c("T","V"),col=c("blue","red"),pch=c(16,4),lty=0)
}
pdf("../figures/6.3.pdf",width=8,height=4)
draw()
dev.off()
svg("../figures/6.3.svg",width=8,height=4)
draw()
dev.off()
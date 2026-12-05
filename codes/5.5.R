setwd("D:/Documents/ED4DSE/codes")
if(!dir.exists("data")) dir.create("data")
if(!dir.exists("../figures")) dir.create("../figures")
if(!file.exists("data/5.5-plot.RData")){
  p=2;n=50;N.plot=300
  set.seed(6)
  library(SFDesign)
  d=uniform.optim(uniformLHD(n,p)$design)$design
  library(mnormt)
  x1=qnorm(d[,1])
  x2=qnorm(d[,2],mean=.5*x1,sd=sqrt(1-.5^2))
  D=cbind(x1,x2)
  colnames(D)=c("x1","x2")
  f=function(x) dmnorm(x,mean=c(0,0),varcov=matrix(c(1,.5,.5,1),2,2))
  p1=seq(-3,3,length.out=N.plot)
  p2=seq(-3,3,length.out=N.plot)
  fc=matrix(apply(expand.grid(p1,p2),1,f),N.plot,N.plot)
  save(D,p1,p2,fc,file="data/5.5-plot.RData")
}
load("data/5.5-plot.RData")
draw=function(){
  image(p1,p2,fc,xlab=expression(x[1]),ylab=expression(x[2]),col=cm.colors(5),main="Correlated normal distribution",asp=1)
  contour(p1,p2,fc,add=TRUE,nlevels=10)
  points(D,pch=16,col="blue")
}
pdf("../figures/5.5.pdf",width=4,height=4)
draw()
dev.off()
svg("../figures/5.5.svg",width=4,height=4)
draw()
dev.off()
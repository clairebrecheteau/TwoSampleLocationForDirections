######################################################
#################Under the null#######################
######################################################
library(ICSNP)
library(LaplacesDemon)
library(Rfast)
library(MASS)

rm(list=ls(all=TRUE))
set.seed(1);

p=3 # dimension
n1vec=c(100,500)
n2vec=c(100,500)
M=20000 # replications
theta1=c(1,rep(0,p-1)); #theta_0
theta2=c(1,rep(0,p-1)); #theta_0
W=3 # the number of rates delta_n considered to generate (possibly) weak identifiability
xi=1;
LL=7 #nombre de points sous lesquels on simule


Xb1=array(0,dim=c(1,p))
Xb2=array(0,dim=c(1,p))
Sig=array(0, dim=c(p,p))
Sig1=array(0, dim=c(p,p))
Sig2=array(0, dim=c(p,p))
Power=array(0, dim=c(3,W,3,LL)) 
critical=qchisq(.95,p)
criticalbis=qchisq(.95,p-1)
criticalthree=qchisq(.5,p)
Deltabis=rep(0,p-1);
Proj1=diag(p)- theta1%*%t(theta1)
Proj2=diag(p)- theta2%*%t(theta2)
taun=array(rep(0,p), dim=c(3,W)) #array of nun*taun

UU=runif(M,0,1)
time=proc.time()
for (m in 1:M){
  print(m)	
  for (NN in (1:3)){
  n1=n1vec[NN]
  n2=n2vec[NN]	
  if (NN==3){	
  n1=n1vec[1]	
  n2=n2vec[2]
  }	
n=n1+n2  
X1=array(0, dim=c(n1,p))
X2=array(0, dim=c(n2,p))
  for (ell in (1:LL)){
  for (w in 1:W){
    eta=n^(-(w-1)/4)
    kappan=sqrt(p)*xi*eta
    theta1n=c(cos((ell-1)*pi/15),sin((ell-1)*pi/15),rep(0,p-2)); 
    X1=rvmf(n1,theta1n,kappan)
    X2=rvmf(n2,theta2,kappan)
    Xb1=apply(X1,2,mean)
    Xb2=apply(X2,2,mean)
    Xbpool=apply(rbind(X1, X2),2,mean)
    Rayleigh=n*p*sum(Xbpool^2)
    pval=1-pchisq(Rayleigh, p)
    SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
    calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
    Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
    Sig1=var(X1)
    Sig2=var(X2)
    Sig=((n1-1)*Sig1+(n2-1)*Sig2)/(n1+n2-2)
    T=t(Xb1-Xb2)%*%ginv(Sig*(1/n1+1/n2))%*%(Xb1-Xb2)
    S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
    Power[NN, w,1, ell]=Power[NN, w,1,ell]+(S>criticalbis)
    Power[NN, w,2, ell]=Power[NN, w,2,ell]+(T>critical)
    Power[NN,w,3, ell]=Power[NN, w,3, ell]+(T>critical)*(UU[m]<pval)+(S>criticalbis)*(UU[m]>pval)
 }
}
}
}
Power=Power/M

save.image(file="Fig5.RData")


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
n1=20000
n2=20000
n=n1+n2 # sample sizes
M=10000 # replications
theta1=c(1,rep(0,p-1)); #theta_0
theta2=c(1,rep(0,p-1)); #theta_0
W=6 # the number of rates delta_n considered to generate (possibly) weak identifiability
xi=1;

X1=array(0, dim=c(n1,p))
X2=array(0, dim=c(n2,p))
Xb1=array(0,dim=c(1,p))
Xb2=array(0,dim=c(1,p))
Sig=array(0, dim=c(p,p))
Sig1=array(0, dim=c(p,p))
Sig2=array(0, dim=c(p,p))
Power=array(0, dim=c(W,3)) 
critical=qchisq(.95,p)
criticalbis=qchisq(.95,p-1)
criticalthree=qchisq(.5,p)
Deltabis=rep(0,p-1);
Proj1=diag(p)- theta1%*%t(theta1)
Proj2=diag(p)- theta2%*%t(theta2)
taun=array(rep(0,p), dim=c(3,W)) #array of nun*taun

time=proc.time()
for (m in 1:M){
  print(m)	
  for (w in 1:W){
    eta=n^(-(w-1)/4)
    kappan=sqrt(p)*xi*eta
    X1=rvmf(n1,theta1,kappan)
    X2=rvmf(n2,theta2,kappan)
    Xb1=apply(X1,2,mean)
    Xb2=apply(X2,2,mean)
    Xbpool=apply(rbind(X1, X2),2,mean)
    Rayleigh=n*p*sum(Xbpool^2)
    SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
    calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
    Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
    Sig1=var(X1)
    Sig2=var(X2)
    Sig=((n1-1)*Sig1+(n2-1)*Sig2)/(n1+n2-2)
    T=t(Xb1-Xb2)%*%ginv(Sig*(1/n1+1/n2))%*%(Xb1-Xb2)
    S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
    Power[w,1]=Power[w,1]+(S>criticalbis)
    Power[w,2]=Power[w,2]+(T>critical)
    Power[w,3]=Power[w,3]+(T>critical)*(Rayleigh<criticalthree)+(S>criticalbis)*(Rayleigh>criticalthree)
  }
}
Power=Power/M

save.image(file="Fig2.RData")







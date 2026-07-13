######################################################
#################Under the null#######################
######################################################
library(ICSNP)
library(LaplacesDemon)
library(Rfast)
library(MASS)
library(fastmatrix)
library("manifold") #package to compute the Fréchet Mean
library("movMF")
library("FNN")

rm(list=ls(all=TRUE))
set.seed(1);

p=3 # dimension
n1=200
n2=200
n=n1+n2 # sample sizes
M=1500 # replications
theta2=c(1,rep(0,p-1)); #theta_0


X1=array(0, dim=c(n1,p))
X2=array(0, dim=c(n2,p))
Xb1=array(0,dim=c(1,p))
Xb2=array(0,dim=c(1,p))
alpha=.05
critical=qchisq(1-alpha,p)
criticalbis=qchisq(.95,p-1)
criticalthree=qchisq(.5,p)
LL=8# Null and L-1 points in the alternative
xi=1
etapow=3
NN=6 #(NN is the number of estimators you will consider in the simulations)
AMSE=array(0, dim=c(NN, LL))
MSE=array(0, dim=c(NN, LL, etapow))
A=createM('Sphere')

# Claire, ci-dessous, j'ai calculé les MSE (le choix de la perte est discutable mais bon) pour deux estimateurs: cbind(Sp1, Sp2) qui empile donc les deux moyennes sphériques et le PTE. Les deux échantillons ci-dessous sont von Mises. Dans le texte de description, je suggère de tenter une ou plusieurs autres lois.


######## fonction pour calculer la moyenne trimmed

Meantr=function(Data, k, pp){
nnn=length(Data[,1])	
A=get.knn(Data, k, algo="CR")
Ind=A$nn.index
Disti=A$nn.dist
Means=array(0, dim=c(nnn,pp))
Dista=rep(0,nnn)
for (i in (1:nnn)){
#Dista[i]=var(Disti[i,])}
Means[i,]=apply(Data[Ind[i,],],2,mean)
#Means[i,]=Means[i,]/sqrt(sum(Means[i,]^2))
Dista[i]=sum((Data[Ind[i,],]-t(matrix(rep(Means[i,],k), ncol=k, nrow=pp)))^2)}	
Xtrim= Means[which.min(Dista), ]
Xtrim= apply(Data[Ind[which.min(Dista),],],2,mean)
Xtrim=  Xtrim/sqrt(sum(Xtrim^2))
return(Xtrim)   	
}

#### fonction pour générer une autre rot sym

InvPu=function(u,k){
  eacos=function(x){exp(-k*acos(x))*(1-x^2)^((p-3)/2)}
  cont=integrate(eacos,-1,1)
  const=cont$value
  pdf=function(x){(1/const)*eacos(x)}
  cdf=function(x){integrate(pdf,-1,x)}
  f <- function (x) {cdf(x)$value - u}
  return(uniroot(f,lower=-1,upper=1,tol=0.00001)$root)
}

X1=array(0,dim<-c(n1,p));
X2=array(0,dim<-c(n2,p));

Rot=array(0, dim=c(3,3,LL))
for (ell in (1:LL)){
 Rot[,,ell]=matrix(c(cos((ell-1)*pi/15),sin((ell-1)*pi/15),0, -sin((ell-1)*pi/15),cos((ell-1)*pi/15), 0, 0,0,1), nrow=3, ncol=3)}

UU=runif(M,0,1)

for (m in 1:M){
print(m)	
for (s in (1:etapow)){
for (ell in (1:LL)){
    eta=n^(-(s-1)/4)
    kappan=sqrt(p)*xi*eta
    theta1n=c(cos((ell-1)*pi/15),sin((ell-1)*pi/15),rep(0,p-2)); #theta1_n
    vartheta=cbind(theta1n, theta2)
 #First scheme: deux von Mises   
X1=rvmf(n1,theta1n, kappan)
X2=rvmf(n2,theta2, kappan)
 #Second scheme: deux von Mises contaminées
# X1=rvmf(n1,theta1n,kappan)
# Remp1=sample.int(n1,n1/4)
# X1[Remp1,]=rvmf(length(Remp1), -theta1n, kappan)
# X2=rvmf(n2,theta2,kappan)
# Remp2=sample.int(n2,n2/4)
# X2[Remp2,]=rvmf(length(Remp2), -theta2, kappan)
#Third scheme:
# w1=rep(0,n1)
# for (i in (1:n1)) {w1[i]=InvPu(runif(1),kappan)}
 # X1[,1]=w1
 # Echsub1=array(rnorm(n1*(p-1)),dim<-c(n1,p-1));
 # D12=diag(Echsub1%*%t(Echsub1))
 # Echsub1=(diag(sqrt(1/D12)))%*%Echsub1
 # X1[,2:p]=diag(sqrt(1-w1^2)) %*% Echsub1
 # X1=t(Rot[,,ell]%*%t(X1))
# w2=rep(0,n2)
# for (i in (1:n2)) {w2[i]=InvPu(runif(1),kappan)}
# X2[,1]=w2
# Echsub2=array(rnorm(n2*(p-1)),dim<-c(n2,p-1));
# D22=diag(Echsub2%*%t(Echsub2))
# Echsub2=(diag(sqrt(1/D22)))%*%Echsub2
# X2[,2:p]=diag(sqrt(1-w2^2)) %*% Echsub2
#Fourth scheme:
# X1=rvmf(n1,theta2,30*kappan)
# X2=rvmf(n2,theta2,30*kappan)
# Remp1=sample.int(n1,n1/4)
# Remp2=sample.int(n2,n2/4)
# w1=-.95
 # X1[Remp1,1]=w1
 # Echsub1=array(rnorm((n1/4)*(p-1)),dim<-c((n1/4),p-1));
 # D12=diag(Echsub1%*%t(Echsub1))
 # Echsub1=(diag(sqrt(1/D12)))%*%Echsub1
 # X1[Remp1,2:p]=(sqrt(1-w1^2)) *Echsub1
 # X1=t(Rot[,,ell]%*%t(X1))
# w2=-.95
# X2[Remp2,1]=w2
# Echsub2=array(rnorm((n2/4)*(p-1)),dim<-c((n2/4),p-1));
# D22=diag(Echsub2%*%t(Echsub2))
# Echsub2=(diag(sqrt(1/D22)))%*%Echsub2
# X2[Remp2,2:p]=(sqrt(1-w2^2)) * Echsub2


       
    Xb1=apply(X1,2,mean)
    Sp1=Xb1/sqrt(sum(Xb1^2))
    Xb2=apply(X2,2,mean)
    Sp2=Xb2/sqrt(sum(Xb2^2))
    Frech1=frechetMean(A, t(X1))
    Frech2=frechetMean(A, t(X2))
    Frechpool=frechetMean(A, t(rbind(X1,X2)))
    Trim1=Meantr(X1, n1/2,p)
    #print(Trim1)
    Trim2=Meantr(X2, n2/2,p)
    Trimpool=Meantr(rbind(X1, X2), n/2,p)
    Xbpool=apply(rbind(X1, X2),2,mean)
    Rayleigh=n*p*sum(Xbpool^2)
    pval=1-pchisq(Rayleigh, p)
    SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
    Sig1=var(X1)
    Sig2=var(X2)
    Sig=((n1-1)*Sig1+(n2-1)*Sig2)/(n1+n2-2)
    T=t(Xb1-Xb2)%*%ginv(Sig*(1/n1+1/n2))%*%(Xb1-Xb2)
    calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
    Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
    S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
    aa=((T>critical)*(UU[m]<pval)+(S>criticalbis)*(UU[m]>pval))*1
    a=1-as.numeric(aa)
    #print(a)
    thetacla=cbind(Sp1, Sp2)-vartheta
    thetaPTE=cbind(Sp1, Sp2)*(1-a)+cbind(SpMeanpool, SpMeanpool)*a-vartheta
    Frthetacla=cbind(Frech1, Frech2)-vartheta
    FrthetaPTE=cbind(Frech1, Frech2)*(1-a)+cbind(Frechpool, Frechpool)*a-vartheta
    Trimcla=cbind(Trim1, Trim2)-vartheta
    TrimPTE=cbind(Trim1, Trim2)*(1-a)+cbind(Trimpool, Trimpool)*a-vartheta
    if (s != 3){
    MSE[1, ell, s]=MSE[1, ell, s]+ (1/2)*n*eta^2*sum((thetacla)^2)
    MSE[2, ell, s]=MSE[2, ell, s]+ (1/2)*n*eta^2*sum((thetaPTE)^2)
    MSE[3, ell, s]=MSE[3, ell, s]+ (1/2)*n*eta^2*sum((Frthetacla)^2)
    MSE[4, ell, s]=MSE[4, ell, s]+ (1/2)*n*eta^2*sum((FrthetaPTE)^2)
    MSE[5, ell, s]=MSE[5, ell, s]+ (1/2)*n*eta^2*sum((Trimcla)^2)
    MSE[6, ell, s]=MSE[6, ell, s]+ (1/2)*n*eta^2*sum((TrimPTE)^2)
    }
    else{MSE[1, ell, s]=MSE[1, ell, s]+ sum((thetacla)^2)
    MSE[2, ell, s]=MSE[2, ell, s]+ sum((thetaPTE)^2)
    MSE[3, ell, s]=MSE[3, ell, s]+ sum((Frthetacla)^2)
    MSE[4, ell, s]=MSE[4, ell, s]+ sum((FrthetaPTE)^2)
    MSE[5, ell, s]=MSE[5, ell, s]+ sum((Trimcla)^2)
    MSE[6, ell, s]=MSE[6, ell, s]+ sum((TrimPTE)^2)
}
}
}
}

MSE=MSE/M




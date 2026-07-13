######################################################
###########Under the alt, rgm 3#######################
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
M=5000 # replications
theta1=c(1,rep(0,p-1)); #theta_0
theta2=c(1,rep(0,p-1)); #theta_0
L=1 # Null and L-1 points in the alternative, mettre L pair pour les Figs
#Wvec=c(3) #ici c'est le vecteur qui contient essentiellement les vitesses pour eta_n 
#W=length(Wvec) # the number of rates delta_n considered to generate (possibly) weak identifiability
xi=1;
Sw=4

#ici on va générer des échantillons avec des kappa différents (vitesses différentes)
X1=array(0, dim=c(n1,p))
X2=array(0, dim=c(n2,p))
Xb1=array(0,dim=c(1,p))
Xb2=array(0,dim=c(1,p))
Power=array(0, dim=c(2,Sw, L)) 
Stockstat=array(0, dim=c(2,M,L)) 
criticalbis=qchisq(.95,p-1)
Deltabis=rep(0,p-1);
Proj1=diag(p)- theta1%*%t(theta1)
Proj2=diag(p)- theta2%*%t(theta2)
taun=array(rep(0,p), dim=c(p,L)) #array of nun*taun


time=proc.time()
for (m in 1:M){
  eta=n^(-1/2)
  nu=1/(sqrt(n)*eta)
  for (ell in 1:L) # considering alternatives
  for (s in 1:Sw){
  {kappa1n=sqrt(p)*xi*n^(-(s-1)/4)
  kappa2n=sqrt(p)*xi
  theta1n=c(cos((ell-1)*pi/2),sin((ell-1)*pi/2),rep(0,p-2)); #theta1_n
  taun[,ell]=theta1n-theta1 #updating nun*taun
  taun[,ell]=taun[,ell]*sqrt(n1/n) #true taun
  X1=rvmf(n1,theta1+ sqrt(n/n1)*taun[,ell],kappa1n)
  X2=rvmf(n2,theta2,kappa2n)
  Xb1=apply(X1,2,mean)
  Xb2=apply(X2,2,mean)
  Xbpool=apply(rbind(X1, X2),2,mean)
  SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
  E1=mean(X1%*%SpMeanpool)
  E2=mean(X2%*%SpMeanpool)
  B1=1-mean((X1%*%SpMeanpool)^2)
  B2=1-mean((X2%*%SpMeanpool)^2)
  D1=E1/B1
  D2=E2/B2
  H=(n1/n)*D1^2*B1+(n2/n)*D2^2*B2
  calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
  Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
  S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
  Shetero=(n1*D1/E1*t(Xb1)%*%Projest%*%(Xb1)+n2*D2/E2*t(Xb2)%*%Projest%*%(Xb2))
  Shetero=Shetero-((n1^2/n)*(D1^2/H)*t(Xb1)%*%Projest%*%(Xb1))-((n2^2/n)*(D2^2/H)*t(Xb2)%*%Projest%*%(Xb2))
  Shetero=Shetero-2*((n1*n2/n)*(D1*D2/H)*t(Xb1)%*%Projest%*%(Xb2))
  Shetero=(p-1)*Shetero
  Stockstat[1,m, ell]=S
  Stockstat[2,m, ell]=Shetero
  Power[1,s,ell]=Power[1,s,ell]+(S>criticalbis)
  Power[2,s,ell]=Power[2, s, ell]+(Shetero>criticalbis)
  }
  }
  print(m)
}
Power=Power/M

save.image(file="Figheterorev.RData")
ylimmax=1;
lineylab=2.5;
linemain=2;
ht=.97;
cexht=.9;
cexn=1.1;
cexy=1.1;
alpha=.05
level=alpha*rep(1,6)

barplot(rbind(Power[1, , 1],Power[2, ,1]),beside=TRUE,ylim=c(0,ylimmax),col=c("olivedrab4", "blue"), names.arg=c("\u2113=0","\u2113=1","\u2113=2","\u2113=3"),legend.text = c("New (homo)", "New (hetero)"),args.legend = list(x=3.10,y=.97),axes=FALSE)
{mtext("Rejection frequencies",side=2,line=lineylab,cex=cexy);}
	abline(h=0)
	abline(h=alpha,lwd=.5)
	axis(side=2,at=.05*c(0:20))
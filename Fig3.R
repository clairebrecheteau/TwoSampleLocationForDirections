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
n1=200000
n2=200000
n=n1+n2 # sample sizes
M=50000 # replications
theta1=c(1,rep(0,p-1)); #theta_0
theta2=c(1,rep(0,p-1)); #theta_0
L=2 # Null and L-1 points in the alternative, mettre L pair pour les Figs
#Wvec=c(3) #ici c'est le vecteur qui contient essentiellement les vitesses pour eta_n 
#W=length(Wvec) # the number of rates delta_n considered to generate (possibly) weak identifiability
xi=1;

X1=array(0, dim=c(n1,p))
X2=array(0, dim=c(n2,p))
Xb1=array(0,dim=c(1,p))
Xb2=array(0,dim=c(1,p))
Power=array(0, dim=c(1,L)) 
Stockstat=array(0, dim=c(M,L)) 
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
  {kappan=sqrt(p)*xi*eta 
  theta1n=c(cos((ell-1)*pi/2),sin((ell-1)*pi/2),rep(0,p-2)); #theta1_n
  taun[,ell]=theta1n-theta1 #updating nun*taun
  taun[,ell]=taun[,ell]*sqrt(n1/n) #true taun
  X1=rvmf(n1,theta1+ sqrt(n/n1)*taun[,ell],kappan)
  X2=rvmf(n2,theta2,kappan)
  Xb1=apply(X1,2,mean)
  Xb2=apply(X2,2,mean)
  Xbpool=apply(rbind(X1, X2),2,mean)
  SpMeanpool=Xbpool/sqrt(sum(Xbpool^2))
  calJ=1-mean((rbind(X1, X2)%*%SpMeanpool)^2)
  Projest=diag(p)-SpMeanpool%*%t(SpMeanpool)
  S=(n1*n2/n)*((p-1)/calJ)*t(Xb1-Xb2)%*%Projest%*%(Xb1-Xb2)
  Stockstat[m, ell]=S
  Power[1,ell]=Power[1,ell]+(S>criticalbis)
  }
  print(m)
}
Power=Power/M

#ici on calcule des puissances théoriques avec tau_2=0
Msimutheo=100000
PowertheoTheo=rep(0,L);
Stockweak=array(0, dim=c(Msimutheo,L)) 

for (mmm in 1:Msimutheo){
  print(mmm)	
  for (ell in (1:L)){
    Y=xi*(sqrt(n2/n)*taun[,ell])+rnorm(p,0,1)
    Z=xi*(theta1+sqrt(n1/n)*taun[,ell])+rnorm(p,0,1)
    Zstand=Z/sqrt(sum(Z^2))
    V=t(Y)%*%(diag(p)- Zstand%*%t(Zstand))%*%Y
    Stockweak[mmm, ell]=V
    PowertheoTheo[ell]=PowertheoTheo[ell]+(V>criticalbis)
  }   
}
PowertheoTheo=PowertheoTheo/Msimutheo

#save.image(file="Fig2.RData")

###PLOT###
nr = 1
nc = 4
par(mfrow = c(1, L)) 
par(oma=c(1.8,.2,1.5,0));# Same options for all the figures
par(mar=c(2.5,4,.5,0.5));

ylimmax=0.6;
lineylab=3.5;
linemain=-1;
ht=.56;
cexht=.9;
cexell=1.0;
cexy=1.15;
lwddens=1.7;

#colvec=c("red","blue","chartreuse4");
colvec=c("darkorange","dodgerblue3");
colhist="gray97";
colborder="gray55";

xmax=15;
ymax=0.10;
nbreaks=500;

x=seq(0,xmax, by =.01)
for (ell in (1:L)){
	denschi2vec=dchisq(x,p-1,sum(xi*(sqrt(n2/n)*taun[,ell]))^2);
	densest=density(Stockweak[, ell], kernel="gaussian")
	hist(Stockstat[, ell], col=colhist,border=colborder,xlab="",ylab="", main="", freq=FALSE, xlim=c(4,xmax),ylim=c(0,ymax),breaks=seq(0,max(Stockstat),l=nbreaks))
	lines(x,denschi2vec, lty=1,lwd=lwddens,col=colvec[1])
	lines(densest, lty=1,lwd=lwddens, col=colvec[2])
	if (ell==1) {legend(4.5,.09,legend=c(expression(paste(chi[2]^{2}, "",sep="")),expression(paste(" weak limit",sep=""))),lty=1,col=colvec,lwd=1);}
	if (ell==1) {mtext(paste("\u2113=0",sep=""),side=3,line=linemain,cex=cexell);}
	if (ell==2) {mtext(paste("\u2113=1 ",sep=""),side=3,line=linemain,cex=cexell);}
	if (ell==3) {mtext(paste("\u2113=2 ",sep=""),side=3,line=linemain,cex=cexell);}
	if (ell==4) {mtext(paste("\u2113=3 ",sep=""),side=3,line=linemain,cex=cexell);}
	
}



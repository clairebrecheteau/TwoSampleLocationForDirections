
# load the correct file to generate the correct figure, for FIg13 put ymax=1 below

#load(file="Fig6.RData")
#load(file="Fig7.RData")
load(file="Fig8.RData")

par(mfrow = c(1,etapow)) 
par(oma=c(1.8,.2,1.5,0));# Same options for all the figures
par(mar=c(2.5,4,.5,0.5));

colusc='dodgerblue2';colssc=colusc;
coluloc='orange1';colsloc=coluloc;
coluhyb='firebrick '; colshyb=coluhyb;
colGI="snow4";
colLV="rosybrown3";

colgreens=c("olivedrab4","olivedrab3","olivedrab2","olivedrab1")
darkorange0=rgb(1,0.65,0)
darkorange=rgb(1,0.58,0)
deepskyblue=rgb(0,0.83,1)
deepskyblue0=rgb(0,0.9,1)
colorz=c("darkorange4","deepskyblue4","darkorange3","deepskyblue3","darkorange2","deepskyblue2","darkorange1","deepskyblue1",darkorange,deepskyblue,darkorange0,deepskyblue0)
color.mat=matrix(data=colorz,byrow=TRUE,ncol=2)

#ymax=max(MSE)+.2
ymax=1
ylimmax=1;
lwdd=1.5;
lineylab=2.5;
linemain=.5;
linesub=2.5;
cexmain=1.25;
cexy=.9;
cexynu=1.0;
ht=.0565;
cexht=.9;
cexell=1;

tau=c(0:(LL-1))
for (j in (1:etapow)){
plot(tau,MSE[1,,j],col="darkorange2",xlab="", main="", type="l",lty=1, ylab="", ylim=c(0,ymax),lwd=lwdd)	
{lines(tau, MSE[2,,j],col="darkorange2",type="l",lty=2,lwd=lwdd)}
{lines(tau, MSE[3,,j],col="deepskyblue2",type="l",lty=1,lwd=lwdd)}
{lines(tau, MSE[4,,j],col="deepskyblue2",type="l",lty=2,lwd=lwdd)}
{lines(tau, MSE[5,,j],col="olivedrab2",type="l",lty=1,lwd=lwdd)}
{lines(tau, MSE[6,,j],col="olivedrab2",type="l",lty=2,lwd=lwdd)}
if (j==1) {mtext(paste("s=0",sep=""),side=3,line=linemain,cex=cexell);
	          mtext(paste("MSE"),side=2,line=lineylab,cex=cexell);}
if (j==2) {mtext(paste("s=1 ",sep=""),side=3,line=linemain,cex=cexell);}
if (j==3) {mtext(paste("s=2 ",sep=""),side=3,line=linemain,cex=cexell);}
{mtext(paste("\u2113 ",sep=""),side=1,line=lineylab,cex=cexell);}
}



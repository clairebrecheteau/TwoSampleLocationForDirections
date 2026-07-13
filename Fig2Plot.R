
#In this file, we load Fig1.RData to produce the plots of Figure 2 with Power[,1], Figure 3 with Power[,2] and Figure 4 with Power[,3]

load("Fig2.RData")


#par(mfrow = c(1,W)) 
par(oma=c(1.8,.2,1.5,0));# Same options for all the figures
par(mar=c(2.5,4,.5,0.5));
cexy=.9;
lineylab=2.5;
alpha=.05;

# Below Power[,1] for Figure 2, Power[,2] for Figure 3 and Power[, 3] for Figure 4


barplot(rbind(Power[,3]),beside=TRUE, ylim=c(0, .1),col="olivedrab4",names.arg=c("\u2113=0","\u2113=1","\u2113=2","\u2113=3", "\u2113=4", "\u2113=5"), axes=FALSE)
{mtext("Rejection frequencies",side=2,line=lineylab+.5,cex=1.05*cexy);}
abline(h=alpha,lwd=.5)
abline(h=0)
axis(side=2,at=.05*c(0:20))
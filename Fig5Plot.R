load("Fig5.RData")

col_specified_right="olivedrab4";
col_Bingham_right="darkorange1";
col_lambda1_right="darkolivegreen3";
lwdrejfreq=1.5;
lwdpowerth=1.5;
ltyrejfreq=1;
ltypowerth=2;
cexn=1.05;
cexp=1.1;
cexell=1.0;
cexlegend=0.8;
alpha=.05

par(mfrow=c(1,2));
par(oma=c(1,0.1,2,1));
par(mar=c(4,4,1,1));

# Change V to change the sample sizes
V=1
#for (V in (1:3)){
tauvec=c(0:6)
for (w in (2:3)){
	if (w==3){
    plot(tauvec, Power[V, w,1,],ylim=c(0,.1),col=col_specified_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    points(tauvec,Power[V, w,2,],ylim=c(0,.1),col=col_Bingham_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    points(tauvec,Power[V, w,3,],ylim=c(0,.1),col=col_lambda1_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    abline(h=alpha,lwd=.5)
   {mtext("\u2113",side=1,line=2.5,cex=cexell);}
   
   }
    else{
    plot(tauvec, Power[V, w,1,],ylim=c(0,1),col=col_specified_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    points(tauvec,Power[V, w,2,],ylim=c(0,1),col=col_Bingham_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    points(tauvec,Power[V, w,3,],ylim=c(0,.1),col=col_lambda1_right,xlab="",ylab="",typ='l',lty=ltyrejfreq,lwd=lwdrejfreq)
    abline(h=alpha,lwd=.5)
   {mtext("\u2113",side=1,line=2.5,cex=cexell);}
   {
   legend(0,.985,legend=c("LSV", "Hot", "New"),col=c("olivedrab4","darkorange1","darkolivegreen3"),lwd=lwdrejfreq,lty=c(ltyrejfreq, ltyrejfreq),cex=cexlegend);}
    {mtext("Empirical rejection frequency",side=2,line=2.5,cex=cexell);}
   }
   }
#   }
   
  
    
#    if ((i==1) & (j==1)) {
 #     legend(0,.985,legend=c(expression(paste(phi[theta*"+"],sep="")),expression(paste(phi[theta*"+"]," (as)",sep="")),expression(paste(phi["+"],sep="")),expression(paste(phi["+"], #" (as)",sep="")),expression(paste(phi[Bing],sep="")),expression(paste(phi[Bing], #" (as)",sep=""))),col=c(rep(col_specified_right,2),rep(col_lambda1_right,2),rep(col_Bingham_right,2)),lwd=lwdrejfreq,lty=c(ltyrejfreq,ltypowerth),cex=cexlegend);
 #   }
 # }
#}
#dev.off()


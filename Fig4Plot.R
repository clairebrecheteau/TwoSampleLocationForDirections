load("Fig6.RData")

col_specified_right="olivedrab4"
col_Bingham_right="darkorange1"
col_lambda1_right="darkolivegreen3"
col_lambda2_right="darkolivegreen2"
col_lambda3_right="darkolivegreen1"

lwdrejfreq=1.5
ltyrejfreq=1
ltyrejfreq2=2

cexell=1.2
cexlegend=0.65

alpha=.05

par(mfrow=c(1,3))
par(oma=c(1,0.1,2,1))
par(mar=c(4,4,1,1))

tauvec=0:6

plot(tauvec, Power[1,1,], ylim=c(0,1), col=col_specified_right, xlab="", ylab="", typ='l',
     lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[1,2,], col=col_Bingham_right, typ='l', lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[1,4,], col=col_lambda1_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[1,3,], col=col_lambda2_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[1,5,], col=col_lambda3_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
abline(h=alpha, lwd=.5)

legend(0, .985,
       legend=c("LSV", "Hot", "New(.9)", "New(.5)", "New(.1)"),
       col=c("olivedrab4","darkorange1","darkolivegreen3","darkolivegreen2","darkolivegreen1"),
       lwd=lwdrejfreq,
       lty=c(ltyrejfreq,ltyrejfreq,ltyrejfreq2,ltyrejfreq2,ltyrejfreq2),
       cex=cexlegend)

mtext("\u2113", side=1, line=3.5, cex=cexell)
mtext("Empirical rejection frequency", side=2, line=2.5, cex=cexell)

limitpow = max(range(Power[2,,])) + .01

plot(tauvec, Power[2,1,], ylim=c(0,limitpow), col=col_specified_right, xlab="", ylab="", typ='l',
     lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[2,2,], col=col_Bingham_right, typ='l', lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[2,4,], col=col_lambda1_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[2,3,], col=col_lambda2_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[2,5,], col=col_lambda3_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
abline(h=alpha, lwd=.5)

mtext("\u2113", side=1, line=3.5, cex=cexell)

limitpow = max(range(Power[3,,])) + .01

plot(tauvec, Power[3,1,], ylim=c(0,limitpow), col=col_specified_right, xlab="", ylab="", typ='l',
     lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[3,2,], col=col_Bingham_right, typ='l', lty=ltyrejfreq, lwd=lwdrejfreq)
points(tauvec, Power[3,4,], col=col_lambda1_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[3,3,], col=col_lambda2_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
points(tauvec, Power[3,5,], col=col_lambda3_right, typ='l', lty=ltyrejfreq2, lwd=lwdrejfreq)
abline(h=alpha, lwd=.5)

mtext("\u2113", side=1, line=3.5, cex=cexell)



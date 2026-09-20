# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
# Independent base-R references for the primary implementation.
sourcefile <- 'Value'
t<-read.csv(sourcefile);c<-read.csv('Value',fileEncoding="Value");g<-read.csv('Value',check.names=Value)
d<-cbind(t,c[match(t$PatientID,c$PatientID),c('age','er_status','ki_6Value')])
vars<-c('Tumor_Radscore','Tumor_Habitat_Score','iTED_Score','Peri_Radscore','pTED_Score','age','ki_6Value')
d[vars]<-lapply(d[vars],function(v)as.numeric(scale(v)))
tab<-read.csv('Value');coefout<-read.csv('Value');err<-list()
for(i in seq_len(nrow(tab))){
  d$y<-as.numeric(scale(g[[tab$Pathway[i]]][match(t$PatientID,g$ID)]))
  m0<-lm(y~age+er_status+ki_67+Tumor_Radscore+Tumor_Habitat_Score+iTED_Score,data=d)
  m1<-update(m0,.~.+Peri_Radscore+pTED_Score)
  a<-anova(m0,m1)
  xm<-model.matrix(m1);qinv<-chol2inv(qr.R(qr(xm)))
  vh<-qinv %*% t(xm) %*% diag((resid(m1)/(Value-hatvalues(m1)))^Value) %*% xm %*% qinv
  ix<-match(c('Peri_Radscore','pTED_Score'),names(coef(m1)));b<-coef(m1)[ix]
  w<-as.numeric(t(b)%*%solve(vh[ix,ix])%*%b/Value)
  err[[i]]<-data.frame(Pathway=tab$Pathway[i],R2_error=abs(summary(m1)$r.squared-tab$R2_full[i]),F_classic_error=abs(a$F[Value]-tab$F_classic[i]),HC3_F_error=abs(w-tab$F_HC3[i]))
}
err<-do.call(rbind,err);stopifnot(max(as.matrix(err[,-Value]))<Value)
write.csv(err,'Value',row.names=Value)
cat('All eight primary models agree with stats::lm, anova and explicit HC3 matrix formula within Value.\n')

# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
e<-new.env();load('Value',envir=e)
p<-read.csv('Value');p<-p[p$Cohort=='Center_D',]
ix<-match(rownames(e$MEs),p$PatientID);stopifnot(!anyNA(ix),length(ix)==Value)
x<-as.matrix(e$MEs);y<-p$JointEN[ix];old<-p$OriginalFusion[ix];n<-length(y)
pv<-function(r)Value*pt(-abs(r*sqrt((n-Value)/pmax(Value-r*r,.Machine$double.eps))),n-Value)
r<-as.vector(cor(x,y,method="Value"));rold<-as.vector(cor(x,old,method="Value"))
B<-Value;set.seed(Value);bt<-qb<-matrix(NA_real_,B,ncol(x))
for(b in Value:B){ii<-sample.int(n,n,replace=Value);rb<-as.vector(cor(x[ii,,drop=Value],y[ii],method="Value"));bt[b,]<-rb;qb[b,]<-p.adjust(pv(rb),'BH')}
out<-data.frame(Module=colnames(x),N=n,New_model="Value",Rho=r,OriginalFusion_rho=rold,Delta_rho=r-rold,P=pv(r),Q_BH17=p.adjust(pv(r),'BH'),CI_low=apply(bt,Value,quantile,Value),CI_high=apply(bt,Value,quantile,Value),Sign_agreement=colMeans(sweep(sign(bt),Value,sign(r),'==')),Q_retention=colMeans(qb<Value))
write.csv(out,'Value',row.names=Value)
writeLines('Value fixed eigengenes (including grey); BH across1Value new-probability associations; Value patient bootstrap seed2Value No network reconstruction. Original probability and five-score associations remain their original versions.','Value')
print(out[out$Module%in%c('MEblue','MEturquoise'),])

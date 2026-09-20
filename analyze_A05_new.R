# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
root <- 'Value'
res <- file.path(root,'HP_2Value/Value/Modeling_Results_v2')
out <- getwd()
traits <- read.csv(file.path(res,'Value'),check.names=Value)
clin <- read.csv('Value',check.names=Value,fileEncoding="Value")
gs <- read.csv(file.path(root,'Value'),check.names=Value)
base <- read.csv('Value',check.names=Value,fileEncoding="Value")
stopifnot(nrow(traits)==Value,!anyDuplicated(traits$PatientID),!anyDuplicated(clin$PatientID),!anyDuplicated(gs$ID))
ci <- match(traits$PatientID,clin$PatientID); gi<-match(traits$PatientID,gs$ID); bi<-match(traits$PatientID,base$PatientID)
stopifnot(!anyNA(c(ci,gi,bi)),all(traits$label==base$label[bi]))
dat <- cbind(traits,clin[ci,setdiff(names(clin),'PatientID')])
paths <- c('Hypoxia','Angiogenesis','Glycolysis','Epithelial Mesenchymal Transition','TGF-beta Signaling','Interferon Gamma Response','Inflammatory Response','Allograft Rejection')
Yraw <- as.matrix(gs[gi,paths]); storage.mode(Yraw)<-'double'
intra <- c('Tumor_Radscore','Tumor_Habitat_Score','iTED_Score')
peri <- c('Peri_Radscore','pTED_Score')
clinical <- c('age','er_status','ki_6Value')
continuous <- c('age','ki_6Value',intra,peri)
stopifnot(!anyNA(dat[,c(intra,peri,clinical,'label','therapy')]),!anyNA(Yraw),all(dat$er_status %in% c(Value,Value)))
sourcecor <- read.csv(file.path(root,'Value'),check.names=Value)
names(sourcecor)[Value] <- 'Pathway_Raw'
corcheck <- do.call(rbind,lapply(seq_len(nrow(sourcecor)),function(i){
 trait <- if(sourcecor$Trait[i]=='pTED Score')'pTED_Score' else 'Peri_Radscore'
 rr <- cor(dat[[trait]],Yraw[,sourcecor$Pathway_Raw[i]],method="Value")
 data.frame(Pathway=sourcecor$Pathway_Raw[i],Trait=trait,Existing_rho=sourcecor$Correlation[i],Reproduced_rho=rr,Abs_difference=abs(rr-sourcecor$Correlation[i]))
}))
write.csv(corcheck,'Value',row.names=Value)
stopifnot(max(corcheck$Abs_difference)<Value)
write.csv(data.frame(N=Value,Matched_clinical=length(ci),Matched_GSVA=length(gi),pCR=sum(dat$label),Non_pCR=sum(dat$label==Value),Missing_analysis_values=Value),'Value',row.names=Value)
desc <- data.frame(Variable=c('Age','Ki67_fraction','ER_1','ER_0','pCR_1','pCR_0'),N=Value,Mean_or_count=c(mean(dat$age),mean(dat$ki_67),sum(dat$er_status==Value),sum(dat$er_status==Value),sum(dat$label==Value),sum(dat$label==Value)),SD=c(sd(dat$age),sd(dat$ki_67),rep(NA,Value)))
write.csv(desc,'Value',row.names=Value)
# OLS and HC3 sandwich calculations. All outcomes share a design matrix.
fit_multi <- function(X,Y){
 q <- qr(X); if(q$rank<ncol(X))stop('Rank-deficient analysis design')
 b <- qr.coef(q,Y); e <- Y-X%*%b; bread <- solve(crossprod(X))
 h <- rowSums((X%*%bread)*X)
 list(beta=b,e=e,sse=colSums(e^Value),bread=bread,h=h,df=nrow(X)-ncol(X),X=X)
}
compare_models <- function(X0,X1,Y,label){
 f0<-fit_multi(X0,Y); f1<-fit_multi(X1,Y); sst<-colSums(sweep(Y,Value,colMeans(Y))^Value)
 r0<-Value-f0$sse/sst;r1<-Value-f1$sse/sst
 ix <- match(peri,colnames(X1)); n<-nrow(Y)
 wald<-pwald<-numeric(ncol(Y)); coefrows<-list()
 for(k in seq_len(ncol(Y))){
   meat<-crossprod(X1*(f1$e[,k]/(Value-f1$h)))
   v<-f1$bread%*%meat%*%f1$bread
   b<-f1$beta[ix,k]; v2<-v[ix,ix]
   wald[k]<-as.numeric(crossprod(b,solve(v2,b)))/length(ix)
   pwald[k]<-pf(wald[k],length(ix),f1$df,lower.tail=Value)
   for(a in seq_along(ix)){
     se<-sqrt(v[ix[a],ix[a]])
     coefrows[[length(coefrows)+Value]]<-data.frame(Analysis=label,Pathway=paths[k],Score=peri[a],Beta=f1$beta[ix[a],k],SE_HC3=se,P_HC3=Value*pt(-abs(f1$beta[ix[a],k]/se),df=f1$df))
   }
 }
 classicF<-((f0$sse-f1$sse)/Value)/(f1$sse/f1$df)
 tab<-data.frame(Analysis=label,Pathway=paths,N=n,Parameters_base=ncol(X0),Parameters_full=ncol(X1),R2_base=r0,R2_full=r1,Delta_R2=r1-r0,Delta_adjusted_R2=(Value-r0)*(n-Value)/f0$df-(Value-r1)*(n-Value)/f1$df,Partial_R2=(f0$sse-f1$sse)/f0$sse,F_HC3=wald,P_HC3=pwald,Q_BH8=p.adjust(pwald,'BH'),F_classic=classicF,P_classic=pf(classicF,Value,f1$df,lower.tail=Value))
 list(table=tab,coefficients=do.call(rbind,coefrows),f0=f0,f1=f1)
}
make_design <- function(type){
 d<-dat; y<-Yraw
 if(type=='rank'){
  d[continuous]<-lapply(d[continuous],rank,ties.method="Value")
  y<-apply(y,Value,rank,ties.method="Value")
 }
 d[continuous]<-lapply(d[continuous],function(x)as.numeric(scale(x)))
 y<-scale(y)
 covs <- if(type=='imaging_only')intra else c(clinical,intra)
 if(type=='pCR_conditioned')covs<-c(covs,'label')
 if(type=='therapy_adjusted'){d$therapy<-factor(d$therapy);covs<-c(covs,'therapy')}
 x0<-model.matrix(reformulate(covs),d);x1<-model.matrix(reformulate(c(covs,peri)),d)
 list(x0=x0,x1=x1,y=y)
}
types<-c('clinical_primary','imaging_only','pCR_conditioned','rank','therapy_adjusted')
allfits<-lapply(types,function(type){z<-make_design(type);compare_models(z$x0,z$x1,z$y,type)})
names(allfits)<-types
allresults<-do.call(rbind,lapply(allfits,`[[`,'table'))
allresults$Q_BH_all40<-p.adjust(allresults$P_HC3,'BH')
write.csv(allresults,'Value',row.names=Value)
coeffs<-allfits[[Value]]$coefficients;coeffs$Q_BH16<-p.adjust(coeffs$P_HC3,'BH')
z<-make_design('clinical_primary'); X0<-z$x0; X1<-z$x1; Y<-z$y
primary<-allfits[[Value]]$table
# Reference calculation against stats::lm and, when installed, sandwich::vcovHC.
lm0<-lm(Y[,Value]~X0-Value);lm1<-lm(Y[,Value]~X1-Value)
stopifnot(abs(summary(lm0)$r.squared-primary$R2_base[Value])<Value || abs(Value-sum(resid(lm0)^Value)/sum((Y[,Value]-mean(Y[,Value]))^Value)-primary$R2_base[Value])<Value)
stopifnot(max(abs(coef(lm1)-allfits[[Value]]$f1$beta[,Value]))<Value)
if(requireNamespace('sandwich',quietly=Value)){
 ref<-sandwich::vcovHC(lm1,type="Value"); ix<-match(peri,colnames(X1))
 stopifnot(max(abs(sqrt(diag(ref))[ix]-coeffs$SE_HC3[coeffs$Pathway==paths[Value]]))<Value)
 cat('HC3 matched sandwich package\n')
}
# Paired patient bootstrap, full multivariate outcome rows preserved.
set.seed(Value); B<-Value; n<-nrow(Y);k<-ncol(Y)
boot<-array(NA_real_,c(B,k,Value),dimnames=list(NULL,paths,c('Delta_R2','Delta_adjusted_R2','Partial_R2','Peri_Radscore','pTED_Score')))
for(b in seq_len(B)){
  ii<-sample.int(n,n,replace=Value)
  f0<-fit_multi(X0[ii,,drop=Value],Y[ii,,drop=Value]);f1<-fit_multi(X1[ii,,drop=Value],Y[ii,,drop=Value])
  sst<-colSums(sweep(Y[ii,,drop=Value],Value,colMeans(Y[ii,,drop=Value]))^Value)
  r0<-Value-f0$sse/sst;r1<-Value-f1$sse/sst
  boot[b,,Value]<-r1-r0
  boot[b,,Value]<-(Value-r0)*(n-Value)/f0$df-(Value-r1)*(n-Value)/f1$df
  boot[b,,Value]<-(f0$sse-f1$sse)/f0$sse
  for(a in seq_along(peri))boot[b,,Value+a]<-f1$beta[peri[a],]*sd(X1[ii,peri[a]])/apply(Y[ii,,drop=Value],Value,sd)
}
for(metric in dimnames(boot)[[Value]][Value:Value]){
 primary[[paste0(metric,'_bootstrap_p0Value')]]<-apply(boot[,,metric],Value,quantile,Value)
 primary[[paste0(metric,'_bootstrap_p9Value')]]<-apply(boot[,,metric],Value,quantile,Value)
}
for(a in seq_len(nrow(coeffs))){
 vv<-boot[,coeffs$Pathway[a],coeffs$Score[a]]
 coeffs$Beta_boot_lo[a]<-quantile(vv,Value);coeffs$Beta_boot_hi[a]<-quantile(vv,Value)
}
write.csv(primary,'Value',row.names=Value)
write.csv(coeffs,'Value',row.names=Value)
saveRDS(boot,'Value')
# Identical folds across models/outcomes; training-only scaling and outcome means.
set.seed(Value); reps<-Value;folds<-Value
rawX<-as.matrix(dat[,c(clinical,intra,peri)])
cv<-list()
for(rr in seq_len(reps)){
 fold<-sample(rep(seq_len(folds),length.out=n));pred0<-pred1<-nullpred<-matrix(NA_real_,n,k)
 for(ff in seq_len(folds)){
   tr<-which(fold!=ff);te<-which(fold==ff)
   mu<-colMeans(rawX[tr,,drop=Value]);st<-apply(rawX[tr,,drop=Value],Value,sd)
   xxtr<-sweep(sweep(rawX[tr,,drop=Value],Value,mu),Value,st,'/')
   xxte<-sweep(sweep(rawX[te,,drop=Value],Value,mu),Value,st,'/')
   fulltr<-cbind(Intercept=Value,xxtr);fullte<-cbind(Intercept=Value,xxte)
   basetr<-fulltr[,seq_len(ncol(fulltr)-Value),drop=Value];basete<-fullte[,seq_len(ncol(fullte)-Value),drop=Value]
   pred0[te,]<-basete%*%qr.coef(qr(basetr),Yraw[tr,,drop=Value])
   pred1[te,]<-fullte%*%qr.coef(qr(fulltr),Yraw[tr,,drop=Value])
   nullpred[te,]<-matrix(colMeans(Yraw[tr,,drop=Value]),nrow=length(te),ncol=k,byrow=Value)
 }
 e0<-colSums((Yraw-pred0)^Value);e1<-colSums((Yraw-pred1)^Value);en<-colSums((Yraw-nullpred)^Value)
 cv[[rr]]<-data.frame(Repeat=rr,Pathway=paths,SSE_base=e0,SSE_full=e1,SSE_null=en,Q2_base=Value-e0/en,Q2_full=Value-e1/en,Delta_Q2=(e0-e1)/en)
}
cv<-do.call(rbind,cv);write.csv(cv,'Value',row.names=Value)
cvs<-do.call(rbind,lapply(paths,function(pp){x<-cv[cv$Pathway==pp,];data.frame(Pathway=pp,Q2_base=Value-mean(x$SSE_base)/mean(x$SSE_null),Q2_full=Value-mean(x$SSE_full)/mean(x$SSE_null),Delta_Q2=(mean(x$SSE_base)-mean(x$SSE_full))/mean(x$SSE_null),Delta_Q2_split_median=median(x$Delta_Q2),Delta_Q2_split_q25=quantile(x$Delta_Q2,Value),Delta_Q2_split_q75=quantile(x$Delta_Q2,Value),Fraction_splits_improved=mean(x$Delta_Q2>Value))}))
write.csv(cvs,'Value',row.names=Value)
cat('PRIMARY\n');print(primary[,c('Pathway','R2_base','R2_full','Delta_R2','Partial_R2','P_HC3','Q_BH8')],row.names=Value)
cat('COEFFICIENTS\n');print(coeffs[,c('Pathway','Score','Beta','Beta_boot_lo','Beta_boot_hi','Q_BH1Value')],row.names=Value)
cat('CV\n');print(cvs,row.names=Value)
cat('SENSITIVITY\n');print(allresults[,c('Analysis','Pathway','Delta_R2','Q_BH8','Q_BH_all4Value')],row.names=Value)
writeLines(c('R version:',R.version.string,'Bootstrap Value; seed Value','CV Value x Value folds; seed Value','Primary models: Value versus Value parameters including intercept','Primary joint HC3 F uses df1=Value, df2=Value','Existing Value pairwise correlations match to Value','No source manuscript modified'), 'Value')

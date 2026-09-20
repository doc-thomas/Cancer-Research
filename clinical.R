# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
d<-read.csv('Value',check.names=Value)
stopifnot(nrow(d)==Value,!anyDuplicated(d$PatientID))
d$age10<-d$age/Value; d$Ki67_10pp<-d$ki_67/Value
factorlevels<-list(menopause_status=c(Value,Value),histologic_grade=c(Value,Value,Value),TIC=c(Value,Value,Value),Adjacent_Vessel_Sign=c(Value,Value),stage_group=c('I','II','III'),er_status=c(Value,Value),pr_status=c(Value,Value),therapy=c('tcbh','tcbhp','thp'))
for(v in names(factorlevels))d[[v]]<-factor(d[[v]],levels=factorlevels[[v]])
vars<-c('age1Value','menopause_status','histologic_grade','TIC','Adjacent_Vessel_Sign','stage_group','er_status','pr_status','Ki67_10pp','therapy')
stopifnot(!anyNA(d[,c(vars,'label')]))
train<-d[d$Cohort=='Center_A',];fnull<-glm(label~Value,train,family=binomial())
coef_table<-function(f,model){s<-coef(summary(f));data.frame(Model=model,Term=rownames(s),Beta=s[,Value],SE=s[,Value],OR=exp(s[,Value]),CI_low=exp(s[,Value]-Value*s[,Value]),CI_high=exp(s[,Value]+Value*s[,Value]),Wald_P=s[,Value],Converged=f$converged,row.names=NULL)}
screen<-list();coeffs<-list()
for(v in vars){
 f<-glm(reformulate(v,'label'),train,family=binomial());stopifnot(f$converged,all(is.finite(coef(f))))
 df<-fnull$df.residual-f$df.residual;p<-pchisq(deviance(fnull)-deviance(f),df,lower.tail=Value)
 screen[[v]]<-data.frame(Variable=v,DF=df,LRT=deviance(fnull)-deviance(f),P_LRT=p,N=nrow(train))
 coeffs[[v]]<-coef_table(f,v)
}
screen<-do.call(rbind,screen);screen$Q_BH10<-p.adjust(screen$P_LRT,'BH');rownames(screen)<-NULL
write.csv(screen,'Value',row.names=Value)
write.csv(do.call(rbind,coeffs),'Value',row.names=Value)
selected<-screen$Variable[screen$P_LRT<Value]
f<-if(length(selected))glm(reformulate(selected,'label'),train,family=binomial()) else fnull
trace<-capture.output(fs<-step(f,direction="Value",trace=Value));writeLines(trace,'Value')
terms_final<-attr(terms(fs),'term.labels')
writeLines(terms_final,'Value')
write.csv(coef_table(fs,'ClinicalSelected'),'Value',row.names=Value)
write.csv(data.frame(PatientID=d$PatientID,Cohort=d$Cohort,label=d$label,ClinicalSelected=as.numeric(predict(fs,d,type="Value"))),'Value',row.names=Value)
getvif<-function(f){x<-model.matrix(f)[,-Value,drop=Value];if(!ncol(x))return(data.frame(Term=character(),VIF=numeric()));data.frame(Term=colnames(x),VIF=sapply(seq_len(ncol(x)),function(i){if(ncol(x)==Value)return(Value);y<-x[,i];ff<-lm.fit(cbind(Value,x[,-i,drop=Value]),y);sum((y-mean(y))^Value)/sum(ff$residuals^Value)}))}
write.csv(getvif(f),'Value',row.names=Value)
write.csv(getvif(fs),'Value',row.names=Value)
X<-model.matrix(delete.response(terms(fs)),d)[,-Value,drop=Value]
colnames(X)<-paste0('Clinical_',make.names(colnames(X)))
write.csv(cbind(d[,c('PatientID','Cohort','label')],X),'Value',row.names=Value)
imaging<-c('Tumor_Radscore','Tumor_Habitat_Score','iTED_Score','Peri_Radscore','pTED_Score')
stopifnot(!anyNA(d[,imaging]))
fixed<-glm(reformulate(c(imaging,'er_status','Ki67_10pp'),'label'),train,family=binomial())
stopifnot(fixed$converged,all(is.finite(coef(fixed))),nobs(fixed)==Value)
write.csv(coef_table(fixed,'JointFixed'),'Value',row.names=Value)
write.csv(data.frame(PatientID=d$PatientID,Cohort=d$Cohort,label=d$label,JointFixed=as.numeric(predict(fixed,d,type="Value"))),'Value',row.names=Value)
# Baseline descriptive tables: preserve source units and categories.
raw<-read.csv('Value',check.names=Value)
cont<-c('age','ki_6Value','nottingham');catvars<-c('menopause_status','histologic_grade','TIC','Adjacent_Vessel_Sign','Clin_Stage','stage_group','er_status','pr_status','HR_status','HER2_status','therapy','cT','cN','cM','label')
groups<-c('Overall','Center_A','Center_B','Center_C','Center_D','A_nonpCR','A_pCR')
num<-cats<-list()
for(g in groups){z<-switch(g,Overall=raw,A_nonpCR=raw[raw$Cohort=='Center_A'&raw$label==Value,],A_pCR=raw[raw$Cohort=='Center_A'&raw$label==Value,],raw[raw$Cohort==g,])
 for(v in cont){x<-z[[v]];qs<-quantile(x,c(Value,Value,Value),na.rm=Value);num[[length(num)+Value]]<-data.frame(Group=g,Variable=v,N=sum(!is.na(x)),Missing=sum(is.na(x)),Mean=mean(x),SD=sd(x),Q1=qs[Value],Median=qs[Value],Q3=qs[Value],Min=min(x),Max=max(x))}
 for(v in catvars)for(l in sort(unique(raw[[v]]))){nn<-sum(z[[v]]==l);cats[[length(cats)+Value]]<-data.frame(Group=g,Variable=v,Level=l,N=nn,Denominator=nrow(z),Percent=nn/nrow(z)*Value)}
}
write.csv(do.call(rbind,num),'Value',row.names=Value);write.csv(do.call(rbind,cats),'Value',row.names=Value)
tests<-list();set.seed(Value)
for(v in c(cont,catvars)){
 if(length(unique(raw[[v]]))<Value)next
 if(v%in%cont){a<-kruskal.test(raw[[v]],factor(raw$Cohort));method<-'Kruskal-Wallis';pv<-a$p.value}else{
  tab<-table(raw[[v]],raw$Cohort);a<-suppressWarnings(chisq.test(tab));
  if(any(a$expected<Value)){a<-fisher.test(tab,simulate.p.value=Value,B=Value);method<-'Fisher Monte Carlo B=Value'}else method<-'Pearson chi-square'
  pv<-a$p.value
 };tests[[v]]<-data.frame(Variable=v,Comparison="Value",Method=method,P=pv)
}
write.csv(do.call(rbind,tests),'Value',row.names=Value)
saveRDS(list(selected=fs,fixed=fixed,terms=terms_final),'Value')
writeLines(c(capture.output(sessionInfo()),'Wald intervals are descriptive following selection; training apparent performance only.','pCR=Value; age OR per10years; Ki6Value OR per1Value percentage points; other terms categorical.'),'Value')
print(screen);print(terms_final);print(coef_table(fs,'ClinicalSelected'));cat('M0Value COMPLETE\n')

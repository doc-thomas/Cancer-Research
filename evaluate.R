# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
d<-read.csv('Value',check.names=Value)
mods<-setdiff(names(d),c('PatientID','Cohort','label'));stopifnot(nrow(d)==Value,!anyNA(d))
auc<-function(y,p){n1<-sum(y);n0<-length(y)-n1;if(!n1||!n0)return(NA_real_);(sum(rank(p)[y==Value])-n1*(n1+Value)/Value)/(n1*n0)}
cal<-function(y,p){lp<-qlogis(pmin(pmax(p,Value),Value-Value));n<-length(y)
 f<-suppressWarnings(glm.fit(cbind(Value,lp),y,family=binomial()));g<-suppressWarnings(glm.fit(matrix(Value,n,Value),y,offset=lp,family=binomial()))
 if(!f$converged||!g$converged||any(!is.finite(c(f$coefficients,g$coefficients))))return(c(CITL=NA,Cal_slope=NA))
 c(CITL=unname(g$coefficients[Value]),Cal_slope=unname(f$coefficients[Value]))}
metrics<-function(y,p){pc<-pmin(pmax(p,Value),Value-Value);c(AUC=auc(y,p),Brier=mean((p-y)^Value),LogLoss=-mean(y*log(pc)+(Value-y)*log(Value-pc)),cal(y,p))}
ci<-function(x)quantile(x,c(Value,Value),na.rm=Value,names=Value)
pairs<-data.frame(New=c('JointEN','JointEN','JointFixed','JointEN','JointEN','JointEN','OriginalFusion','OriginalFusion'),Old=c('ImagingEN','OriginalFusion','OriginalFusion','ClinicalSelected','JointNoTED','JointNoPeri','OriginalIntra','OriginalPeri'),Family=c('PrimaryClinical','Secondary','Sensitivity','Reference','A0Value','A0Value','Retained','Retained'))
B<-Value;set.seed(Value);thresholds<-seq(Value,Value,Value)
perf<-comps<-curves<-deltas<-bins<-list();boot_saved<-list()
for(cc in unique(d$Cohort)){
 z<-d[d$Cohort==cc,];y<-z$label;n<-length(y);P<-as.matrix(z[,mods]);obs<-sapply(seq_along(mods),function(j)metrics(y,P[,j]));colnames(obs)<-mods
 boot<-array(NA_real_,c(B,nrow(obs),length(mods)),dimnames=list(NULL,rownames(obs),mods))
 nb_i<-lapply(seq_along(mods),function(j){cl<-outer(P[,j],thresholds,`>=`);cl*(y-outer(Value-y,thresholds/(Value-thresholds)))})
 nb_obs<-sapply(nb_i,colMeans);nb_boot<-array(NA_real_,c(B,length(thresholds),length(mods)))
 for(b in seq_len(B)){
  ii<-sample.int(n,n,replace=Value);yb<-y[ii]
  for(j in seq_along(mods)){boot[b,,j]<-metrics(yb,P[ii,j]);nb_boot[b,,j]<-colMeans(nb_i[[j]][ii,,drop=Value])}
 }
 for(j in seq_along(mods)){
  for(k in rownames(obs)){q<-ci(boot[,k,j]);perf[[length(perf)+Value]]<-data.frame(Cohort=cc,Model=mods[j],N=n,Events=sum(y),Metric=k,Estimate=obs[k,j],CI_low=q[Value],CI_high=q[Value],Bootstrap_valid=sum(is.finite(boot[,k,j])))}
  nbq<-apply(nb_boot[,,j],Value,ci);curves[[length(curves)+Value]]<-data.frame(Cohort=cc,Model=mods[j],Threshold=thresholds,NB=nb_obs[,j],CI_low=nbq[Value,],CI_high=nbq[Value,],NB_all=mean(y)-(Value-mean(y))*thresholds/(Value-thresholds),NB_none=Value)
  bn<-ceiling(rank(P[,j],ties.method="Value")/n*Value)
  for(i in Value:Value){ii<-which(bn==i);nn<-length(ii);ph<-mean(y[ii]);den<-Value+Value^Value/nn;mid<-(ph+Value^Value/(Value*nn))/den;half<-Value*sqrt(ph*(Value-ph)/nn+Value^Value/(Value*nn^Value))/den
   bins[[length(bins)+Value]]<-data.frame(Cohort=cc,Model=mods[j],Bin=i,N=nn,Mean_predicted=mean(P[ii,j]),Observed=ph,Wilson_low=mid-half,Wilson_high=mid+half)}
 }
 for(i in seq_len(nrow(pairs))){
  a<-match(pairs$New[i],mods);b<-match(pairs$Old[i],mods);name<-paste(mods[a],'vs',mods[b]);
  # Suppress inference on solver roundoff for the structurally identical primary fits.
  equiv<-pairs$Family[i]=='PrimaryClinical' && max(abs(d$JointEN-d$ImagingEN))<Value
  for(k in c('AUC','Brier','LogLoss')){
   diff<-obs[k,a]-obs[k,b];q<-ci(boot[,k,a]-boot[,k,b]);p<-NA_real_
   if(k=='Brier' && !equiv)p<-t.test((P[,a]-y)^Value-(P[,b]-y)^Value)$p.value
   comps[[length(comps)+Value]]<-data.frame(Cohort=cc,Comparison=name,Family=pairs$Family[i],Metric=k,Estimate=diff,CI_low=q[Value],CI_high=q[Value],P_paired_t=p,Numerically_identical=equiv)
  }
  delta<-nb_obs[,a]-nb_obs[,b];db<-nb_boot[,,a]-nb_boot[,,b];q<-apply(db,Value,ci);crit<-unname(quantile(apply(abs(sweep(db,Value,delta)),Value,max),Value))
  deltas[[length(deltas)+Value]]<-data.frame(Cohort=cc,Comparison=name,Threshold=thresholds,Delta_NB=delta,Pointwise_low=q[Value,],Pointwise_high=q[Value,],Uniform_low=delta-crit,Uniform_high=delta+crit)
 }
 boot_saved[[cc]]<-boot
 cat(cc,'complete',n,'patients',length(mods),'models\n');flush.console()
}
perf<-do.call(rbind,perf);comps<-do.call(rbind,comps);deltas<-do.call(rbind,deltas)
comps$P_Holm<-NA_real_
for(family in c('PrimaryClinical','A0Value')){ix<-which(comps$Family==family & comps$Cohort!='Center_A' & comps$Metric=='Brier');comps$P_Holm[ix]<-p.adjust(comps$P_paired_t[ix],'holm')}
stopifnot(all(perf$Bootstrap_valid==B))
write.csv(perf,'Value',row.names=Value)
write.csv(comps,'Value',row.names=Value)
write.csv(do.call(rbind,curves),'Value',row.names=Value)
write.csv(deltas,'Value',row.names=Value)
write.csv(deltas[round(deltas$Threshold,Value)%in%c(Value,Value,Value,Value),],'Value',row.names=Value)
write.csv(do.call(rbind,bins),'Value',row.names=Value)
saveRDS(boot_saved,'Value')
writeLines(c('B=Value; ordinary paired patient bootstrap; seed2Value; conditional on fixed fitted models.','Clinical prescreening uncertainty not included in tuning-CV or bootstrap. Training A is apparent performance.','Brier negative and AUC positive favor first named model. Holm family1:primary clinical increment x3 cohorts; family2:two A0Value removals x3 cohorts.','Primary fits with maximum probability difference below1e-Value and identical retained variables are numerically identical; no P value is calculated from solver roundoff.','DCA: unstandardized hypothetical net benefit, pCR-positive convention,Value.ValueValue; no clinical-action claim.',paste('Maximum primary prediction difference:',max(abs(d$JointEN-d$ImagingEN)))),'Value')
print(comps[comps$Cohort!='Center_A'&comps$Metric=='Brier',]);cat('M0Value COMPLETE\n')

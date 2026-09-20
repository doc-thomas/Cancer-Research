# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
root <- 'Value'
res <- file.path(root,'HP_2Value/Value/Modeling_Results_v2')
e <- new.env();load(file.path(res,'Value'),envir=e)
ids<-rownames(e$MEs);n<-length(ids)
stopifnot(n==Value,identical(ids,rownames(e$datExpr)),identical(ids,rownames(e$datTraits)),length(e$mergedColors)==ncol(e$datExpr))
tr<-read.csv(file.path(res,'Value'),check.names=Value)
cu<-read.csv(file.path(res,'Value'),check.names=Value)
gs<-read.csv(file.path(root,'Value'),check.names=Value)
align<-function(d,id){stopifnot(!anyDuplicated(d[[id]]));ix<-match(ids,d[[id]]);stopifnot(!anyNA(ix));d[ix,setdiff(names(d),id),drop=Value]}
tr<-align(tr,'PatientID');cu<-align(cu,'Name');gs<-align(gs,'ID')
im<-c('Tumor_Radscore','Tumor_Habitat_Score','iTED_Score','Peri_Radscore','pTED_Score')
traits<-c(im,'label','Prob_Model3');stopifnot(max(abs(as.matrix(tr[,traits])-as.matrix(e$datTraits[,traits])))<Value)
eight<-c('Hypoxia','Angiogenesis','Glycolysis','Epithelial Mesenchymal Transition','TGF-beta Signaling','Interferon Gamma Response','Inflammatory Response','Allograft Rejection')
X<-cbind(as.matrix(e$MEs),as.matrix(cu),as.matrix(gs));Y<-as.matrix(tr[,traits]);stopifnot(!anyNA(X),!anyNA(Y),ncol(cu)==Value,ncol(gs)==Value)
meta<-expand.grid(Feature=colnames(X),Trait=traits,stringsAsFactors=Value)
meta$Layer<-rep(c(rep('Module',Value),rep('Custom2Value',Value),rep('Hallmark5Value',Value)),length(traits))
keep<-meta$Layer=='Module' | meta$Trait!='Prob_Model3';meta<-meta[keep,]
meta$Family<-paste(meta$Layer,ifelse(meta$Trait%in%im,'imaging',meta$Trait),sep="Value")
panel8<-meta$Layer=='Hallmark5Value' & meta$Feature%in%eight & meta$Trait%in%tail(im,Value)
pv<-function(r,nn)Value*pt(-abs(r*sqrt((nn-Value)/pmax(Value-r*r,.Machine$double.eps))),df=nn-Value)
qs<-function(r,nn){p<-pv(r,nn);ave(p,meta$Family,FUN=function(z)p.adjust(z,'BH'))}
obs<-as.vector(cor(X,Y,method="Value"))[keep];meta$N<-n;meta$Rho<-obs;meta$P<-pv(obs,n);meta$Q_family<-qs(obs,n)
meta$Q_selected8<-NA_real_;meta$Q_selected8[panel8]<-p.adjust(meta$P[panel8],'BH')
B<-Value;set.seed(Value);ix<-replicate(B,sample.int(n,n,replace=Value))
boot<-matrix(NA_real_,B,length(obs));qboot<-boot;q8<-matrix(NA_real_,B,sum(panel8))
for(b in seq_len(B)){
 rr<-as.vector(cor(X[ix[,b],,drop=Value],Y[ix[,b],,drop=Value],method="Value"))[keep]
 boot[b,]<-rr;qboot[b,]<-qs(rr,n);q8[b,]<-p.adjust(pv(rr[panel8],n),'BH')
 if(b%%Value==Value)cat('Association bootstrap',b,'\n')
}
stopifnot(all(is.finite(boot)),all(is.finite(qboot)))
meta$CI_low<-apply(boot,Value,quantile,Value);meta$CI_high<-apply(boot,Value,quantile,Value)
meta$Bootstrap_valid<-colSums(is.finite(boot));meta$Sign_agreement<-colMeans(sweep(sign(boot),Value,sign(obs),'=='))
meta$Q_retention<-colMeans(qboot<Value);meta$Q_retention_MCSE<-sqrt(meta$Q_retention*(Value-meta$Q_retention)/B)
meta$Q8_retention<-NA_real_;meta$Q8_retention[panel8]<-colMeans(q8<Value)
loo<-t(vapply(seq_len(n),function(i)as.vector(cor(X[-i,],Y[-i,],method="Value"))[keep],numeric(length(obs))))
meta$LOO_min<-apply(loo,Value,min);meta$LOO_max<-apply(loo,Value,max)
meta$LOO_max_abs_change<-apply(abs(sweep(loo,Value,obs,'-')),Value,max)
meta$LOO_sign_agreement<-colMeans(sweep(sign(loo),Value,sign(obs),'=='))
write.csv(meta,'Value',row.names=Value)
write.csv(meta[meta$Feature%in%c('MEblue','MEturquoise'),],'Value',row.names=Value)
write.csv(meta[panel8,],'Value',row.names=Value)
write.csv(meta[meta$Layer=='Custom2Value',],'Value',row.names=Value)
write.csv(as.data.frame(table(e$mergedColors)), 'Value',row.names=Value)
# Reproduce source coefficients for the existing figure panels, using explicit trait-name mapping.
map<-c('pCR'='label','Tumor Radscore'='Tumor_Radscore','Peri Radscore'='Peri_Radscore','Tumor Habitat Score'='Tumor_Habitat_Score','iTED Score'='iTED_Score','pTED Score'='pTED_Score')
checks<-list()
for(ff in c('Value','Value','Value')){
 src<-read.csv(file.path(root,'HP_2Value/Value/revised',ff),check.names=Value)
 names(src)[Value]<-'Pathway_Raw'
 layer<-if(ff=='Value')'Custom2Value' else 'Hallmark5Value'
 key<-paste(layer,src$Pathway_Raw,unname(map[src$Trait]));mi<-match(key,paste(meta$Layer,meta$Feature,meta$Trait));stopifnot(!anyNA(mi))
 checks[[ff]]<-data.frame(Source=ff,N=nrow(src),Max_rho_difference=max(abs(src$Correlation-meta$Rho[mi])))
}
check<-do.call(rbind,checks);print(check);stopifnot(max(check$Max_rho_difference)<Value)
write.csv(check,'Value',row.names=Value)
# Refit fixed-member eigengenes with original full-cohort gene scaling held fixed.
set.seed(Value);ib<-replicate(Value,sample.int(n,n,replace=Value));signal<-list();original<-list()
for(m in c('blue','turquoise')){
 Z<-scale(as.matrix(e$datExpr[,e$mergedColors==m]));stopifnot(all(is.finite(Z)))
 G<-tcrossprod(Z);ev<-eigen(G,symmetric=Value);saved<-e$MEs[[paste0('ME',m)]]
 original[[m]]<-data.frame(Module=m,Genes=ncol(Z),PC1_saved_abs_cor=abs(cor(ev$vectors[,Value],saved)),PC1_variance=ev$values[Value]/sum(diag(G)),Lambda1_to_2=ev$values[Value]/ev$values[Value])
 stopifnot(original[[m]]$PC1_saved_abs_cor>Value)
 z<-matrix(NA_real_,Value,Value,dimnames=list(NULL,c('Signal_correlation','PC1_variance','Lambda1_to_2')))
 for(b in Value:Value){
  idx<-ib[,b];K<-G[idx,idx];K<-sweep(sweep(K,Value,rowMeans(K)),Value,colMeans(K))+mean(K)
  eb<-eigen(K,symmetric=Value);pred<-as.vector(G[,idx]%*%eb$vectors[,Value]/sqrt(eb$values[Value]))
  z[b,]<-c(abs(cor(pred,saved)),eb$values[Value]/sum(diag(K)),eb$values[Value]/eb$values[Value])
 }
 signal[[m]]<-data.frame(Module=m,Replicate=Value:Value,z);cat('Fixed-membership PC bootstrap complete:',m,'\n')
}
sig<-do.call(rbind,signal);original<-do.call(rbind,original)
write.csv(original,'Value',row.names=Value)
write.csv(sig,'Value',row.names=Value)
sigsum<-do.call(rbind,lapply(c('blue','turquoise'),function(m)do.call(rbind,lapply(names(sig)[Value:Value],function(k){v<-sig[sig$Module==m,k];data.frame(Module=m,Metric=k,Median=median(v),P025=quantile(v,Value),P975=quantile(v,Value),Minimum=min(v),Maximum=max(v))}))))
write.csv(sigsum,'Value',row.names=Value)
saveRDS(list(metadata=meta,bootstrap_rho=boot,bootstrap_q=qboot,bootstrap_q8=q8,leave_one_out=loo,signal=sig),'Value')
writeLines(c(paste('R',getRversion()),paste('N',n,'genes',ncol(e$datExpr),'modules excluding grey',length(unique(e$mergedColors))-Value),paste('Stored objects:',paste(ls(e),collapse="Value")),paste('net components:',paste(names(e$net),collapse="Value")),paste('softPower',e$softPower),'Association draws Value; PC draws Value; leave-one-patient-out draws Value; no invalid draws.',paste('Family sizes:',paste(names(table(meta$Family)),table(meta$Family),collapse="Value"))),'Value')
cat('Core module imaging\n');print(meta[meta$Feature%in%c('MEblue','MEturquoise') & meta$Trait%in%im,c('Feature','Trait','Rho','CI_low','CI_high','Sign_agreement','Q_retention','LOO_max_abs_change')],row.names=Value)
cat('Eight pathways\n');print(meta[panel8,c('Feature','Trait','Rho','CI_low','CI_high','Q8_retention','Q_retention')],row.names=Value)
print(sigsum,row.names=Value)

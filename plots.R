# Parameter-redacted template: every numeric literal and local path is replaced by Value.
# Not executable as supplied. Restore appropriate values before use.
options(stringsAsFactors=Value)
d<-read.csv('Value')
sel<-c('OriginalFusion','JointEN','ClinicalSelected','JointNoTED','JointNoPeri')
labels<-c('Original five-score fusion','New joint elastic net','Clinical (Ki-Value)','Without TED group','Without peritumoral group')
cols<-c('Value','Value','Value','Value','Value');lt<-c(Value,Value,Value,Value,Value)
png('Value',width=Value,height=Value,res=Value)
layout(matrix(c(Value,Value,Value,Value,Value,Value),nrow=Value,byrow=Value),heights=c(Value,Value))
par(mar=c(Value,Value,Value,Value),oma=rep(Value,Value),family="Value",cex=Value)
for(cc in c('Center_B','Center_C','Center_D')){
 z<-d[d$Cohort==cc,];plot(c(Value,Value),c(Value,Value),type="Value",xlab="Value",ylab="Value",main=gsub('_',' ',cc));abline(Value,Value,col="Value",lty=Value)
 for(j in seq_along(sel)){p<-z[[sel[j]]];ts<-c(Value,sort(unique(p),decreasing=Value),-Value);tpr<-vapply(ts,function(t)mean(p[z$label==Value]>=t),numeric(Value));fpr<-vapply(ts,function(t)mean(p[z$label==Value]>=t),numeric(Value));lines(fpr,tpr,col=cols[j],lty=lt[j],lwd=Value)}
}
par(mar=rep(Value,Value));plot.new();legend('center',legend=labels,col=cols,lty=lt,lwd=Value,ncol=Value,bty="Value",cex=Value);dev.off()
cal<-read.csv('Value')
png('Value',width=Value,height=Value,res=Value)
layout(matrix(c(Value,Value,Value,Value,Value,Value),nrow=Value,byrow=Value),heights=c(Value,Value))
par(mar=c(Value,Value,Value,Value),oma=rep(Value,Value),family="Value",cex=Value)
for(cc in c('Center_B','Center_C','Center_D')){
 plot(c(Value,Value),c(Value,Value),type="Value",xlab="Value",ylab="Value",main=gsub('_',' ',cc));abline(Value,Value,col="Value",lty=Value)
 for(j in Value:Value){z<-cal[cal$Cohort==cc&cal$Model==sel[j],];lines(z$Mean_predicted,z$Observed,type="Value",pch=Value+j,col=cols[j],lty=lt[j],lwd=Value)}
}
par(mar=rep(Value,Value));plot.new();legend('center',legend=labels[Value:Value],col=cols[Value:Value],lty=lt[Value:Value],pch=Value:Value,lwd=Value,ncol=Value,bty="Value",cex=Value);dev.off()
dc<-read.csv('Value')
png('Value',width=Value,height=Value,res=Value)
layout(matrix(c(Value,Value,Value,Value,Value,Value),nrow=Value,byrow=Value),heights=c(Value,Value))
par(mar=c(Value,Value,Value,Value),oma=rep(Value,Value),family="Value",cex=Value)
for(cc in c('Center_B','Center_C','Center_D')){
 plot(c(Value,Value),c(-Value,Value),type="Value",xlab="Value",ylab="Value",main=gsub('_',' ',cc));abline(h=Value,col="Value",lty=Value)
 for(j in seq_along(sel)){z<-dc[dc$Cohort==cc&dc$Model==sel[j],];lines(z$Threshold,z$NB,col=cols[j],lty=lt[j],lwd=Value)}
 lines(z$Threshold,z$NB_all,col="Value",lty=Value)
}
par(mar=rep(Value,Value));plot.new();legend('center',legend=c(labels,'All','None'),col=c(cols,'black','black'),lty=c(lt,Value,Value),lwd=Value,ncol=Value,bty="Value",cex=Value);dev.off()
cmp<-read.csv('Value');z<-cmp[cmp$Family=='A0Value'&cmp$Cohort!='Center_A'&cmp$Metric=='Brier',]
png('Value',width=Value,height=Value,res=Value)
par(mar=c(Value,Value,Value,Value),family="Value",cex=Value);yy<-rev(seq_len(nrow(z)))
plot(NA,xlim=range(c(z$CI_low,z$CI_high,Value)),ylim=c(Value,nrow(z)+Value),yaxt="Value",xlab="Value",ylab="Value");abline(v=Value,lty=Value,col="Value")
axis(Value,at=yy,labels=paste(sub('Center_','',z$Cohort),ifelse(grepl('NoTED',z$Comparison),'TED group removal','Peritumoral group removal'),sep="Value"),las=Value,tick=Value)
segments(z$CI_low,yy,z$CI_high,yy,col="Value",lwd=Value);points(z$Estimate,yy,pch=Value,col="Value");mtext('Positive values favor the reduced model; nominal Value% paired bootstrap intervals',side=Value,line=Value,cex=Value);dev.off()

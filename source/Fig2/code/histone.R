library(ggplot2)
files=list.files('Fig2/tables',pattern='bigwig_signal_long',full.names=TRUE)
stopifnot(length(files)==2)
for(f in files){
 d=read.delim(f)
 d$EmVar=factor(d$EmVar,levels=c('Silencing emVar','Non-emVar','Enhancing emVar'))
 d=subset(d,is.finite(signal)&!is.na(EmVar))
 mark=unique(d$assay)
 p=sapply(c(1,3),function(k) wilcox.test(d$signal[as.integer(d$EmVar)==k],d$signal[as.integer(d$EmVar)==2],exact=FALSE)$p.value)
 print(c(mark,p))
 expected=if(grepl('27ac',f)) c(1.50e-43,2.13e-44) else c(4.14e-3,4.34e-2)
 stopifnot(all(abs(p/expected-1) < .005))
 g=ggplot(d,aes(EmVar,log10(1 + signal),fill=EmVar))+geom_boxplot(outlier.size=.25)+
   scale_fill_manual(values=c('#63BFBE','#BBBBBB','#99519B'))+theme_classic()+
   labs(x=NULL,y=paste0('log10(1 + ',mark,' signal)'),title='Human glutamatergic neurons',
        subtitle=sprintf('Silencing vs non: %.2e     Enhancing vs non: %.2e',p[1],p[2]))+theme(legend.position='none')
 ggsave(paste0('Fig2/plots/',mark,'.pdf'),g,width=5,height=4)
}

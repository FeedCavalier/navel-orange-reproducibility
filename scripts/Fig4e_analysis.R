# Reanalysis of chromosome 7 SNP frequency tables. Base R 4.4.3.
# From the extracted directory run: Rscript --vanilla Fig4e_analysis.R
# a,f are as supplied (percent). Neither column is relabelled as a haplotype.
args=commandArgs(trailingOnly=TRUE)
filearg=grep("^--file=",commandArgs(FALSE),value=TRUE)
here=if(length(filearg)) dirname(normalizePath(sub("^--file=","",filearg[1]))) else getwd()
root=if(length(args)) args[1] else here
out=file.path(root,"tables");dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveT=function(d,name)write.table(d,file.path(out,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
map=read.delim(file.path(root,"Sample_map.tsv"),stringsAsFactors=FALSE)
map$Stratum=ifelse(map$Set=="Navel",map$Tree,map$Set)
lev=c("I","II","III","IV","Trovita","NSL","Comparator")
map=map[order(match(map$Stratum,lev)),]
stopifnot(nrow(map)==53,all(!duplicated(map$ID)),all(table(factor(map$Stratum,lev))==c(16,7,8,14,1,2,5)))
raw=do.call(rbind,lapply(seq_len(nrow(map)),function(i){
 x=read.delim(file.path(root,"data",map$File[i]),check.names=FALSE,quote="",comment.char="")
 names(x)[1]="chr"
 stopifnot(!anyDuplicated(x$start),all(x$chr=="chr7"),all(x$end==x$start+1),
           all(is.finite(x$a)),all(is.finite(x$f)),all(abs(x$a+x$f-100)<1e-6))
 data.frame(ID=map$ID[i],Stratum=map$Stratum[i],chr=x$chr,start=x$start,end=x$end,info=x$info,a=x$a,f=x$f)
}))
x=subset(raw,start>=23950000 & start<=24050000)
x$valid=with(x,a>=0 & a<=100 & f>=0 & f<=100)
saveT(x[!x$valid,],"Excluded")
d=x[x$valid,];bp=sort(unique(d$start)); t=d[d$ID=="TLWT",]
stopifnot(nrow(raw)==78656,nrow(d)==37599,length(bp)==713,nrow(t)==712)
# Candidate list is defined entirely in TLWT; all selected sites actually have a=0, f=100.
ep=t$start[(t$a==0&t$f==100)|(t$a==100&t$f==0)]
stopifnot(length(ep)==376,all(t$a[t$start%in%ep]==0))
d$lower=pmin(d$a,d$f)
# Auxiliary controls-based screens. These are sensitivity analyses, not ground truth.
z=d[d$Stratum=="Comparator"&d$lower>=30,]
balanced=as.numeric(names(which(table(z$start)>=4)))
strict=intersect(ep,balanced)
common=as.numeric(names(which(table(d$start)==53)))
ns=d[d$Stratum=="NSL"&d$lower==0,]; ns0=as.numeric(names(which(table(ns$start)==2)))
stopifnot(length(strict)==330,length(balanced)==569)
mask=data.frame(start=bp,TLWT_a=t$a[match(bp,t$start)],TLWT_f=t$f[match(bp,t$start)],
                 In_TLWT_ends=bp%in%ep,In_comparator_screen=bp%in%balanced,In_both=bp%in%strict,
                 In_NSL_ends=bp%in%ns0,Shared_53=bp%in%common)
saveT(mask,"Position_masks")
# All original interval rows including excluded values. Also include absent positions, explicitly flagged.
y=merge(expand.grid(ID=map$ID,start=bp,stringsAsFactors=FALSE),x,by=c("ID","start"),all.x=TRUE)
y$Stratum=map$Stratum[match(y$ID,map$ID)]
y$QC=ifelse(is.na(y$valid),"not_in_file",ifelse(y$valid,"valid","out_of_range"))
y$chr="chr7";y$lower=ifelse(y$valid,pmin(y$a,y$f),NA_real_)
y$TLWT_end=y$start%in%ep;y$Both=y$start%in%strict
y=y[order(match(y$ID,map$ID),y$start),]
saveT(y,"All_SNPs")
# 0 is kept as an exact count and is also included in the first histogram bin.
# Histograms use [lo,hi), except that 100 is included in the final bin.
getbin=function(v,w=5)tabulate(pmin(floor(v/w)+1L,100/w),nbins=100/w)
getpeak=function(v,w=5){
 b=getbin(v,w);lo=(which(b==max(b))-1)*w
 paste(paste0("[",lo,",",lo+w,ifelse(lo+w==100,"]",")")),collapse=" | ")
}
summ=function(z){
 v=z$a;m=z$lower
 data.frame(n=length(v),a_median=median(v),a_Q1=unname(quantile(v,.25)),a_Q3=unname(quantile(v,.75)),
 a_mean=mean(v),a_zero_n=sum(v==0),a_zero_pct=100*mean(v==0),a_100_n=sum(v==100),
 lower_med=median(m),f_med=median(z$f),
 a_peak5=getpeak(v),a_peak5_pct=100*max(getbin(v))/length(v),
 a_peak2.5=getpeak(v,2.5),a_peak10=getpeak(v,10))
}
sets=list(All=bp,TLWT_end=ep,Both=strict,Comparator_screen=balanced,NSL_end=ns0,
          TLWT_other=setdiff(t$start,ep),Shared_TLWT_end=intersect(common,ep))
tab=do.call(rbind,lapply(names(sets),function(k)do.call(rbind,lapply(map$ID,function(id){
 z=d[d$ID==id&d$start%in%sets[[k]],]
 cbind(map[map$ID==id,c("ID","Tree","Set","Stratum")],Subset=k,summ(z))
}))))
saveT(tab,"Sample_metrics")
ms=tab[tab$Subset=="All",c("ID","Tree","Set","Stratum")]
for(k in c("All","TLWT_end","Both")){
 v=tab[tab$Subset==k,c("n","a_median","a_Q1","a_Q3","a_zero_n","a_zero_pct","a_peak5","a_peak5_pct","lower_med")]
 names(v)=paste(k,names(v),sep="_"); ms=cbind(ms,v)
}
saveT(ms,"Sample_comparison")
write.csv(ms,file.path(root,"Fig4e_sample_summary.csv"),row.names=FALSE)
# Descriptive subsets were identified from the original M=min(a,f) summary, not as cell genotypes.
st=c(setNames(lapply(lev,function(g) map$ID[map$Stratum==g]),lev),
 list(Navel=map$ID[map$Set=="Navel"],Low9=ms$ID[ms$Set=="Navel"&ms$All_lower_med<=5],
      Intermediate36=ms$ID[ms$Set=="Navel"&ms$All_lower_med>5]))
for(k in names(sets)){
 a=tab[tab$Set=="Navel"&tab$Subset==k,]
 if(k=="All")gt=NULL
 for(g in names(st)){
  b=tab[tab$Subset==k&tab$ID%in%st[[g]],]
  gt=rbind(gt,data.frame(Subset=k,Stratum=g,n=nrow(b),Min_sites=min(b$n),Max_sites=max(b$n),
   a_med=median(b$a_median),a_min=min(b$a_median),a_max=max(b$a_median),a_zero_med=median(b$a_zero_pct),
   lower_med=median(b$lower_med),n_zero=sum(b$a_median==0),n_at_most_5=sum(b$a_median<=5)))
 }
}
saveT(gt,"Group_metrics")
h=do.call(rbind,lapply(names(sets)[1:3],function(k)do.call(rbind,lapply(map$ID,function(id){
 v=d$a[d$ID==id & d$start%in%sets[[k]]];b=getbin(v)
 data.frame(Subset=k,ID=id,lo=seq(0,95,5),hi=seq(5,100,5),count=b,pct=100*b/length(v),is_peak=b==max(b))
}))))
saveT(h,"Histogram_5pp")
print(gt[gt$Subset%in%names(sets)[1:3],],digits=5,row.names=FALSE)
print(tab[tab$Subset%in%names(sets)[1:3]&tab$ID%in%c("HQ","NHE","NWQC","TLWT","DHWH","SUMGOLD","Powell"),
          c("ID","Subset","n","a_median","a_zero_n","a_zero_pct","a_peak5","lower_med")],digits=5,row.names=FALSE)
cat("Non-endpoint positions in TLWT:",nrow(t)-length(ep),"\n")
cat("Candidate positions:",length(ep),"strict:",length(strict),"shared x candidate:",length(intersect(ep,common)),"\n")
cat("Candidates available:",sum(ms$TLWT_end_n)," / ",nrow(d),"\n")
cat("Modal bins for 36 on selected SNPs:\n")
print(table(ms$TLWT_end_a_peak5[ms$ID%in%st$Intermediate36]))
cat("Modal bins for 9 on selected SNPs:\n")
print(table(ms$TLWT_end_a_peak5[ms$ID%in%st$Low9]))

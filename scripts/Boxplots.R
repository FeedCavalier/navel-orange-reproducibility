p=read.delim("Pairs7947.tsv",check.names=FALSE)
t=read.delim("Tests.tsv")
p=subset(p,Class!="Seedling")
stopifnot(nrow(p)==4950)
g=c("I","II","III","IV")
cols=c("#33855D","#C3467B","#268DC1","#DA843A")
navy="#18354B"
teal="#287E87"
getK=function(x) p$KING[if(x=="N-N")p$Class %in% c("Within","Between") else p$Class==x | p$Pair==x]
panel=function(title,sub,keys,names,cl,lo=.28,hi=.51,br=list(),lines=FALSE){
 y=lapply(keys,getK);n=length(y)
 par(mar=c(4.1,4.1,4.1,1.1),mgp=c(2.6,.65,0),tcl=-.22,fg=navy,col.axis=navy,col.lab=navy)
 plot(1,type="n",xlim=c(.45,n+.55),ylim=c(lo,hi),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="KING kinship coefficient",cex.lab=.92)
 ticks=pretty(c(lo,hi),6);ticks=ticks[ticks>=lo & ticks<=.49]
 abline(h=ticks,col="#E3EBEF")
 axis(2,at=ticks,las=1,cex.axis=.84,lwd=0,lwd.ticks=1)
 mtext(title,3,line=2.15,adj=0,col=navy,font=2,cex=1.04)
 mtext(sub,3,line=.62,adj=0,col="#43627A",cex=.78)
 for(i in seq_len(n)){
  a=y[[i]]
  points(i+runif(length(a),-.24,.24),a,pch=16,cex=.4,col=adjustcolor(cl[i],if(length(a)>300).18 else .37))
  boxplot(a,at=i,boxwex=.49,add=T,axes=F,outline=F,col=adjustcolor(cl[i],.72),border=navy,medcol=navy,medlwd=1.8,whisklty=1)
  points(i,mean(a),pch=23,bg="white",col=navy,cex=.97)
  mtext(names[i],1,at=i,line=.52,cex=.79,font=2,col=navy)
  mtext(paste0("n = ",length(a)),1,at=i,line=1.88,cex=.72,col="#526C7B")
 }
 for(b in br){
  a=as.numeric(b[1]);z=as.numeric(b[2]);h=as.numeric(b[3])
  segments(a,h,z,h);segments(c(a,z),h,c(a,z),h-.003)
  text((a+z)/2,h+.006,b[4],cex=.82,font=2,col=navy)
 }
}
draw=function(){
 set.seed(7947);par(mfrow=c(2,2),oma=c(3.6,1,3.6,1),family="sans")
 panel("A   Navel lineage and other sweet oranges","N = navel lineage (47)     O = other sweet oranges (53)",c("N-N","N-O","O-O"),c("N x N","N x O","O x O"),c("#37588A",teal,"#869AA9"),hi=.536,br=list(c(1,2,.494,"P < 0.001"),c(1,3,.518,"P < 0.001")))
 panel("B   Kinship within the navel lineage","The pooled comparison gives each accession pair equal weight.",c("Within","Between"),c("Within subgroups","Between subgroups"),c("#37588A","#8597BA"),.37,.516,list(c(1,2,.496,"P = 0.5863")))
 panel("C   Within each subgroup and against other oranges","Solid colour = within subgroup     Teal = subgroup vs O",as.vector(rbind(paste(g,g,sep="-"),paste0(g,"-O"))),as.vector(rbind(g,paste0(g,"-O"))),as.vector(rbind(cols,rep(teal,4))),hi=.52,br=lapply(seq(1,7,2),function(i)c(i,i+1,.496,"***")))
 k=c("I-II","I-III","I-IV","II-III","II-IV","III-IV")
 panel("D   Six between-subgroup comparisons","Each box shows pairs drawn from two different subgroups.",k,k,rep("#6E82A7",6),.39,.49)
 mtext("Pairwise kinship across 100 sweet orange accessions",3,outer=T,line=1.25,adj=.02,font=2,cex=1.43,col=navy)
 mtext("7,947 SNPs   /   4,950 unique pairs   /   NSL1 and NSL2 excluded",3,outer=T,line=.03,adj=.02,cex=.9,col="#43627A")
 mtext("Points show pairs. Boxes show the interquartile range, with the median as a line and the mean as a white diamond. Whiskers extend to 1.5 IQR.",1,outer=T,line=1.05,adj=.02,cex=.8,col=navy)
 mtext("Two-sided accession-label permutations (19,999), Holm adjustment within test families. *** P < 0.001. The vertical scales differ among panels.",1,outer=T,line=2.3,adj=.02,cex=.8,col=navy)
}
stopifnot(t$Holm_in_family[1]==.5863,all(t$Holm_in_family[t$Family=="Within_external"]<.001))
pdf("KING7947_boxplots.pdf",width=13,height=9.7,useDingbats=FALSE);draw();dev.off()
png("KING7947_boxplots.png",width=3900,height=2910,res=300);draw();dev.off()

# Run after Fig4e_analysis.R. Uses only base R and its standard graphics packages.
args=commandArgs(trailingOnly=TRUE)
fa=grep("^--file=",commandArgs(FALSE),value=TRUE)
here=if(length(fa)) dirname(normalizePath(sub("^--file=","",fa[1]))) else getwd()
root=if(length(args)) args[1] else here
rr=function(s)read.delim(file.path(root,"tables",paste0(s,".tsv")),check.names=FALSE)
d=rr("All_SNPs"); d=d[d$QC=="valid",]
sm=rr("Sample_comparison"); histo=rr("Histogram_5pp")
ids=sm$ID;g=sm$Stratum
groups=unique(g)
labs=c("Group I","Group II","Group III","Group IV","T","NSL","Other")
ink="#132F43";sub="#4A6576";grid="#D6E2E8";allcol="#197E82";selcol="#A33461"
grcol=c("#26805C","#BA497A","#337FAD","#BB742B","#8B660D","#7151A3","#546E81")
setPage=function(w,h){
 par(mar=rep(0,4),oma=rep(0,4),lend="butt",family="sans",xaxs="i",yaxs="i",xpd=NA)
 plot.new();plot.window(xlim=c(0,w),ylim=c(h,0))
}
tx=function(x,y,lab,sz=10,b=FALSE,c=ink,adj=0,ang=0)text(x,y,lab,col=c,cex=sz/10,font=if(b)2 else 1,adj=c(adj,.5),srt=ang)
ln=function(x,y,x2,y2,c=grid,l=.75)segments(x,y,x2,y2,col=c,lwd=l)
main=function(){
 setPage(1070,654)
 tx(14,20,"e",20,TRUE)
 tx(39,20,"Allele fractions across the chromosome 7 candidate interval",17,TRUE)
 tx(39,43,"Bulk leaf DNA    /    23.95-24.05 Mb    /    53 accessions",11,FALSE,sub)
 points(770,20,pch=16,cex=.90,col=allcol);tx(779,20,"One SNP",10)
 ln(858,20,877,20,ink,2.5);tx(884,20,"Accession median",10)
 tx(766,43,"Points are spread horizontally for visibility.",10,FALSE,sub)
 ln(15,58,1054,58)
 x=69+seq_along(ids)*17.8+6.5*(match(g,groups)-1)
 for(j in seq_along(groups)){
  xx=x[g==groups[j]];lo=min(xx)-8.9;hi=max(xx)+8.9
  tx((lo+hi)/2,77,labs[j],10.4,TRUE,grcol[j],.5);ln(lo,89,hi,89,grcol[j],3)
  if(j%%2==0)for(y in c(129,374))rect(lo,y-3,hi,y+172,border=NA,col="#F3F7F9")
 }
 set.seed(35)
 for(p in 1:2){
  top=c(129,374)[p];base=top+169
  color=c(allcol,selcol)[p]
  tx(72,top-20,c("All valid SNPs","SNPs with a = 0% and f = 100% in Trovita")[p],12,TRUE,color)
  tx(1050,top-20,c("713 positions   /   683-713 per accession","376 positions   /   350-376 per accession")[p],10,FALSE,sub,1)
  tx(17,top+84.5,"Allele fraction a (%)",11,TRUE,ink,.5,90)
  for(k in seq(0,100,20)){yy=base-k*1.69;ln(71,yy,1050,yy,grid,.8);tx(61,yy,k,9.5,FALSE,sub,1)}
  for(i in seq_along(ids)){
    a=d$a[d$ID==ids[i] & (p==1 | d$TLWT_end)]
    points(x[i]+runif(length(a),-6.5,6.5),base-1.69*a,pch=16,cex=.37,col=adjustcolor(color,alpha.f=.29))
    ym=base-1.69*median(a)
    ln(x[i]-7,ym,x[i]+7,ym,"white",4)
    ln(x[i]-7,ym,x[i]+7,ym,ink,2.5)
    if(p==2)tx(x[i],base+9,ids[i],9.5,ids[i]%in%c("HQ","NHE","NWQC","DHWH","TLWT"),ink,1,65)
  }
 }
 ln(14,620,1054,620)
 tx(20,637,"T = Trovita (TLWT), used for site selection. NSL = nucellar seedlings. Other = five comparison sweet oranges.",10,FALSE,sub)
 tx(1050,637,"a and f are complementary read percentages.",10,FALSE,sub,1)
}
pdf(file.path(root,"Fig4e_SNP_distributions.pdf"),width=1070/72,height=654/72,pointsize=10,useDingbats=FALSE,version="1.4")
main();dev.off()
png(file.path(root,"Fig4e_SNP_distributions.png"),width=1070/72,height=654/72,units="in",res=350,pointsize=10,type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
main();dev.off()
# 3 pages, 18 panels per page. Fixed bin width. One y scale shared by each overlaid pair.
pdf(file.path(root,"Fig4e_SNP_histograms.pdf"),width=936/72,height=1025/72,pointsize=10,useDingbats=FALSE)
for(pg in 1:3){
 setPage(936,1025)
 tx(17,21,"SNP frequency distributions within individual accessions",17,TRUE)
 tx(910,21,sprintf("%d  /  3",pg),12,TRUE,sub,1)
 tx(17,44,"Chr7   23.95-24.05 Mb      /      x = reported allele fraction a (%)      /      y = SNPs in each bin (%)",10.5,FALSE,sub)
 rect(18,61,33,72,col="#97CACA",border=NA);tx(41,67,"All valid SNPs",10,TRUE,allcol)
 ln(166,67,185,67,selcol,2.3);tx(193,67,"Trovita endpoint subset",10,TRUE,selcol)
 tx(915,67,"n and medians are shown in that order. Vertical scales vary among accessions.",10,FALSE,sub,1)
 ln(17,83,915,83)
 for(q in 0:17){
  i=(pg-1)*18+q+1
  if(i>length(ids))next
  id=ids[i];x0=17+306*(q%%3);y0=100+145*(q%/%3);lo=x0+29;bw=12.55
  y=y0+110;hi=y0+34
  pick=function(s)histo$pct[histo$Subset==s&histo$ID==id]
  v1=pick("All");v2=pick("TLWT_end")
  top=min(c(20,25,30,40,50,60,80,100)[c(20,25,30,40,50,60,80,100)>=max(v1,v2)])
  label=if(g[i]=="Trovita")"Trovita" else if(g[i]=="Comparator")"Other" else if(g[i]=="NSL")"NSL" else paste("Group",g[i])
  tx(x0,y0,id,11.7,TRUE);tx(x0+280,y0,label,9.5,TRUE,grcol[match(g[i],groups)],1)
  tx(x0,y0+16,sprintf("n = %d / %d",sm$All_n[i],sm$TLWT_end_n[i]),9.2,FALSE,sub)
  tx(x0+280,y0+16,sprintf("Median   %.2f / %.2f%%",sm$All_a_median[i],sm$TLWT_end_a_median[i]),9.2,FALSE,sub,1)
  for(h in c(0,0.5,1)){
   a=y-h*(y-hi);ln(lo,a,lo+20*bw,a,grid,.75);tx(lo-5,a,format(h*top,trim=TRUE),8.5,FALSE,sub,1)
  }
  for(k in seq(0,100,25))tx(lo+bw*k/5,y+11,k,8.5,FALSE,sub,.5)
  x1=lo+(0:19)*bw;x2=x1+bw
  a1=y-v1/top*(y-hi);a2=y-v2/top*(y-hi)
  rect(x1+.3,y,x2-.3,a1,col="#97CACA",border=NA)
  lines(as.vector(rbind(x1,x2)),rep(a2,each=2),col=selcol,lwd=1.65,ljoin="mitre")
 }
 if(pg==3){
  tx(632,850,"Trovita was used for site selection.",11,TRUE)
  tx(632,871,"All 376 selected values are zero in Trovita",10,FALSE,sub)
  tx(632,886,"by definition. This does not independently",10,FALSE,sub)
  tx(632,901,"establish the genotype of the plant.",10,FALSE,sub)
 }
 ln(17,968,915,968)
 tx(17,986,"Intervals span 5 percentage points. Each includes its lower boundary and excludes its upper boundary, except that the last bin includes 100%.",10,FALSE,sub)
 tx(17,1005,"The denominator is the valid SNP count in each accession and set. The first bin includes exact zeros and positive values below 5%.",10,FALSE,sub)
}
dev.off()

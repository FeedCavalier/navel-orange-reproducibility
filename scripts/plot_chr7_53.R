# Chr7 allele frequencies | one page, 53 accessions
# Base R. Run Rscript plot_chr7_53.R or open in RStudio and click Source.
# Optional: Rscript plot_chr7_53.R "D:/my_files" "D:/my_output"
# Input can be one directory or the original three batch folders.
# Expected groups and order follow the supplied navel tree, top to bottom.
# SO1 (WSO) is absent from the three input batches. No substitute was used.

groups <- list(
  "Group IV" = c("BLQC","Suzuki","Yoshida","FQC","HQTUN","BONA","DSD",
                 "GNZS","CART","SMSELY","WILLNHE","WLQC","FJ72-1","FW95-1"),
  "Group III" = c("Morita","ZSNHE","SPRING","TOMSON","LateNavel","XTQC","SHELD","T1"),
  "Group II" = c("Chesterle","QIUJ","Powell","NSTC","REDGRD","FROST","PALM"),
  "Group I" = c("NHE","NW","LQ","GILET","OLDBUD","CRAM","DREAM","LENG","HUAH",
                "SUMGOLD","TLWT","HQ","FB","QJ","HRQC","BFE","NWQC"),
  "Other accessions" = c("BP447","Campbell","DELTA","DHWH","DZ51","NSL1","NSL2")
)
# Identical axis limits and marker sizes throughout. Center each short row.
rows_per_group <- list(c(4,4,3,3),c(4,4),c(4,3),c(4,4,3,3,3),c(4,3))
band <- c("#FBE8D6","#D4ECF5","#F3D6E1","#DDF0E2","#E9EDF1")
edge <- c("#D78A3C","#288ABC","#BB4E7D","#3C9066","#778B9B")
col_f <- "#99CC00"  # draw first
col_a <- "#EEBEBE"  # draw second
keep_out_of_range <- TRUE # FALSE excludes both values for an out-of-range pair
point_cex <- 0.59
dpi <- 600
write_tiff <- TRUE
ids <- unlist(groups, use.names = FALSE)
stopifnot(length(ids)==53L, !anyDuplicated(ids),
          all(lengths(groups)==vapply(rows_per_group,sum,numeric(1))),
          max(unlist(rows_per_group))<=4)

script_folder <- function() {
  src <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
  if (!is.null(src) && file.exists(src)) return(dirname(normalizePath(src)))
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=","",arg[1]))))
  getwd()
}
args <- commandArgs(trailingOnly=TRUE)
base <- script_folder()
indir <- if (length(args)) args[1] else base
outdir <- if (length(args)>1L) args[2] else file.path(base,"figures")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
stopifnot(dir.exists(outdir))
stem <- file.path(outdir, if (keep_out_of_range) "Chr7_53_grouped" else "Chr7_53_filtered")
# Search only these folders, with or without the original (1) suffix.
dirs <- c(file.path(indir,"data"),indir,
          file.path(indir,c("chr7_20","chr7_batch2","chr7_batch3")))
locate <- function(id) {
  suffix <- if (id %in% c("NSL1","NSL2","XTQC","Yoshida"))
    c(".chr7.24M(1).txt",".chr7.24M.txt") else c(".chr7.24M.txt",".chr7.24M(1).txt")
  paths <- unlist(lapply(dirs,function(z) file.path(z,paste0(id,suffix))))
  ok <- paths[file.exists(paths)]
  if (!length(ok)) stop("Missing Chr7 input for ",id)
  if (length(ok)>1L) message("Multiple files for ",id,". Using ",ok[1])
  ok[1]
}
files <- setNames(vapply(ids,locate,character(1)),ids)
read_one <- function(id) {
  x <- read.delim(files[[id]],header=TRUE,check.names=FALSE,stringsAsFactors=FALSE,
                  quote="",comment.char="")
  names(x)[1] <- "chr"
  need <- c("chr","start","end","info","a","f")
  if (!all(need %in% names(x)) || !nrow(x)) stop("Bad input for ",id)
  if (!all(tolower(x$chr) %in% c("chr7","7"))) stop("Unexpected chromosome: ",id)
  for (j in c("start","end","a","f")) {
    x[[j]] <- as.numeric(x[[j]])
    if (any(!is.finite(x[[j]]))) stop("Invalid numeric value in ",id," / ",j)
  }
  if (anyDuplicated(x$start)) stop("Duplicate positions in ",id)
  if (any(abs(x$a+x$f-100)>1e-6)) warning("a+f differs from 100 in ",id)
  x$sample <- id
  x$outside <- x$a<0 | x$f<0 | x$a>100 | x$f>100
  x[order(x$start),c("sample",need,"outside")]
}
raw <- setNames(lapply(ids,read_one),ids)
all_data <- do.call(rbind,unname(raw))
flagged <- all_data[all_data$outside,]
dat <- lapply(raw,function(x) if(keep_out_of_range) x else x[!x$outside,])
if (any(vapply(dat,nrow,integer(1))==0)) stop("An accession has no usable rows.")
message(nrow(flagged)," out-of-range pairs, ",if(keep_out_of_range) "retained." else "excluded.")
tsv <- function(x,suffix) write.table(x,paste0(stem,suffix),sep="\t",row.names=FALSE,quote=FALSE)
tsv(flagged,"_flagged.tsv")

# Layout in typographic points, measured from the upper left of a single canvas.
W <- 864
margin <- 23
row_h <- 107
band_h <- 19
head_h <- 50
block_h <- band_h+4+lengths(rows_per_group)*row_h+5
H <- head_h+sum(block_h)+24
cell <- (W-2*margin)/4
meta <- list()
for (g in seq_along(groups)) {
  k <- 0
  for (rr in seq_along(rows_per_group[[g]])) {
    n <- rows_per_group[[g]][rr]
    for (cc in seq_len(n)) {
      k <- k+1
      id <- groups[[g]][k]
      meta[[length(meta)+1]] <- data.frame(
        group=names(groups)[g],group_row=rr,column_in_row=cc,
        sample=id,label=if(id=="TLWT") "Trovita (TLWT)" else id,
        file=basename(files[[id]]),input_sites=nrow(raw[[id]]),plotted_sites=nrow(dat[[id]]),
        flagged_sites=sum(raw[[id]]$outside),first_bp=min(raw[[id]]$start),
        last_bp=max(raw[[id]]$start),stringsAsFactors=FALSE)
    }
  }
}
meta <- do.call(rbind,meta)
stopifnot(identical(meta$sample,ids))
tsv(meta,"_order_counts.tsv")
xlim <- c(23.89040576,24.20941824)
ylim <- c(-7.761904761905,107.761904761905)
if (any(all_data$start/1e6 < xlim[1] | all_data$start/1e6 > xlim[2]))
  stop("Coordinates outside the common Chr7 window.")
if (any(c(all_data$a,all_data$f)<ylim[1] | c(all_data$a,all_data$f)>ylim[2]))
  stop("Frequencies outside the shared display limits. Inspect the flagged table.")
ink <- "#182D3F"
axis_col <- "#252525"
draw_page <- function() {
  par(mar=rep(0,4),oma=rep(0,4),xaxs="i",yaxs="i",family="sans",
      bg="white",lend="butt",xpd=NA)
  plot.new()
  plot.window(xlim=c(0,W),ylim=c(H,0))
  label <- function(x,y,t,sz=8,bold=FALSE,align=0.5,colour=ink,rot=0)
    text(x,y,t,adj=c(align,0.5),cex=sz/9,font=if(bold) 2 else 1,
         col=colour,srt=rot)
  label(margin,16,"Chromosome 7 allele frequencies",15,TRUE,0)
  label(margin,35,"53 accessions    /    23.90-24.20 Mb",9,FALSE,0,"#485F70")
  points(c(W-margin-69,W-margin-26),rep(24,2),col=c(col_f,col_a),pch=16,cex=1.54)
  label(W-margin-58,24,"f",10,TRUE,0)
  label(W-margin-15,24,"a",10,TRUE,0)
  label(8,H/2,"Allele frequency (%)",10.5,TRUE,rot=90)
  label(W/2,H-14,"Chromosome 7 position (Mb)",10.5,TRUE)
  top <- head_h
  i <- 0
  for(g in seq_along(groups)) {
    rect(margin,top,W-margin,top+band_h,col=band[g],border=NA)
    rect(margin,top,margin+4,top+band_h,col=edge[g],border=NA)
    label(margin+11,top+band_h/2,names(groups)[g],10.5,TRUE,0)
    label(W-margin-9,top+band_h/2,paste0("n = ",length(groups[[g]])),9,TRUE,1)
    for(rr in seq_along(rows_per_group[[g]])) {
      nc <- rows_per_group[[g]][rr]
      for(cc in seq_len(nc)) {
        i <- i+1
        z <- dat[[ids[i]]]
        L <- margin+((4-nc)/2+cc-1)*cell
        T <- top+band_h+4+(rr-1)*row_h
        x0 <- L+18; x1 <- L+cell-6
        y0 <- T+14; y1 <- T+91
        X <- function(mb) x0+(mb-xlim[1])/diff(xlim)*(x1-x0)
        Y <- function(pct) y1-(pct-ylim[1])/diff(ylim)*(y1-y0)
        label((x0+x1)/2,T+6.4,meta$label[i],8.5,TRUE,colour="#161616")
        xp <- X(z$start/1e6)
        points(xp,Y(z$f),pch=16,col=col_f,cex=point_cex)
        points(xp,Y(z$a),pch=16,col=col_a,cex=point_cex)
        rect(x0,y0,x1,y1,border=axis_col,lwd=0.68)
        yt <- c(0,50,100)
        segments(x0-2,Y(yt),x0,Y(yt),col=axis_col,lwd=0.6)
        label(x0-3.2,Y(yt),yt,6.5,FALSE,1,axis_col)
        xt <- seq(23.90,24.20,by=0.05)
        segments(X(xt),y1,X(xt),y1+2,col=axis_col,lwd=0.6)
        major <- xt[c(1,3,5,7)]
        label(X(major),y1+7.4,sprintf("%.2f",major),6.5,FALSE,0.5,axis_col)
      }
    }
    top <- top+block_h[g]
  }
  stopifnot(i==length(ids))
}
export <- function(type) {
  file <- paste0(stem,".",type)
  if (type=="pdf") {
    pdf(file,width=W/72,height=H/72,pointsize=9,bg="white",
        family="Helvetica",useDingbats=FALSE,onefile=TRUE)
  } else {
    dev <- if (type=="png") grDevices::png else grDevices::tiff
    opt <- list(filename=file,width=W/72,height=H/72,units="in",res=dpi,
                pointsize=9,bg="white")
    if (capabilities("cairo")) opt$type <- "cairo"
    if (type=="tiff") opt$compression <- "lzw"
    do.call(dev,opt)
  }
  on.exit(dev.off())
  draw_page()
  message("Saved ",file)
}
export("pdf")
export("png")
if (write_tiff) export("tiff")
print(aggregate(cbind(input_sites,plotted_sites,flagged_sites)~group,meta,sum))

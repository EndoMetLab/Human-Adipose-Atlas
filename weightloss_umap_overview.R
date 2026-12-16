base <- "."
out <- file.path(base,"figures","weightloss_umap_overview")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
pal <- c(Adipocyte="#E69F39", "Stromal/ASC"="#159985", "Myeloid/DC"="#4775A6",
         Endothelial="#68AFD4", "Lymphatic endothelial"="#B39932", "Pericyte/SMC"="#986F54",
         Lymphoid="#8263A0", Mast="#C15370")
tab <- function(f) read.delim(file.path(base,"SCP2849",f), skip=2, header=FALSE)
a <- tab("ATLAS_clustering.tsv")
m <- tab("ATLAS_metadata.tsv")
stopifnot(!anyDuplicated(a[[1]]),!anyDuplicated(m[[1]]),setequal(a[[1]],m[[1]]))
m <- m[match(a[[1]],m[[1]]),]
stopifnot(all(table(m[[3]],m[[13]])>0),length(unique(m[[3]]))==14)
map <- c("Adipocytes"="Adipocyte","ASPCs"="Stromal/ASC","Myeloid immune cells"="Myeloid/DC",
         "ECs"="Endothelial","Lymphatic ECs"="Lymphatic endothelial","Pericytes"="Pericyte/SMC",
         "SMCs"="Pericyte/SMC","Lymphoid immune cells"="Lymphoid","Mast cells"="Mast")
a <- data.frame(x=a[[2]],y=a[[3]],type=unname(map[a[[4]]]))
b <- read.delim(file.path(out,"SCP3116_paired_coordinates.tsv.gz"))
map2 <- c(Adipocytes="Adipocyte",APC="Stromal/ASC",Myeloid="Myeloid/DC",Endothelial="Endothelial",
          Lymphatic="Lymphatic endothelial",Mural="Pericyte/SMC",Lymphoid="Lymphoid",Mast="Mast")
b$type <- unname(map2[b$type])
stopifnot(nrow(a)==130672,nrow(b)==69966,!anyNA(a),!anyNA(b))
out <- file.path(out,"corner_axes")
dir.create(out,showWarnings=FALSE)
set.seed(2849)
ds <- list(SCP2849=a[sample(nrow(a)),], SCP3116=b[sample(nrow(b)),])
panel <- function(n) {
  d <- ds[[n]]
  par(mar=c(2.8,3,2,0.6),mgp=c(1.55,.4,0),tcl=-.2)
  plot(d$x,d$y,type="n",asp=1,xlab="UMAP 1",ylab="UMAP 2",axes=FALSE,cex.lab=.88)
  points(d$x,d$y,pch=16,cex=.19,col=pal[d$type])
  lim <- par("usr")
  box(bty="l",col="#454545",lwd=.8)
  axis(1,lwd=0,lwd.ticks=.7,cex.axis=.7)
  axis(2,lwd=0,lwd.ticks=.7,cex.axis=.7,las=1)
  title(n,line=.45,cex.main=1)
}
draw <- function(ns) {
  layout(matrix(seq_len(length(ns)+1),nrow=1),widths=c(rep(1,length(ns)),.50))
  for(n in ns) panel(n)
  par(mar=rep(0,4));plot.new()
  legend("left",names(pal),col=pal,pch=16,bty="n",cex=.81,pt.cex=1.2,title="Cell type",y.intersp=1.28)
}
for(ns in list(names(ds),names(ds)[1],names(ds)[2])) {
  stem <- file.path(out,paste0(paste(ns,collapse="_"),"_UMAP"))
  w <- 3.65*length(ns)+1.85
  for(ext in c("png","svg")) {
    if(ext=="png") png(paste0(stem,".png"),width=w,height=3.7,units="in",res=360,type="cairo")
    else svg(paste0(stem,".svg"),width=w,height=3.7)
    draw(ns);dev.off()
  }
}

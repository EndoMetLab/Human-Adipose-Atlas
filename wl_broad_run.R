args <- commandArgs(TRUE)
co <- args[1];tm <- args[2]
.libPaths(c("./work/server/r_libs/stage1_stage2_v1",.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(CellChat);library(Seurat);library(data.table)})
future::plan("sequential")
set.seed(9101)
m <- read.csv(paste0(co,"_meta.csv"))
if(co=="SCP2849"){
 obj <- readRDS("./work/server/data/SCP2849/ATLAS_seurat.rds")
 a <- LayerData(obj[["RNA"]],layer="counts")[,m$cell,drop=FALSE]
 rm(obj);gc()
}else{
 a <- as(readMM(gzfile("SCP3116_counts.mtx.gz")),"CsparseMatrix")
 dimnames(a) <- list(readLines("SCP3116_genes.txt"),m$cell)
}
m <- m[m$time==tm,];a <- a[,m$cell,drop=FALSE]
stopifnot(!anyDuplicated(rownames(a)),all(colSums(a)>0),min(table(m$group))>=20)
b <- a %*% Diagonal(x=1e4/colSums(a));b@x <- log1p(b@x);dimnames(b)<-dimnames(a)
md <- data.frame(group=factor(m$group),samples=factor(m$donor),row.names=m$cell)
cc<-createCellChat(b,meta=md,group.by="group");cc@DB<-CellChatDB.human
cc<-subsetData(cc);cc<-identifyOverExpressedGenes(cc,do.fast=FALSE)
cc<-identifyOverExpressedInteractions(cc)
cc<-computeCommunProb(cc,type="truncatedMean",trim=.1,raw.use=TRUE,population.size=FALSE,nboot=100,seed.use=9101)
cc<-filterCommunication(cc,min.cells=20)
cc<-aggregateNet(cc)
stem<-paste(co,tm,sep="_")
write.csv(as.data.frame(as.table(cc@net$weight)),paste0(stem,"_weights.csv"),row.names=FALSE)
write.csv(as.data.frame(as.table(cc@net$count)),paste0(stem,"_counts.csv"),row.names=FALSE)
fwrite(subsetCommunication(cc),paste0(stem,"_lr.csv.gz"),compress="gzip")
writeLines(capture.output(sessionInfo()),paste0(stem,"_session.txt"))
writeLines("OK",paste0(stem,".done"))

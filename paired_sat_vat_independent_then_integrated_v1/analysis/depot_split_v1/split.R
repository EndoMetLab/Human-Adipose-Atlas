suppressPackageStartupMessages({library(Matrix);library(Seurat);library(data.table);library(irlba)})
setDTthreads(2)
de=fread("../fig3_depot_v1/summary/Adipocyte_genes.csv.gz")
remove=de[FDR_1<0.05 & FDR_2<0.05 & logFC_1*logFC_2>0,gene]
stopifnot(length(remove)==874)
panels=list(neural=c("NRCAM","TBX15"),support=c("GRIA4","ABLIM3"),met=c("SAA1","SCD"),ox=c("ATP1B3","CIDEA"),damage=c("DDB2","CDKN1A"),stress=c("OSMR","MT2A"),btn=c("BTNL9","SLC27A2"),mature=c("ADIPOQ","PLIN1","FABP4"))
markers=unlist(panels,use.names=FALSE)
one=function(tag){
 genes=readLines(paste0(substr(tag,1,2),".genes"))
 m=fread(paste0(tag,".csv"))
 r=function(k){f=paste0(tag,".",k);readBin(f,integer(),n=file.size(f)/4)}
 x=new("dgCMatrix",i=r("i"),p=r("p"),x=as.numeric(r("x")),Dim=c(length(genes),nrow(m)),Dimnames=list(genes,paste0("n",1:nrow(m))))
 stopifnot(all(markers%in%genes),all(x@x>0))
 m[,umi:=colSums(x)]
 m[,nf:=diff(x@p)]
 m[,mt:=colSums(x[grep("^MT-",genes),])/umi]
 y=as.matrix(x[markers,])
 for(g in markers) m[[g]]=log1p(10000*y[g,]/m$umi)
 for(k in names(panels)) m[[k]]=rowMeans(m[,panels[[k]],with=FALSE])
 print(c(tag,median(m$neural),sum(m$neural>0),mean(m$mt)))
 hv=FindVariableFeatures(x,selection.method="vst",verbose=FALSE)
 ranked=rownames(hv)[order(hv[["vst.variance.standardized"]],decreasing=TRUE,na.last=NA)]
 ranked=ranked[!grepl("^MT-|^RP[LS][0-9]|^ENSG",ranked)]
 adjust=Sys.getenv("ADJUST")=="1"
 if(adjust) m=fread(paste0(tag,"_clusters.csv.gz"))
 for(mode in (if(adjust) "adj" else c("base","filtered"))){
  set.seed(419)
  features=head(setdiff(ranked,if(mode=="base")markers else c(remove,markers)),2000)
  stopifnot(length(features)==2000)
  writeLines(features,paste0(tag,mode,".txt"))
  a=x[features,,drop=FALSE]
  a@x=log1p(a@x*rep(1e4/m$umi,diff(a@p)))
  mat=scale(as.matrix(t(a)))
  mat[mat>10]=10
  if(adjust){
   design=model.matrix(~factor(donor_id)+log(umi)+log(nf)+mt,m)
   q=qr(design)
   for(j in seq(1,ncol(mat),50)){
    ii=j:min(j+49,ncol(mat))
    mat[,ii]=qr.resid(q,mat[,ii])
   }
  }
  pc=prcomp_irlba(mat,n=30,center=FALSE,scale.=FALSE)$x
  rm(a,mat);gc()
  rownames(pc)=colnames(x)
  graph=FindNeighbors(pc,k.param=20,n.trees=if(adjust) 20 else 50,verbose=FALSE)$snn
  for(res in c(2,4,8)){
   cl=FindClusters(graph,resolution=res/10,random.seed=419,verbose=FALSE)[[1]]
   m[[paste0(mode,res)]]=as.character(cl)
   print(c(tag,mode,res,table(cl)))
  }
  rm(graph);gc()
 }
 fwrite(m,paste0(tag,if(adjust) "_adjusted.csv.gz" else "_clusters.csv.gz"))
}
for(tag in commandArgs(TRUE)){one(tag);gc()}
capture.output(sessionInfo(),file="session.txt")

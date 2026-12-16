root <- "./work/server"
out <- "./work/mapping/scp3116_full_lineage_mapping_v1"
.libPaths(c(file.path(root,"r_libs/stage1_stage2_v1"),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table)})
setDTthreads(4);set.seed(10200)
read_matrix <- function(p) {con <- gzfile(p,"rt");on.exit(close(con));as(readMM(con),"CsparseMatrix")}
cohorts <- c("CAP","GSE176171")
ref_dirs <- c(Adipocyte="./work/mapping/scRNAseq_neural_mapping_sensitivity_v1/scratch",
              Myeloid_DC=file.path(out,"reference/scratch"))
for (lin in names(ref_dirs)) {
 qdir <- file.path(out,"query")
 meta <- fread(file.path(qdir,paste0(lin,"_query_metadata.csv")))
 genes_query <- readLines(file.path(qdir,paste0(lin,"_query_features.txt")))
 counts <- read_matrix(file.path(qdir,paste0(lin,"_query_counts.mtx.gz")))
 stopifnot(all(dim(counts)==c(length(genes_query),nrow(meta))),!anyDuplicated(meta$cell_id),
           !anyDuplicated(genes_query),all(counts@x>0 & counts@x==round(counts@x)),
           all(meta$condition %chin% c("Obese","Weightloss")))
 dimnames(counts)<-list(genes_query,meta$cell_id)
 dict <- fread(if(lin=="Adipocyte") "./work/mapping/scRNAseq_neural_mapping_sensitivity_v1/stage100_state_dictionary_v1.csv" else file.path(out,"reference/stage100_state_dictionary_v1.csv"))
 states <- dict[lineage==lin & core_transfer_class==TRUE,state_id]
 stopifnot(length(states)==if(lin=="Adipocyte") 5L else 7L)
 map_one <- function(cohort) {
  fold <- paste(cohort,lin,sep="__")
  d <- file.path(ref_dirs[[lin]],fold)
  ref_meta <- fread(file.path(d,"metadata.csv"),colClasses=list(character="donor_id"))
  genes <- readLines(file.path(d,"genes.txt"))
  con <- file(file.path(d,"counts.mtx"),"rt")
  ref_counts <- as(readMM(con),"CsparseMatrix");close(con)
  stopifnot(all(dim(ref_counts)==c(length(genes),nrow(ref_meta))),!anyDuplicated(genes),!anyDuplicated(ref_meta$cell_key))
  if(lin=="Myeloid_DC") {
   expected <- readLines(file.path(out,"original_audit",paste0("stage100_",fold,"_features.txt")))
   stopifnot(identical(genes,expected))
   restored <- fread(file.path(out,"reference",paste0("stage100_",fold,"_split.csv")),colClasses=list(character="donor_id"))
   orig <- fread(file.path(out,"original_audit",paste0("stage100_",fold,"_split.csv")),colClasses=list(character="donor_id"))
   setorder(restored,role,dataset,donor_id,state_id);setorder(orig,role,dataset,donor_id,state_id)
   stopifnot(isTRUE(all.equal(restored,orig,check.attributes=FALSE)))
  }
  dimnames(ref_counts)<-list(genes,ref_meta$cell_key)
  idx <- match(gsub("_","-",genes,fixed=TRUE),genes_query)
  keep <- !is.na(idx);stopifnot(sum(keep)>=750,!anyDuplicated(idx[keep]))
  genes <- genes[keep]
  query <- counts[idx[keep],,drop=FALSE];rownames(query)<-genes
  fit <- ref_meta[role=="fit"]
  ref <- CreateSeuratObject(ref_counts[genes,fit$cell_key,drop=FALSE]);ref$state_id<-fit$state_id
  stopifnot(setequal(ref$state_id,states))
  q <- CreateSeuratObject(query[,colSums(query)>0,drop=FALSE])
  ref<-NormalizeData(ref,verbose=FALSE);q<-NormalizeData(q,verbose=FALSE)
  features<-intersect(rownames(ref),rownames(q))
  features<-features[Matrix::rowSums(LayerData(ref[["RNA"]],layer="counts")[features,,drop=FALSE]>0)>0]
  ref<-ScaleData(ref,features=features,verbose=FALSE)
  ref<-RunPCA(ref,features=features,npcs=25,seed.use=10200,verbose=FALSE)
  anchors<-FindTransferAnchors(reference=ref,query=q,reference.reduction="pca",reduction="pcaproject",
       features=features,dims=1:20,k.filter=NA,verbose=FALSE)
  pred<-TransferData(anchorset=anchors,refdata=ref$state_id,dims=1:20,
       k.weight=min(50L,nrow(anchors@anchors)),verbose=FALSE)
  stopifnot(setequal(rownames(pred),colnames(q)),nrow(pred)==nrow(meta))
  fwrite(data.table(gene=features),file.path(out,paste0(fold,"_features.csv")))
  cat(fold,"fit",ncol(ref),"query",ncol(q),"features",length(features),"\n")
  scores<-data.table(cell_id=rownames(pred),state=pred$predicted.id,score=pred$prediction.score.max)
  merge(meta[,.(cell_id,donor_id,condition)],scores,by="cell_id",all.x=TRUE)[,reference_cohort:=cohort]
 }
 pred<-rbindlist(lapply(cohorts,map_one))
 wide<-dcast(pred,cell_id+donor_id+condition~reference_cohort,value.var=c("state","score"))
 wide[,agree:=!is.na(state_CAP)&!is.na(state_GSE176171)&state_CAP==state_GSE176171]
 wide[,min_score:=pmin(score_CAP,score_GSE176171)]
 wide[,call060:=fifelse(agree & min_score>=.6,state_CAP,"Unassigned")]
 wide[,call080:=fifelse(agree & min_score>=.8,state_CAP,"Unassigned")]
 stopifnot(nrow(wide)==nrow(meta),!anyNA(wide$call060),all(wide[call080!="Unassigned",call080==call060]))
 fwrite(wide,file.path(out,paste0(lin,"_dual_reference_calls.csv.gz")))
 cat("Completed",lin,"\n")
}
writeLines(capture.output(sessionInfo()),file.path(out,"mapping_sessionInfo.txt"))
writeLines("ALL_LINEAGES_MAPPED",file.path(out,"MAPPING_COMPLETE.txt"))

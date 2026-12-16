options(warn=1)
ROOT <- "./work/server"
.libPaths(c(file.path(ROOT,"r_libs/stage1_stage2_v1"),.libPaths()))
library(data.table)
library(SeuratObject)
library(Matrix)
library(edgeR)
library(org.Hs.eg.db)
setDTthreads(3)
CAP_RAW_DIR <- file.path(ROOT,"objects/count_extraction_v1/CAP_Jalkanen_2026_2725")
prefix <- file.path(ROOT,"data/GSE176171/GSE176171_Hs10X.counts")
# Load only the original count readers, never the historical analysis.
src <- parse(file.path(ROOT,"scripts/server_stage97_postintegration_state_marker_validation_v1.R"))
for(e in src) if(is.call(e) && identical(e[[1]],as.name("<-")) &&
 as.character(e[[2]])[1] %in% c("load_cap_raw_counts","aggregate_duplicate_symbols","make_group_matrix")) eval(e)
m <- rbindlist(lapply(Sys.glob(file.path(ROOT,"manifests/stage88_*_final_integration_manifest_v1.csv.gz")),fread))
m[,donor_id:=as.character(donor_id)]
stopifnot(!anyDuplicated(m$cell_key),uniqueN(m$lineage)==3)
map <- fread(file.path(ROOT,"results/stage89_final_lineage_harmony_integration_v1/stage90_unified_state_mapping_v1.csv"))
m <- merge(m,map,by=c("dataset","lineage","independent_state"),all.x=TRUE)
stopifnot(!anyNA(m$unified_state), !anyDuplicated(m$cell_key))
m[,paired:=all(c("VAT","SAT") %in% depot),by=.(dataset,lineage,donor_id)]
fwrite(m[, .N,by=.(dataset,lineage,donor_id,depot,paired)],"summary/pairs.csv")
m <- m[paired & depot %in% c("SAT","VAT")]
fwrite(m[, .N,by=.(dataset,lineage,unified_state,depot)],"summary/state_counts.csv")
for(ds in c("CAP","GSE176171")){
 meta <- m[dataset==ds]
 cat(ds,nrow(meta),"nuclei\n")
 if(ds=="CAP") x <- load_cap_raw_counts(meta) else {
   bc <- fread(paste0(prefix,".barcodes.tsv.gz"),header=FALSE)[[1]]
   genes <- fread(paste0(prefix,".features.tsv.gz"),header=FALSE)[[2]]
   idx <- match(meta$cell_id,bc)
   stopifnot(!anyNA(idx),!anyDuplicated(idx))
   x <- as(readMM(gzfile(paste0(prefix,".mtx.gz"))),"CsparseMatrix")[,idx]
   x <- aggregate_duplicate_symbols(x,genes)
   colnames(x) <- meta$cell_key
 }
 stopifnot(identical(colnames(x),meta$cell_key),all(x@x>=0),all(x@x==round(x@x)))
 for(lin in unique(meta$lineage)){
   k <- which(meta$lineage==lin)
   z <- meta[k]
   tag <- paste(ds,lin,sep="_")
   cat("paired DE",tag,"\n")
   y <- x[,k,drop=FALSE]
   z[,id:=paste(donor_id,depot,sep="_")]
   pb <- as.matrix(y %*% make_group_matrix(z$id))
   a <- unique(z[,.(id,donor_id,depot)])
   stopifnot(identical(a$id,colnames(pb)),nrow(a)==if(ds=="CAP")14 else 20)
   design <- model.matrix(~factor(donor_id)+factor(depot,levels=c("SAT","VAT")),a)
   d <- DGEList(pb)
   d <- calcNormFactors(d[filterByExpr(d,design=design),,keep.lib.sizes=FALSE])
   fit <- glmQLFit(estimateDisp(d,design,robust=TRUE),design,robust=TRUE)
   tab <- topTags(glmQLFTest(fit,coef=ncol(design)),n=Inf)$table
   fwrite(as.data.table(tab,keep.rownames="gene"),paste0("summary/",tag,"_de.csv.gz"))
   if(lin!="Myeloid_DC") saveRDS(list(x=y,meta=z),paste0(tag,".rds"),compress=FALSE)
   rm(y,fit,d)
   gc()
 }
 rm(x)
 gc()
}
capture.output(sessionInfo(),file="summary/session.txt")
file.create("DE.done")

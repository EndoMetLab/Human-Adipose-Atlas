library(Matrix)
b <- "."
dest <- file.path(b,"paired_sat_vat_independent_then_integrated_v1/analysis/weightloss_LAMA2_integrins_v1")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
x <- readRDS(file.path(b,"SCP2849/ATLAS_seurat.rds"))
a <- attr(x,"assays")[["RNA"]]
mat <- attr(a,"counts")
if(is.null(mat)) {
  mat <- attr(a,"layers")[["counts"]]
  if(is.null(rownames(mat))) rownames(mat) <- rownames(attr(a,"features"))[as.logical(attr(a,"features")[,"counts"])]
  if(is.null(colnames(mat))) colnames(mat) <- rownames(attr(a,"cells"))[as.logical(attr(a,"cells")[,"counts"])]
}
gs <- c("LAMA2","ITGA7","ITGA9","ITGB1")
stopifnot(all(gs %in% rownames(mat)),!anyDuplicated(rownames(mat)),!anyDuplicated(colnames(mat)))
m <- read.delim(file.path(b,"SCP2849/ATLAS_metadata.tsv"),skip=2,header=FALSE,col.names=names(read.delim(file.path(b,"SCP2849/ATLAS_metadata.tsv"),nrows=0)))
stopifnot(!anyDuplicated(m$NAME),setequal(m$NAME,colnames(mat)))
m <- m[match(colnames(mat),m$NAME),]
df <- data.frame(cell_id=colnames(mat),donor=m$donor_id,visit=m$visit,lib=Matrix::colSums(mat),as.matrix(t(mat[gs,])))
write.csv(df,file.path(dest,"SCP2849_four_gene_raw.csv"),row.names=FALSE)

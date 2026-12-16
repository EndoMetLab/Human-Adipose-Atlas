root <- "./work/server"
out <- "./work/mapping/scRNAseq_neural_mapping_sensitivity_v1"
source_dir <- file.path(out,"anchor_input")
dir.create(file.path(out,"scratch"),recursive=TRUE,showWarnings=FALSE)
script <- readLines(file.path(root,"scripts/server_stage100_reference_mapping_v1.R"),warn=FALSE)
end <- grep('cat("Extracting CAP integer counts',script,fixed=TRUE)[1]-1L
stopifnot(!is.na(end))
Sys.setenv(STAGE100_OUT=out,STAGE100_SCRATCH=file.path(out,"scratch"))
file.copy(file.path(source_dir,"stage100_state_dictionary_v1.csv"),file.path(out,"stage100_state_dictionary_v1.csv"),overwrite=FALSE)
eval(parse(text=script[1:end]),envir=globalenv())
folds <- c("CAP__Adipocyte","GSE176171__Adipocyte")
info <- lapply(folds,function(fold) {
  d <- fread(file.path(source_dir,"scratch",fold,"metadata.csv"),colClasses=list(character="donor_id"))
  stopifnot(!anyDuplicated(d$cell_key))
  d
})
cells <- unique(rbindlist(lapply(info,function(d) d[,.(dataset,cell_id,cell_key)])))
stopifnot(!anyDuplicated(cells$cell_key))
cat("Extracting original CAP and GSE176171 integer counts\n")
cap <- load_cap(cells[dataset=="CAP"])
gse <- load_gse(cells[dataset=="GSE176171"])
genes <- sort(intersect(rownames(cap),rownames(gse)))
counts <- cbind(cap[genes,,drop=FALSE],gse[genes,,drop=FALSE])
stopifnot(!anyDuplicated(colnames(counts)))
for(i in seq_along(folds)) {
 fold <- folds[i]; d <- info[[i]]
 work <- file.path(out,"scratch",fold);dir.create(work,recursive=TRUE,showWarnings=FALSE)
 features <- readLines(file.path(source_dir,"scratch",fold,"genes.txt"))
 stopifnot(all(features %in% rownames(counts)),all(d$cell_key %in% colnames(counts)))
 fwrite(d,file.path(work,"metadata.csv"))
 writeLines(features,file.path(work,"genes.txt"))
 writeMM(counts[features,d$cell_key,drop=FALSE],file.path(work,"counts.mtx"))
 stopifnot(file.copy(file.path(source_dir,paste0("stage100_",fold,"_split.csv")),file.path(out,paste0("stage100_",fold,"_split.csv")),overwrite=FALSE))
 cat("Prepared",fold,"\n")
}
writeLines(capture.output(sessionInfo()),file.path(out,"prepare_R_sessionInfo.txt"))

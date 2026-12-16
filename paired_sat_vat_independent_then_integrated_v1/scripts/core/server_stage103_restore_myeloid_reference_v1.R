root <- "./work/server"
out <- "./work/mapping/scp3116_full_lineage_mapping_v1/reference"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
original <- file.path(root,"results/stage100_adipose_reference_v1")
stopifnot(file.copy(file.path(original,"stage100_state_dictionary_v1.csv"),
 file.path(out,"stage100_state_dictionary_v1.csv"),overwrite=FALSE))
Sys.setenv(STAGE100_OUT=out,STAGE100_SCRATCH=file.path(out,"scratch"))
code <- paste(readLines(file.path(root,"scripts/server_stage100_reference_mapping_v1.R"),warn=FALSE),collapse="\n")
old <- 'for (training_cohort in cohorts) {\n  for (lin in names(lineages)) {'
stopifnot(grepl(old,code,fixed=TRUE))
code <- sub(old,'for (training_cohort in cohorts) {\n  for (lin in "Myeloid_DC") {',code,fixed=TRUE)
eval(parse(text=code),envir=globalenv())
writeLines("MYELOID_REFERENCE_RESTORED",file.path(out,"RESTORED.txt"))

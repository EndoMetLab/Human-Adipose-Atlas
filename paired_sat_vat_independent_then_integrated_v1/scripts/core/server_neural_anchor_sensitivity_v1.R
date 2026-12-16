root <- "./work/server"
original_out <- file.path(root,"results/stage100_adipose_reference_v1")
out <- "./work/anchors"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"scratch"),showWarnings=FALSE)
Sys.setenv(STAGE100_OUT=out,STAGE100_SCRATCH=file.path(out,"scratch"))
library(data.table)
dictionary <- fread(file.path(original_out,"stage100_state_dictionary_v1.csv"))
stopifnot(dictionary[state_id=="ADP.006",.N]==1L,
          dictionary[state_id=="ADP.006",core_transfer_class]==FALSE)
dictionary[state_id=="ADP.006",core_transfer_class:=TRUE]
fwrite(dictionary,file.path(out,"stage100_state_dictionary_v1.csv"))
script <- readLines(file.path(root,"scripts/server_stage100_reference_mapping_v1.R"),warn=FALSE)
txt <- paste(script,collapse="\n")
txt <- sub('for (training_cohort in cohorts) {\n  for (lin in names(lineages)) {',
           'for (training_cohort in cohorts) {\n  for (lin in "Adipocyte") {',txt,fixed=TRUE)
stopifnot(grepl('for (lin in "Adipocyte")',txt,fixed=TRUE))
txt <- sub('    writeMM(counts[features, data$cell_key, drop = FALSE], file.path(work, "counts.mtx"))',
           '    # Seurat-only run: do not write deep-model matrices.',txt,fixed=TRUE)
eval(parse(text=txt),envir=globalenv())
writeLines(c("Sensitivity analysis: add ADP.006 to Stage 100 core mapping classes.",
 "Same original sampling code, raw counts, features selected within training donors, and donor-separated calibration.",
 "Only Adipocyte folds run; donor calibration selection can differ from the original 4-class model.",
 "This run is Seurat anchors only; other model results must not be inferred.",
 "Outputs live in /tmp, then selected results are copied to the local project."),file.path(out,"sensitivity_methods.txt"))

root <- "./work/server"
out <- "./work/mapping/scp2849_expanded_neural_mapping_v1"
expanded <- "./work/mapping/scRNAseq_neural_mapping_sensitivity_v1"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source_path <- file.path(out,"scripts/server_stage102_scp2849_longitudinal_v1.R")
code <- readLines(source_path,warn=FALSE)
end <- grep("^# The program scores",code)[1]-1L
stopifnot(!is.na(end))
code <- paste(code[1:end],collapse="\n")
replace_exact <- function(txt,old,new) {
 stopifnot(grepl(old,txt,fixed=TRUE));sub(old,new,txt,fixed=TRUE)
}
code <- replace_exact(code,'out <- file.path(root, "results/stage102_scp2849_longitudinal_v1")','out <- "./work/mapping/scp2849_expanded_neural_mapping_v1"')
code <- replace_exact(code,'ref_dir <- file.path(root, "results/stage100_adipose_reference_v1")','ref_dir <- "./work/mapping/scRNAseq_neural_mapping_sensitivity_v1"')
code <- replace_exact(code,'scratch <- readLines(file.path(ref_dir, "scratch_path.txt"), n = 1L)','scratch <- file.path(ref_dir, "scratch")')
code <- replace_exact(code,'stopifnot(nrow(dict) == 18L, !anyDuplicated(dict$state_id))','dict <- dict[lineage == "Adipocyte"]; stopifnot(nrow(dict) == 5L, "ADP.006" %in% dict$state_id, !anyDuplicated(dict$state_id))')
code <- replace_exact(code,'lineages <- c("Adipocyte", "Stromal_ASC", "Myeloid_DC")','lineages <- "Adipocyte"')
code <- replace_exact(code,'crosswalk <- c(Adipocytes = "Adipocyte", ASPCs = "Stromal_ASC", "Myeloid immune cells" = "Myeloid_DC")','crosswalk <- c(Adipocytes = "Adipocyte")')
eval(parse(text=code),envir=globalenv())
accepted <- wide[,.(lineage_n=.N,accepted=sum(call060!="Unassigned"), neural=sum(call060=="ADP.006"),
 igf=sum(call060=="ADP.005")),by=.(donor,visit)]
accepted[,neural_among_accepted:=ifelse(accepted>0,neural/accepted,NA_real_)]
accepted[,igf_among_accepted:=ifelse(accepted>0,igf/accepted,NA_real_)]
fwrite(accepted,file.path(out,"accepted_denominator_sensitivity.csv"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(c("SCP2849 expanded adipocyte five-state reference, Seurat anchors; two independent cohort references.",
 "Same Stage102 mapping QC, thresholds, donor paired sign-flip tests; BH across 5 states and 3 contrasts within threshold.",
 "Not directly comparable to original Stage102 FDR family (all 18 states).",
 "Scores are not cell-state truth. Acceptance and denominators vary with visit."),file.path(out,"methods.txt"))
writeLines("COMPLETED",file.path(out,"COMPLETE.txt"))

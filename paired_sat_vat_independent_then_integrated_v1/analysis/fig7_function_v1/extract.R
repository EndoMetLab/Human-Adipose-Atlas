x=readRDS('../../../SCP2849/ATLAS_seurat.rds')
m=x@meta.data
r=x@assays[['RNA']]
z=if('layers'%in%slotNames(r)) r@layers[['counts']] else r@counts
stopifnot(length(z@x)==253920159,nrow(m)==130672)
genes=if(is.null(z@Dimnames[[1]])) rownames(r@features) else z@Dimnames[[1]]
cells=if(is.null(z@Dimnames[[2]])) rownames(r@cells) else z@Dimnames[[2]]
stopifnot(identical(cells,rownames(m)),length(genes)==36389)
writeLines(genes,'genes.txt')
write.csv(m[,c('donor','visit','labels_major')],'meta.csv',row.names=FALSE)
writeBin(z@p,'raw.p')
writeBin(z@i,'raw.i')
writeBin(z@x,'raw.x')

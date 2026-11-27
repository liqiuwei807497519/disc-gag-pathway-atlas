# Extract only selected public cell columns after reading the author-deposited Seurat archive.
args <- commandArgs(trailingOnly=TRUE)
p <- args[1]; out <- args[2]; dir.create(out,showWarnings=FALSE,recursive=TRUE)
suppressPackageStartupMessages(library(Matrix))
cat("Opening the public Seurat object\n"); flush.console()
o <- readRDS(p)
md <- attr(o,"meta.data"); assays <- attr(o,"assays")
stopifnot(is.data.frame(md), "RNA" %in% names(assays))
ass <- assays[["RNA"]]; counts <- attr(ass,"counts")
if(is.null(counts)) counts <- attr(ass,"layers")[["counts"]]
stopifnot(!is.null(counts))
print(dim(counts));print(names(md));print(lapply(md[vapply(md,function(x) is.character(x)||is.factor(x),TRUE)],function(x)head(unique(as.character(x)),18)))
if(is.null(colnames(counts)))stop("RNA counts missing original column keys")
if(is.null(rownames(counts)))stop("RNA counts missing original gene keys")
stopifnot(!anyDuplicated(rownames(md)),!anyDuplicated(colnames(counts)),all(colnames(counts)%in%rownames(md)))
md <- md[colnames(counts),,drop=FALSE];md$atlas_cell <- rownames(md)
write.table(md,file.path(out,"public_metadata.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
rm(ass,assays,o);gc();cat("METADATA_READY\n");flush.console()
selection <- file.path(out,"selection.tsv")
for(i in seq_len(900)){if(file.exists(selection))break;Sys.sleep(2)}
stopifnot(file.exists(selection));sel <- read.delim(selection,check.names=FALSE,stringsAsFactors=FALSE)
for(co in unique(sel$cohort)){
 m <- sel[sel$cohort==co,,drop=FALSE];stopifnot(!anyDuplicated(m$atlas_cell))
 ind <- match(m$atlas_cell,colnames(counts));stopifnot(!anyNA(ind))
 x <- counts[,ind,drop=FALSE];stopifnot(all(x@x>=0),all(x@x==floor(x@x)))
 dd <- file.path(out,co);dir.create(dd,showWarnings=FALSE)
 writeMM(x,file.path(dd,"matrix.mtx"));writeLines(rownames(x),file.path(dd,"genes.txt"))
 write.table(m,file.path(dd,"selected.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
 cat(co,nrow(x),ncol(x),"exported\n");flush.console()
}


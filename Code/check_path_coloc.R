# Independent verification with the coloc package at the 14 retained focal gene-tissue pairs.
args <- commandArgs(trailingOnly=TRUE)
library(coloc)
if(length(args)!=1)stop("Pass the Pathway atlas source directory")
src <- args[1]
tab <- read.delim(gzfile(file.path(src,"Regional focal variants.tsv.gz")))
res <- read.delim(file.path(src,"Colocalization full family.tsv"))
results <- list()
for(id in unique(paste(tab$gene,tab$tissue,sep="|"))){
    w <- tab[paste(tab$gene,tab$tissue,sep="|")==id,]
    row <- res[res$gene==w$gene[1] & res$tissue==w$tissue[1],]
    if(nrow(row)!=1 || is.na(row$H4))next
    keys <- paste(w$chr,w$bp38,w$ref,w$alt,sep=":")
    stopifnot(!anyDuplicated(keys))
    g <- list(beta=w$beta,varbeta=w$se^2,snp=keys,position=w$bp38,type="cc",s=53270/401038,N=401038)
    e <- list(beta=w$qb,varbeta=w$qs^2,snp=keys,position=w$bp38,type="quant",sdY=1)
    for(pr in c(1e-6,1e-5,5e-5)){
        ans <- suppressWarnings(coloc.abf(g,e,p1=1e-4,p2=1e-4,p12=pr))
        val <- unname(ans$summary["PP.H4.abf"]);expected <- if(pr==1e-6)row$H4_sceptical else if(pr==1e-5)row$H4 else row$H4_higher
        stopifnot(abs(val-expected)<1e-5)
        results[[length(results)+1]]<-data.frame(gene=w$gene[1],tissue=w$tissue[1],SNPs=nrow(w),p12=pr,official_R_H4=val,reanalysis_H4=expected,coloc_version=as.character(packageVersion("coloc")))
    }
}
out<-do.call(rbind,results);write.table(out,file.path(src,"External coloc replay.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat("Independently reproduced",nrow(out),"gene-tissue-prior posteriors\n")


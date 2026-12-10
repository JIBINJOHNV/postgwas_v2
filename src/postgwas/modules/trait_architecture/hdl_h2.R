args <- commandArgs(TRUE)
.libPaths(c(if (nzchar(args[5])) args[5], .Library, .libPaths()))
gwas <- read.delim(gzfile(args[1]), check.names=FALSE)
fit <- HDL::HDL.h2(gwas.df=gwas, LD.path=args[2], Nref=as.integer(args[3]))
write.table(data.frame(h2=fit$h2, se=fit$h2.se, p=fit$P),
            args[4], quote=FALSE, sep="\t", row.names=FALSE)

# Direct original R reference and archived numerical expectations.
# Rscript --vanilla study_direct.R STAGE PACKAGE OUTPUT
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
stage <- normalizePath(args[[1]])
pkg <- args[[2]]
dest <- args[[3]]
stopifnot(dir.create(dest, recursive=TRUE), requireNamespace(pkg, quietly=TRUE))
options(digits=17)
fixture <- file.path(stage, "fixture")
focals <- c(3,8,9,13,16,19,29,34,93,97)
fwrite <- function(x,path) {
  write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
archive_cases <- parse(file=file.path(fixture,"test-mme.R"))
stopifnot(length(archive_cases)==5)
srcname <- c("unmasked-3","masked-3","unmasked-one","unmasked-1","masked-1")
if (pkg=="sme") {
  # Evaluate every original expectation using testthat's own comparison semantics.
  checks <- testthat::test_file(file.path(fixture,"test-mme.R"), package=pkg,
                                reporter="list", stop_on_failure=TRUE, stop_on_warning=FALSE)
  tab <- as.data.frame(checks)
  stopifnot(nrow(tab)==5, all(tab$failed==0), all(tab$error==FALSE), sum(tab$passed)==10)
  fwrite(tab[,c("test","nb","failed","error","skipped","warning","passed")],file.path(dest,"source-tests.tsv"))
}
for (k in seq_along(archive_cases)) {
  ast <- as.list(archive_cases[[k]][[3]])[-1]
  e <- new.env(parent=baseenv())
  for (line in ast) {
    if (is.call(line) && identical(line[[1]], as.name("<-")) &&
        is.symbol(line[[2]]) && as.character(line[[2]]) %in% c("snp_indices","expected_est","expected_se")) eval(line,e)
  }
  est <- as.vector(t(e$expected_est)); se <- as.vector(t(e$expected_se))
  out <- data.frame(id=rep(paste0("rs",e$snp_indices),each=3), component=rep(c("grm","gxg","error"),length(e$snp_indices)),
                    vc=est,se=se)
  fwrite(out,file.path(dest,paste0(srcname[[k]],"-expected.tsv")))
}
fn <- getExportedValue(pkg,"sme")
for (tag in c(srcname,"all-unmasked","all-masked","all-ld","mouse-unmasked")) {
  mouse <- tag=="mouse-unmasked"
  prefix <- if (mouse) file.path(stage,"mouse","mcv") else file.path(fixture,"test")
  pheno <- if (mouse) paste0(prefix,".pheno") else file.path(fixture,"test_h2_0.5.pheno")
  bim <- read.table(paste0(prefix,".bim"),colClasses="character",stringsAsFactors=FALSE)
  idx <- if (mouse) match(readLines(file.path(stage,"mouse","focals.txt")),bim[,2]) else if (tag=="unmasked-one") 3L else if (startsWith(tag,"all-")) seq_len(nrow(bim)) else focals
  mask <- if (tag=="all-ld") file.path(fixture,"test_ld.h5") else if (tag %in% c("masked-3","masked-1","all-masked")) file.path(fixture,"test.h5") else ""
  threads <- if (nzchar(mask) || mouse) 1L else 3L
  chunk <- if (tag %in% c("unmasked-1","masked-1")) 1L else if (startsWith(tag,"all-")) 25L else 3L
  stopifnot(!anyNA(idx),!anyDuplicated(idx))
  x <- fn(plink_file=prefix,pheno_file=pheno,mask_file=mask,gxg_indices=idx,chunk_size=chunk,n_randvecs=10L,
          n_blocks=10L,n_threads=threads,gxg_h5_group="gxg",ld_h5_group="ld",rand_seed=123L,log_level="WARNING")
  prefix_out <- file.path(dest,tag)
  stopifnot(dir.create(prefix_out))
  fwrite(x$summary,file.path(prefix_out,"results.tsv"))
  a <- x$vc_estimate
  s <- x$vc_se
  v <- x$pve
  key <- paste(a$id,a$component)
  stopifnot(identical(key,paste(s$id,s$component)), identical(key,paste(v$id,v$component)))
  p <- mapply(function(id,c) x$p[[c]][match(id,x$p$id)], a$id,a$component)
  comp <- data.frame(id=a$id, component=a$component, vc=a$vc_estimate, se=s$vc_se, pve=v$pve, p=p)
  fwrite(comp,file.path(prefix_out,"components.tsv"))
}
writeLines(as.character(packageVersion(pkg)),file.path(dest,"version.txt"))

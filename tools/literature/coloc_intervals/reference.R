# SPDX-License-Identifier: GPL-3.0-or-later
# Invoke only the three fixed functions of the P201 script. compare.py pins the file digest.
suppressPackageStartupMessages({library(coloc); library(data.table)})
stopifnot(as.character(packageVersion("coloc")) == "5.2.3")
args <- commandArgs(TRUE)
options(digits=17, warn=1)
script <- readLines(args[1], warn=FALSE)
e <- new.env(parent=baseenv())
e$is.data.table <- data.table::is.data.table
eval(parse(text=script[c(28:40,43:53,83:137)]), envir=e)
rule <- "H4 > 0.8 & H4/H3 > 5"
input <- read.delim(args[2], stringsAsFactors=FALSE, check.names=FALSE)
stopifnot(identical(names(input), c("trait","gene","n",paste0("pp",0:4))))
out <- file(args[3],open="wt")
cat("trait\tgene\tcall\tstatus\tlower\tupper\tother_lower\tother_upper\tpaper_h4\tpaper_call\tn_pass\truns\tinvalid_grid\tsource_only\n", file=out)
writeRow <- function(...) cat(paste(...,sep="\t"),"\n",sep="",file=out)
adjust <- function(p,n) suppressWarnings(coloc:::adjust_prior(p,n))
for(i in seq_len(nrow(input))) {
  n <- input$n[i]
  trait <- input$trait[i]
  gene <- input$gene[i]
  if(is.na(n)) {
    writeRow(trait,gene,"NA","NO_SHARED",paste(rep("NA",10),collapse="\t"))
    next
  }
  pp <- as.numeric(unlist(input[i,4:8]))
  p <- adjust(1e-4,n)
  p12 <- adjust(1e-5,n)
  paper <- adjust(1e-6,n)
  obj <- structure(list(summary=setNames(c(n,pp),c("nsnps",paste0("PP.H",0:4,".abf"))),
                        priors=c(p1=p,p2=p,p12=p12)), class="coloc_abf")
  alternate <- obj
  alternate$priors["p12"] <- paper
  # Recombine the *same evidence* by changing only the shared factor in combine.abf.
  adj <- pp*c(1,1,1,1,paper/p12)
  adj <- adj/sum(adj)
  judge <- function(x) if (x[5]>.8 & x[5]/x[4]>5) "PASS" else "FAIL"
  test <- function(x) suppressMessages(e$sensitivity(x,rule=rule,gene=gene))
  grid <- 10^seq(log10(p*p),log10(p),length.out=100)
  if(is.null(e$prior.snp2hyp(n,p12=grid,p1=p,p2=p))) {
    failure <- tryCatch({test(obj); FALSE},error=function(err) TRUE)
    stopifnot(failure)
    writeRow(trait,gene,judge(pp),"GRID_REJECTED",NA,NA,NA,NA,adj[5],judge(adj),NA,NA,NA,NA)
    next
  }
  x <- test(obj)
  y <- test(alternate)
  stopifnot(x[1]==judge(pp),y[1]==x[1])
  if(n==1) {
    stopifnot(all(is.na(x[2:3])),all(is.na(y[2:3])))
    writeRow(trait,gene,x[1],"SINGLE_VARIANT",NA,NA,NA,NA,adj[5],judge(adj),NA,NA,NA,NA)
    next
  }
  # Count actual runs separately from the authors' first and last passing points.
  probs <- e$prior.adjust(obj$summary, grid, p1=p,p2=p,p12=p12)
  ok <- probs[,5]>.8 & probs[,5]/probs[,4]>5
  limits <- e$prior.snp2hyp(n,grid,p,p)
  invalid <- sum(limits[,1]<0)
  bad <- invalid>0 || e$prior.snp2hyp(n,p12,p,p)[1,1]<0 || any(probs<0 | probs>1)
  writeRow(trait,gene,x[1],"EVALUATED",x[2],x[3],y[2],y[3],adj[5],judge(adj),sum(ok),
           sum(rle(ok)$values),invalid,as.integer(bad))
}
close(out)
message(R.version.string," coloc ",packageVersion("coloc")," data.table ",packageVersion("data.table"))

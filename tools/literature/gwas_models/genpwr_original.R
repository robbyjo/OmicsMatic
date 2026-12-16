# Replay a study-stats genpwr scenario table using the unmodified archived package.
args <- commandArgs(TRUE)
if (length(args)!=2) stop("Use Rscript --vanilla genpwr_original.R scenarios.tsv NEW_DIRECTORY")
if (!dir.create(args[2],recursive=TRUE)) stop("Choose a fresh output directory")
root <- args[2]
fail <- function(message,code) {
    msg <- paste(if(code==3) "SKIP3." else "FAIL2.",message)
    writeLines(msg,file.path(root,"WARNINGS.md"))
    message(msg)
    quit(status=code)
}
if (!file.exists(args[1])) fail("Supply the scenarios table.",3)
if (!requireNamespace("genpwr",quietly=TRUE) || as.character(packageVersion("genpwr"))!="1.0.4")
    fail("Install genpwr 1.0.4 from the CRAN archive and its dependencies.",3)
tryCatch({
    tab <- read.delim(args[1],colClasses="character",na.strings=NULL,quote="",comment.char="",
                      check.names=FALSE,fill=FALSE)
    stopifnot(nrow(tab)>0,!anyDuplicated(names(tab)),!anyDuplicated(tab$id),
              all(c("id","family","n","maf","alpha","effect","true_model","test_model") %in% names(tab)),
              all(nzchar(trimws(tab$id))))
    models <- c(dominant="Dominant",recessive="Recessive",additive="Additive","2df"="2df")
    notices <- character()
    power <- vapply(seq_len(nrow(tab)),function(i) {
        v <- tab[i,]
        num <- function(col) {
            a <- as.numeric(v[[col]])
            stopifnot(length(a)==1,is.finite(a))
            a
        }
        m <- num("maf")
        n <- num("n")
        alpha <- num("alpha")
        effect <- num("effect")
        stopifnot(m>0,m<=.5,n>0,n==floor(n),alpha>0,alpha<1,v$true_model!="2df")
        param <- list(N=n,MAF=m,Alpha=alpha,True.Model=models[[v$true_model]],Test.Model=models[[v$test_model]])
        result <- withCallingHandlers({
            if (v$family=="linear") {
                do.call(genpwr::power.calc.linear,c(param,list(ES=effect,sd_y=num("sd_y"))))
            } else if (v$family=="logistic") {
                do.call(genpwr::power.calc,c(param,list(OR=effect,Case.Rate=num("case_rate"))))
            } else stop("Unknown family")
        },warning=function(w) {
            notices <<- c(notices,paste(v$id,conditionMessage(w)))
        })
        stopifnot(nrow(result)==1)
        p <- result[[ncol(result)]]
        stopifnot(is.finite(p),p>=0,p<=1)
        p
    },numeric(1))
    if(length(notices)) writeLines(notices,file.path(root,"WARNINGS.md"))
    write.table(data.frame(id=tab$id,power=power),file.path(root,"results.tsv"),quote=FALSE,
                sep="\t",row.names=FALSE)
},error=function(e) fail(paste(conditionMessage(e),"Check model, effect scale and package diagnostics."),2))

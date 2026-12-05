# Direct isoTWAS 1.0.0 and ACAT 0.91 reference for one independently supplied testing family.
# args: original R source directory, input TSV, mode, workflow, alpha, new output directory
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6L, as.character(packageVersion("ACAT")) == "0.91")
source(file.path(args[1], "p_screen.R"))
source(file.path(args[1], "p_confirm.R"))
x <- read.delim(args[2], check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
if (!"Transcript" %in% names(x)) x$Transcript <- x$Feature
mode <- args[3]
workflow <- args[4]
alpha <- as.numeric(args[5])
if (!dir.create(args[6])) stop("Use a new private output directory")
group <- factor(x$Gene, levels = unique(x$Gene))
stat <- as.numeric(x[[mode]])
p <- if (mode == "Z") 2*pnorm(-abs(stat)) else stat
idx <- split(seq_along(p),group)
screen <- vapply(idx, function(i) p_screen(stat[i],mode=mode),numeric(1))
threshold <- alpha
if (workflow == "p108-fdr") {
    stopifnot(alpha == 0.05, mode == "P")
    q <- p.adjust(screen, method="fdr")
    pass <- q < alpha
    threshold <- sum(pass)*alpha/length(screen)
} else {
    q <- rep(NA_real_,length(screen))
    pass <- rep(NA,length(screen))
}
adj <- rep(NA_real_,length(p))
for (g in seq_along(idx)) {
    i <- idx[[g]]
    a <- p_confirm(p[i],alpha=threshold)
    adj[i] <- if (workflow == "p108-fdr" && !pass[g]) 1 else a
}
emit <- function(value,file) {
    for (j in seq_along(value)) {
        if (is.double(value[[j]])) {
            value[[j]] <- ifelse(is.na(value[[j]]), "NA", sprintf("%.17g",value[[j]]))
        }
    }
    write.table(value, file=file.path(args[6],file), sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
genes <- data.frame(Gene=names(idx),N.transcripts=lengths(idx),Screen.P=screen,Screen.P.Adjusted=q,
                    Screen.Passed=ifelse(is.na(pass),"NA",ifelse(pass,"true","false")),
                    Confirmation.Alpha=threshold,stringsAsFactors=FALSE)
emit(genes,"genes.tsv")
selected <- rep("NA",length(p))
if (workflow == "p108-fdr" && "permute.P" %in% names(x)) {
    hit <- q[as.integer(group)] < 0.05 & adj < threshold & as.numeric(x$permute.P) < 0.05
    selected <- ifelse(hit,"true","false")
}
emit(data.frame(Gene=x$Gene,Transcript=x$Transcript,P=p,Confirmation.P=adj,P108.Selected=selected),"transcripts.tsv")

# Compare the independent draws to published aggregate rows under the same reported simulation design.
args <- commandArgs(TRUE)
stopifnot(length(args)==3)
sims <- read.delim(args[2],check.names=FALSE)
sources <- c("code202401200830.R","code202401200830_weak.R","code202401200830_SNP.R",
             NA,"code20240227_0902.R","code20240227_0902_neg.R","code20240227_0902_weak.R")
output <- list()
for(sheet in which(!is.na(sources))) {
    tab <- as.data.frame(readxl::read_excel(args[1],sheet=sheet,skip=1,.name_repair="minimal"))
    draws <- sims[sims$source==sources[sheet],]
    for(truth in sort(unique(draws$truth))) {
        d <- draws[draws$truth==truth,]
        if(sheet<=3) {
            sel <- tab[[1]]==d$n[1] & tab[[2]]==truth & tab[[3]]==truth & tab[[4]]==.1 & tab[[5]]=="No"
        } else if(sheet==6) {
            corr <- c(.1,.1,-.1,.1,-.1,-.1)
            sel <- tab[[1]]==truth & tab[[8]]==0 & tab[[9]]==d$n[1]
            for(j in 1:6) sel <- sel & tab[[j+1]]==corr[j]
        } else {
            sel <- tab[[1]]==truth & tab[[2]]==.1 & tab[[3]]==d$n[1] & tab[[4]]=="No"
        }
        row <- which(sel)
        stopifnot(length(row)==1)
        for(field in c("beta","se","p","coverage")) {
            col <- c(beta="IVW_beta1",se="IVW_se1",p="IVW_pval1",coverage="IVW_coverage")[[field]]
            if(!col %in% names(tab)) next
            x <- if(field=="coverage") as.numeric(abs(d$beta-truth)<=1.96*d$se) else d[[field]]
            output[[length(output)+1L]] <- data.frame(source=sources[sheet],sheet=sheet,workbook_row=row+2L,
                truth=truth,n=d$n[1],new_draws=length(x),measure=field,reported_aggregate=tab[[col]][row],
                new_draw_mean=mean(x),new_draw_mcse=sd(x)/sqrt(length(x)),difference=mean(x)-tab[[col]][row])
        }
    }
}
write.table(do.call(rbind,output),args[3],sep="\t",quote=FALSE,row.names=FALSE)

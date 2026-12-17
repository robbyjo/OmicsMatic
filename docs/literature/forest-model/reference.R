# Direct R checks on public numeric summaries. No identifiers or raw measurements are needed.
options(digits=17)
for (p in c("jsonlite","randomForest","caret")) {
  if (!requireNamespace(p,quietly=TRUE)) {
    message("SKIP3. Install R package ",p," if permitted")
    quit(save="no",status=3)
  }
}
write_result <- function(x,name) write.table(x,name,sep="\t",row.names=FALSE,quote=FALSE)
seeds <- c(1050616910,1002753644,353220745,978822158,1213218433,891017462,
           473360398,1287071828,1557916450,934259048,967438528)
d <- read.delim("study.tsv",check.names=FALSE)
folds <- split(seq_len(nrow(d)),cut(seq_len(nrow(d)),10,labels=FALSE))
test_rows <- list(integer(0))
test_rows <- c(test_rows,unname(folds))
pred <- fits <- list()
for (i in seq_along(test_rows)) {
  held <- test_rows[[i]]
  train <- which(!seq_len(nrow(d)) %in% held)
  set.seed(seeds[[i]])
  fit <- caret::train(d[train,3:7],d$response[train],method="rf",metric="RMSE",
                      tuneGrid=expand.grid(mtry=2:3),ntree=500,
                      trControl=caret::trainControl(method="repeatedcv",number=3,repeats=2,
                                                    allowParallel=FALSE))
  fits[[i]] <- data.frame(run=i-1,seed=seeds[[i]],best=fit$bestTune$mtry,
                          score2=fit$results$RMSE[1],score3=fit$results$RMSE[2])
  if (i>1) pred[[i-1]] <- data.frame(run=i-1,id=d$id[held],value=predict(fit,d[held,3:7]))
  message("completed study model ",i," of ",length(test_rows))
}
write_result(do.call(rbind,fits),"study-models.tsv")
write_result(do.call(rbind,pred),"study-predictions.tsv")
m <- read.delim("matches.tsv")
p <- mapply(function(k,n,prob) binom.test(k,n,p=prob,alternative="greater")$p.value,
            m$matches,m$trials,m$probability)
write_result(data.frame(p=p,adjusted=p.adjust(p,"BH")),"study-matches.tsv")

# Direct R checks on controlled numeric classification tables. No identifiers or raw measurements are needed.
options(digits=17)
for (p in c("jsonlite","randomForest","caret")) {
  if (!requireNamespace(p,quietly=TRUE)) {
    message("SKIP3. Install R package ",p," if permitted")
    quit(save="no",status=3)
  }
}
write_result <- function(x,name) write.table(x,name,sep="\t",row.names=FALSE,quote=FALSE)

# Refit independently with the same row IDs and selected columns. No labels are inferred.
for (tag in c("balanced","repeated","binary")) {
  d <- read.delim(paste0(tag,".tsv"),check.names=FALSE)
  d$response <- factor(d$response,levels=unique(d$response))
  external <- if(tag=="balanced") read.delim("external.tsv",check.names=FALSE) else NULL
  scores <- read.delim(file.path(tag,"predictions.tsv"))
  chosen <- read.delim(file.path(tag,"importance.tsv"))
  models <- read.delim(file.path(tag,"models.tsv"))
  probabilities <- importance <- summary <- list()
  for (i in seq_len(nrow(models))) {
    run <- i-1L
    features <- chosen$feature[chosen$run==run]
    ix <- if (run==0) integer(0) else match(scores$id[scores$run==run],d$id)
    keep <- which(!seq_len(nrow(d)) %in% ix)
    train <- d[keep,features,drop=FALSE]
    y <- d$response[keep]
    set.seed(models$seed[i])
    if (tag=="balanced") {
      fit <- randomForest::randomForest(train,y,ntree=1000,mtry=25,sampsize=rep(min(table(y)),3))
    } else if (tag=="repeated") {
      fit <- caret::train(train,y,method="rf",trControl=caret::trainControl(method="none",allowParallel=FALSE),
                          tuneGrid=data.frame(mtry=31L),ntree=500)$finalModel
    } else {
      fit <- caret::train(train,y,method="rf",metric="Accuracy",tuneGrid=expand.grid(mtry=2:3),ntree=500,
                          trControl=caret::trainControl(method="repeatedcv",number=3,repeats=2,
                                                       allowParallel=FALSE))$finalModel
    }
    stopifnot(fit$mtry==models$mtry[i])
    importance[[i]] <- data.frame(run=run,feature=features,decrease=randomForest::importance(fit,type=2)[,1])
    if (run==0 && is.null(external)) next
    new <- if (run==0) external else d[ix,]
    probs <- predict(fit,newdata=new[,features,drop=FALSE],type="prob")
    probabilities[[length(probabilities)+1]] <- data.frame(run=run,id=new$id,probs)
    if (run>0) {
      truth <- as.integer(new$response)
      calls <- max.col(probs,ties.method="first")
      tab <- table(factor(truth,levels=1:2),factor(calls,levels=1:2))
      ranks <- rank(probs[,2])
      np <- sum(truth==2)
      nn <- sum(truth==1)
      tp <- sum(calls==2 & truth==2)
      auc <- (sum(ranks[truth==2])-np*(np+1)/2)/(np*nn)
      summary[[run]] <- data.frame(run=run,auc=auc,accuracy=mean(calls==truth),
                                   macro_recall=mean(diag(tab)/rowSums(tab)),recall=tp/np,
                                   precision=tp/sum(calls==2),f1=2*tp/(np+sum(calls==2)))
    }
  }
  write_result(do.call(rbind,probabilities),paste0(tag,"-probs.tsv"))
  write_result(do.call(rbind,importance),paste0(tag,"-imp.tsv"))
  if (length(summary)) write_result(do.call(rbind,summary),paste0(tag,"-metrics.tsv"))
}

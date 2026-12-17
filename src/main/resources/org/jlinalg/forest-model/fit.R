# SPDX-License-Identifier: GPL-3.0-or-later
# Model inputs have numeric aliases. All fitting is confined to the specified training rows.
options(digits=17,warn=1)
need <- function(pkg) {
  if (!requireNamespace(pkg,quietly=TRUE)) {
    message("Install or repair R package ",pkg," and its dependencies for this Rscript.")
    quit(save="no",status=3)
  }
}
need("jsonlite")
cfg <- jsonlite::read_json("request.json",simplifyVector=FALSE)
packages <- c("jsonlite","randomForest",if (cfg$engine=="caret") "caret")
for (pkg in packages) need(pkg)
read <- function(file) read.delim(file,check.names=FALSE,stringsAsFactors=FALSE,na.strings=NULL)
train <- read("train.tsv")
external <- if (file.exists("predict.tsv")) read("predict.tsv") else NULL
classes <- if (cfg$classes>0) paste0("C",seq_len(cfg$classes)) else NULL
y <- if (length(classes)) factor(train$response,levels=classes) else train$response
stopifnot(nrow(train)==cfg$rows,!anyNA(y))
grid <- as.integer(unlist(cfg$mtry))
out <- function(name,rows) {
  if (length(rows)) write.table(do.call(rbind,rows),paste0(name,".tsv"),sep="\t",quote=FALSE,
                               row.names=FALSE,na="NA",fileEncoding="UTF-8")
}
run <- function() {
  summaries <- predictions <- impurity <- tuning <- list()
  for (sp in cfg$plan) {
    idx <- sp$run+1L
    test <- as.integer(unlist(sp$test))
    keep <- setdiff(seq_along(y),test)
    cols <- paste0("X",unlist(sp$predictors))
    x <- train[keep,cols,drop=FALSE]
    target <- y[keep]
    stopifnot(nrow(x)>1, length(unique(target))>=2)
    if (length(classes)) stopifnot(all(table(target)>0))
    set.seed(sp$seed)
    if (cfg$engine=="rf") {
      args <- list(x=x, y=target, ntree=cfg$trees, mtry=grid[[1]], replace=TRUE)
      if (cfg$balanced) args$sampsize <- rep(min(table(target)),length(classes))
      model <- do.call(randomForest::randomForest,args)
    } else {
      if (length(grid)>1L) {
        if (length(classes) && any(table(target)<cfg$inner)) stop("Too few observations in an inner training class")
        control <- caret::trainControl(method="repeatedcv",number=cfg$inner,repeats=cfg$innerRepeats,
                                       allowParallel=FALSE,returnResamp="all")
      } else control <- caret::trainControl(method="none",allowParallel=FALSE)
      metric <- if (length(classes)) "Accuracy" else "RMSE"
      fitted <- caret::train(x=x,y=target,method="rf",metric=metric,
                             trControl=control,tuneGrid=data.frame(mtry=grid),ntree=cfg$trees)
      model <- fitted$finalModel
      if (length(grid)>1L) {
        scores <- fitted$results
        raw <- fitted$resample
        if (!all(is.finite(scores[[metric]])) || !all(is.finite(raw[[metric]])) ||
            any(table(raw$mtry)!=cfg$inner*cfg$innerRepeats))
          stop("Incomplete inner validation. Check fold sizes, outcome variation and mtry.")
        tuning[[idx]] <- data.frame(run=sp$run,mtry=scores$mtry,score=scores[[metric]])
      }
    }
    stopifnot(model$ntree==cfg$trees,model$mtry %in% grid)
    summaries[[idx]] <- data.frame(run=sp$run,training=length(keep),trees=model$ntree,mtry=model$mtry,
                                    per_class=if (cfg$balanced) min(table(target)) else 0L)
    imp <- randomForest::importance(model,type=2,scale=FALSE)
    stopifnot(identical(rownames(imp),cols))
    impurity[[idx]] <- data.frame(run=sp$run,feature=cols,value=as.numeric(imp))
    new <- if (sp$run==0) external else train[test,,drop=FALSE]
    if (!is.null(new)) {
      pred <- predict(model,newdata=new[,cols,drop=FALSE],type=if (length(classes)) "prob" else "response")
      if (length(classes)) {
        stopifnot(identical(colnames(pred),classes))
        values <- as.data.frame(pred)
      } else values <- data.frame(estimate=as.numeric(pred))
      predictions[[length(predictions)+1L]] <- data.frame(run=sp$run,id=new$id,values)
    }
  }
  out("models",summaries)
  out("predictions",predictions)
  out("importance",impurity)
  out("tuning",tuning)
}
notes <- character()
withCallingHandlers(run(),warning=function(x){
  notes <<- unique(c(notes,conditionMessage(x)))
  invokeRestart("muffleWarning")
})
versions <- vapply(packages,function(k) as.character(packageVersion(k)),character(1))
out("versions",list(data.frame(package=c("R",packages),version=c(as.character(getRversion()),versions))))
jsonlite::write_json(list(notes=notes,runs=length(cfg$plan)),"done.json",auto_unbox=TRUE)

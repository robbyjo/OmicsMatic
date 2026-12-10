# Reference for the released model-agnostic Kernel SHAP estimator.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L, as.character(packageVersion("kernelshap")) == "0.9.1")
root <- args[[1L]]
dir.create(root, recursive=TRUE, showWarnings=FALSE)
options(digits=17, scipen=10)
tab <- function(x, path) write.table(x, path, sep="\t", row.names=FALSE, quote=FALSE, na="NA")
write_input <- function(x, ids, path) tab(data.frame(sample=ids,x,check.names=FALSE),path)

# Public aggregate case-control counts. No individual study records are used.
data(esoph, package="datasets")
X <- model.matrix(~ agegp+alcgp+tobgp, esoph)[,-1,drop=FALSE]
model <- glm(cbind(ncases,ncontrols) ~ agegp+alcgp+tobgp, data=esoph, family=binomial())
coef <- coef(model)
stopifnot(!anyNA(coef))
coeffs <- cbind(risk=coef,opposite=-coef)
index <- c(3,25,61,83)
ids <- paste0("stratum",seq_len(nrow(esoph)))
bg <- X
weight <- esoph$ncases+esoph$ncontrols
write_input(X[index,,drop=FALSE],ids[index],file.path(root,"data.tsv"))
write_input(bg[,rev(colnames(bg)),drop=FALSE],ids,file.path(root,"background.tsv"))
tab(data.frame(sample=rev(ids),weight=rev(weight)),file.path(root,"weights.tsv"))
tab(data.frame(feature=rownames(coeffs),coeffs,check.names=FALSE),file.path(root,"model.tsv"))

dump_fit <- function(path,r,ids,names) {
  dir.create(path, showWarnings=FALSE)
  S <- if (is.list(r$S)) r$S else list(r$S)
  pred <- as.matrix(r$predictions)
  outs <- colnames(pred)
  if (is.null(outs)) outs <- names(S)
  means <- list(); sh <- list()
  se <- if (!is.null(r$SE)) { if (is.list(r$SE)) r$SE else list(r$SE) } else NULL
  for (i in seq_along(ids)) for (k in seq_along(S)) {
    means[[length(means)+1L]] <- data.frame(sample=ids[i],output=outs[k],prediction=pred[i,k],baseline=r$baseline[k])
    sh[[length(sh)+1L]] <- data.frame(sample=ids[i],output=outs[k],feature=names,shap=S[[k]][i,],
                                     se=if (is.null(se)) NA_real_ else se[[k]][i,])
  }
  tab(do.call(rbind,sh),file.path(path,"shap.tsv"))
  tab(do.call(rbind,means),file.path(path,"predictions.tsv"))
  tab(data.frame(sample=ids,iterations=if (r$exact) 0L else r$n_iter,
             converged=if (r$exact) TRUE else r$converged),file.path(path,"diagnostics.tsv"))
}

for (case in c("exact-probability","hybrid-probability","pure-probability","one-iteration","study-scale-margin")) {
  margin <- case == "study-scale-margin"
  pred <- function(object,X) {
    eta <- cbind(1,as.matrix(X)) %*% object
    if (margin) eta else plogis(eta)
  }
  exact <- case == "exact-probability"
  degree <- if (case == "pure-probability") 0L else 2L
  m <- if (degree == 0L) 88L else 22L
  iter <- if (case == "one-iteration") 1L else 8L
  r <- kernelshap::kernelshap(coeffs,X[index,,drop=FALSE],bg_X=bg,bg_w=weight,pred_fun=pred,
      exact=exact, hybrid_degree=degree, m=m, max_iter=iter, tol=0.005, seed=225L, verbose=FALSE)
  dump_fit(file.path(root,case),r,ids[index],colnames(X))
}

# A deliberately nonlinear, multi-output black box with known interactions and dummy features.
p <- 6L
features <- paste0("f",seq_len(p))
bits <- as.matrix(expand.grid(rep(list(0:1),p)))
colnames(bits) <- features
predict_game <- function(model,X) {
  z <- as.matrix(X)
  cbind(a=9+2*z[,1]+3*z[,2]*z[,3]-8*z[,1]*z[,2]*z[,3]*z[,4]+11*apply(z,1,prod),
        b=-4+z[,2]-5*z[,5]*z[,6])
}
v <- predict_game(NULL,bits)
mask <- apply(bits,1,paste0,collapse="")
writeLines(features,file.path(root,"features.txt"))
tab(data.frame(sample="blackbox",mask=mask,v),file.path(root,"coalitions.tsv"))
r <- kernelshap::kernelshap(0,bits[nrow(bits),,drop=FALSE],bg_X=bits[1,,drop=FALSE],pred_fun=predict_game, exact=TRUE,verbose=FALSE)
dump_fit(file.path(root,"blackbox-exact"),r,"blackbox",features)
# Direct subset marginal contributions supply a second oracle that uses no regression.
phi <- matrix(0,nrow=p,ncol=ncol(v))
for(j in seq_len(p)) for(i in which(bits[,j]==0)) {
  plus <- bits[i,]
  s <- sum(plus)
  plus[j] <- 1
  phi[j,] <- phi[j,]+(v[match(paste0(plus,collapse=""),mask),]-v[i,])/(p*choose(p-1,s))
}
tab(data.frame(feature=features,a=phi[,1],b=phi[,2]),file.path(root,"independent-exact.tsv"))
# Save the *actual* source masks by pass; a replay tests per-iteration SE and stopping.
draws <- list()
set.seed(43)
for (i in seq_len(6L)) {
  Z <- kernelshap:::input_sampling(p,12,1,features)$Z
  draws[[i]] <- data.frame(sample="blackbox",iteration=i,mask=apply(Z,1,function(z) paste0(as.integer(z),collapse="")))
}
tab(do.call(rbind,draws),file.path(root,"draws.tsv"))
r <- kernelshap::kernelshap(0,bits[nrow(bits),,drop=FALSE],bg_X=bits[1,,drop=FALSE],pred_fun=predict_game,
     exact=FALSE,hybrid_degree=1, m=12,max_iter=6,tol=0,seed=43,verbose=FALSE)
dump_fit(file.path(root,"blackbox-hybrid"),r,"blackbox",features)
tab(data.frame(package=as.character(packageVersion("kernelshap")),R=R.version.string,
      observed_strata=nrow(esoph),cases=sum(esoph$ncases),controls=sum(esoph$ncontrols),
      features=ncol(X),ordinary_seed=225),file.path(root,"reference.tsv"))

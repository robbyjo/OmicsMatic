# Independent numerical references. Inputs contain anonymous row and factor labels.
options(digits=17, warn=1)
packages <- c("emmeans", "multcompView")
for (p in packages) {
  if (!requireNamespace(p, quietly=TRUE)) {
    message("SKIP3. Install ",p," in the comparison R library.")
    quit(status=3)
  }
}
writeLines(c(R.version.string, vapply(packages, function(p)
  paste(p, as.character(packageVersion(p))), character(1))), "runtime.txt")
write_tsv <- function(x, f) write.table(x, paste0(f,".tsv"), quote=FALSE, sep="\t", row.names=FALSE)
load_table <- function(f) read.delim(paste0(f,".tsv"),check.names=FALSE)
anova_table <- function(terms, ss, df, err, rdf, epsilon=1) {
  f <- (ss/df)/(err/rdf)
  data.frame(term=terms, ss=ss, df=df, ms=ss/df, error_ss=err, error_df=rdf,
             error_ms=err/rdf, F=f, p=pf(f,df*epsilon,rdf*epsilon,lower.tail=FALSE),
             epsilon=epsilon, tested_df=df*epsilon, tested_error_df=rdf*epsilon)
}
for (tag in readLines("ordinary.txt")) {
  x <- load_table(tag)
  x$A <- factor(x$A,levels=unique(x$A))
  x$B <- factor(x$B,levels=unique(x$B))
  additive <- tag=="fig1h"
  full <- lm(value ~ A*B,x,contrasts=list(A="contr.sum", B="contr.sum"))
  add <- lm(value ~ A+B,x)
  fit <- if (additive) add else full
  typ <- if (tag=="seq") "I" else if (tag=="adj") "II" else "III"
  an <- anova(fit)
  which_terms <- seq_len(nrow(an)-1)
  ss <- an[which_terms,"Sum Sq"]
  if (typ=="III" && !additive)
    ss <- drop1(full,scope=~ A+B+A:B,test="F")[-1,"Sum of Sq"]
  if (typ=="II")
    ss[1:2] <- drop1(add,test="F")[-1,"Sum of Sq"]
  stopifnot(length(ss)==length(which_terms))
  write_tsv(anova_table(rownames(an)[which_terms],ss,an[which_terms,"Df"],deviance(fit),
                        df.residual(fit)),paste0(tag,"-anova"))
  # B varies fastest within an A level, matching the input header order.
  adj <- switch(tag, seq="sidak", adj="bonferroni", raw="none", "tukey")
  grid <- if (additive) emmeans::emmeans(fit,~ B) else if (tag=="marginal")
    emmeans::emmeans(fit,~ A) else if (tag=="simple") emmeans::emmeans(fit,~ A | B)
    else emmeans::emmeans(fit,~ B*A)
  pair_ref <- function(grid, adjustment) {
    pairs <- emmeans::contrast(grid,"pairwise")
    a <- as.data.frame(summary(pairs, infer=c(TRUE,TRUE), adjust=adjustment))
    b <- as.data.frame(summary(pairs,adjust="none"))
    data.frame(estimate=a$estimate,se=a$SE,df=a$df,t=a$t.ratio,p=b$p.value,
               adjusted=a$p.value,lower=a$lower.CL,upper=a$upper.CL)
  }
  write_tsv(pair_ref(grid,adj),paste0(tag,"-pairs"))
}
# Correlated adjusted means after a covariate-adjusted linear model.
fit <- lm(breaks ~ tension + wool + id, transform(warpbreaks,id=seq_len(nrow(warpbreaks))))
emm <- emmeans::emmeans(fit,~ tension)
levels <- as.character(summary(emm)$tension)
V <- vcov(emm)
V <- (V+t(V))/2
colnames(V) <- levels
write_tsv(data.frame(level=levels, estimate=summary(emm)$emmean),"estimates")
write_tsv(data.frame(level=levels,V,check.names=FALSE),"cov")
writeLines(as.character(df.residual(fit)),"df.txt")
write_tsv(pair_ref(emm,"tukey"),"correlated-pairs")

# Orthogonal within-subject contrasts reduce this test to a multivariate linear model.
for (tag in c("fig5s","fig5t")) {
  z <- load_table(tag)
  wide <- reshape(z,timevar="B",idvar=c("A","subject"),direction="wide")
  A <- factor(wide$A)
  Y <- as.matrix(wide[grep("^value[.]",names(wide))])
  b <- ncol(Y)
  model <- lm(rowMeans(Y) ~ A)
  H <- qr.Q(qr(contr.helmert(b)))
  mult <- lm(Y %*% H ~ A, contrasts=list(A="contr.sum"))
  e <- eigen(crossprod(residuals(mult)), symmetric=TRUE, only.values=TRUE)$values
  epsilon <- sum(e)^2 / sum(e^2) / (b-1)
  ss <- c(anova(model)[1,"Sum Sq"]*b, sum(coef(mult)[1,]^2)/vcov(mult)[1,1] *
          summary(mult)[[1]]$sigma^2, sum((fitted(mult) -
          rep(colMeans(Y %*% H),each=nrow(Y)))^2))
  err <- c(deviance(model)*b, rep(sum(residuals(mult)^2),2))
  g <- nlevels(A)
  df <- c(g-1,b-1,(g-1)*(b-1))
  rdf <- (nrow(Y)-g)*c(1,b-1,b-1)
  for (correct in c(TRUE,FALSE)) {
    eps <- if (correct) c(1,epsilon,epsilon) else c(1,1,1)
    write_tsv(anova_table(c("A","B","A:B"),ss,df,err,rdf,eps),
              paste0(tag,if (correct) "-gg" else "-none"))
  }
}
for (tag in c("letters","threshold")) {
  m <- load_table(tag)
  mat <- as.matrix(m[-1])
  rownames(mat) <- m$level
  labels <- multcompView::multcompLetters(mat,threshold=.05)$Letters
  write_tsv(data.frame(level=names(labels), letters=labels),paste0(tag,"-reference"))
}

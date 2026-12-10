# Independent dense matrix interpretation of the P242 FAME moments.
# The two interaction design matrices are different when the focal SNP belongs to the selected bin.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=8) stop("dosages phenotype annotation bin focal probes|exact cov|none fixed")
calls <- as.matrix(read.table(args[1],header=FALSE))
ph <- read.table(args[2],header=TRUE,na.strings=c("NA","-9"))
observed <- is.finite(ph[[3]])
rawY <- ph[[3]]
mu <- colMeans(calls)
sdHwe <- sqrt(mu*(1-mu/2))
X <- sweep(sweep(calls,2,mu),2,sdHwe,"/")[observed,,drop=FALSE]
annotation <- as.matrix(read.table(args[3],header=FALSE))
bins <- ncol(annotation)
chosen <- as.integer(args[4])+1L
focal <- as.integer(args[5])
f <- X[,focal]
y <- rawY[observed]
if (args[7]!="none") {
  D <- as.matrix(read.table(args[7],header=TRUE,na.strings=c("NA","-9"))[,-(1:2),drop=FALSE])
  for (b in seq_len(ncol(D))) D[!is.finite(D[,b]),b] <- mean(D[,b],na.rm=TRUE)
  D <- D[observed,,drop=FALSE]
  if (args[8]=="true") D <- cbind(D,f)
  y <- as.numeric(y-D%*%solve(crossprod(D),crossprod(D,y)))
  average <- mean(y)
  scale <- sqrt((sum((y-average)^2)+sum(!observed)*average^2)/(length(y)-1))
  y[y!=0] <- y[y!=0]-average
  y <- y/scale
} else {
  average <- mean(y)
  y[y!=0] <- y[y!=0]-average
}
n <- length(y)
I <- diag(n)
l <- list()
r <- list()
for (b in seq_len(bins)) {
  markers <- which(annotation[,b]==1)
  l[[b]] <- r[[b]] <- X[,markers,drop=FALSE]/sqrt(length(markers))
}
markers <- which(annotation[,chosen]==1)
self <- which(markers==focal)
den <- length(markers)-length(self)
left <- right <- X[,markers,drop=FALSE]*f
if (length(self)) right[,self] <- -mu[focal]/sdHwe[focal]*f
g <- bins+1
l[[g]] <- left/sqrt(den)
r[[g]] <- right/sqrt(den)
K <- Map(function(a,b) tcrossprod(a,b), l,r)
noise <- g+1
K[[noise]] <- I
weights <- if(args[6]=="exact") I else as.matrix(read.table(args[6],header=TRUE)[observed,-(1:2),drop=FALSE])
divisor <- if(args[6]=="exact") 1 else ncol(weights)
q <- c(vapply(r,function(a) sum(crossprod(a,y)^2),numeric(1)),crossprod(y))
D <- lapply(K,function(v) v%*%weights)
S <- matrix(0,noise,noise)
for(i in seq_len(g)) for(j in seq_len(g)) S[i,j] <- sum(D[[i]]*D[[j]])/divisor
S[seq_len(bins),noise] <- n
S[g,noise] <- sum(D[[g]]*weights)/divisor
S[noise,] <- S[,noise]
S[noise,noise] <- n
theta <- as.numeric(solve(S,q))
V <- Reduce(`+`,Map(`*`,K,theta))
W <- do.call(cbind,lapply(K,function(a) a%*%y))
covariance <- solve(S)%*%(2*crossprod(W,V%*%W))%*%solve(S)
out <- data.frame(component=c(paste0("additive_",seq_len(bins)-1),"gxg","error"),vc=theta,
                  se=suppressWarnings(sqrt(diag(covariance))),sampling_variance=diag(covariance))
options(digits=17)
write.table(out,file=stdout(),sep="\t",quote=FALSE,row.names=FALSE)

# Compare the documented HPRep.R tuning functions on constructed normalized contacts.
# Usage: Rscript tuning_control.R HPRep.R output.tsv
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2]))
needed <- c("get_anchor_pair_counts", "generate_contact_matrix", "matrix_smooth", "hicrep_tune")
original <- new.env(parent = globalenv())
for (expr in parse(file = args[1])) {
  if (length(expr) == 3L && as.character(expr[[1]])[1] %in% c("<-", "=") &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% needed) eval(expr, original)
}
stopifnot(all(needed %in% ls(original)))
# Capture the ten actual trials at the upstream call which computes each width mean.
capture <- new.env(parent = emptyenv())
original$mean <- function(x, ...) {
  if (identical(substitute(x), as.name("res_temp"))) {
    capture$trials[[length(capture$trials) + 1L]] <- x
  }
  base::mean(x, ...)
}
make_contacts <- function(profile) {
  n <- 18L
  half <- 6L
  grid <- expand.grid(row = 0:(n-1L), column = 0:(2L*half-1L))
  r <- grid$row
  c <- grid$column
  anchor <- 1000L + 100L*r
  offset <- ifelse(c < half, c-half, c-half+1L)
  a <- ifelse((3*r + 5*c) %% 7 < 2, 0, (3*r + 7*c) %% 17 + 1)
  b <- if (profile == "concordant") {
    ifelse((r+c) %% 6 == 1, 0, 2*a + (r+2*c) %% 5)
  } else {
    ifelse((2*r+c) %% 8 == 0, 0, ((r %% 6) + 1) * (1 + (c %% 3)) + (7*r + 11*c) %% 9)
  }
  contacts <- function(value) data.frame(bin1=anchor, bin2=anchor+offset, obs=0, expected=0, norm=value)
  list(a=contacts(a), b=contacts(b), anchors=sort(unique(anchor)))
}
rows <- list()
for (profile in c("concordant","heterogeneous")) {
  m <- make_contacts(profile)
  for (seed in c(12345L, 9L)) {
    capture$trials <- list()
    selected <- original$hicrep_tune(m$a, m$b, m$anchors, 1L, 12L, seed)
    for (i in seq_along(capture$trials)) {
      v <- capture$trials[[i]]
      stopifnot(length(v) == 10L)
      rows[[length(rows)+1L]] <- data.frame(profile=profile,seed=seed,h=i-1L,trial=seq_along(v),
                                            scc=v,mean_scc=base::mean(v),selected_h=selected)
    }
  }
}
options(digits=17)
write.table(do.call(rbind,rows), file=args[2], row.names=FALSE, quote=FALSE, sep="\t")

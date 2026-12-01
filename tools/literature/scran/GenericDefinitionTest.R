# Pure expected-definition derivation; no scran installation or registration.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
test.env <- new.env(parent=baseenv())
sys.source(args[[1L]],envir=test.env)
classify <- get(".NonstandardGenericTest",asNamespace("methods"),inherits=FALSE)
before <- list(formals(classify),body(classify))
name <- "summaryMarkerStats"
declared <- quote(function(x, ...) setGeneric("summaryMarkerStats"))
original <- declared
effective <- test.env$original_effective_generic(name,declared)
stopifnot(effective$generated_standard_dispatch,
          identical(effective$definition,quote(function(x, ...) standardGeneric("summaryMarkerStats"))),
          identical(effective$declared_definition,original),identical(declared,original))
standard <- quote(function(x, ...) standardGeneric("summaryMarkerStats"))
effective <- test.env$original_effective_generic(name,standard)
stopifnot(!effective$generated_standard_dispatch,identical(effective$definition,standard))
special <- quote(function(x, ...) { value <- standardGeneric("summaryMarkerStats"); value })
effective <- test.env$original_effective_generic(name,special)
stopifnot(!effective$generated_standard_dispatch,identical(effective$definition,special),
          identical(before,list(formals(classify),body(classify))))
cat("PASS_ORIGINAL_EFFECTIVE_GENERIC_DERIVATION_NO_NAMESPACE_REGISTRATION\n")

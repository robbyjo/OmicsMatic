args <- commandArgs(TRUE)
lock.path <- args[1L]; edition <- args[2L]; archive <- args[3L]; out <- args[4L]
library(scDblFinder)
library(jsonlite)
source(file.path(dirname(lock.path),"original_guard.R"))
lock <- fromJSON(lock.path,simplifyVector=FALSE)
expected <- lock$editions[[edition]]
stopifnot(as.character(getRversion())==expected$r_version,
          as.character(packageVersion("scDblFinder"))==edition)
installed <- installed.packages()
versions <- as.list(installed[,"Version"])
versions <- versions[order(names(versions))]
stopifnot(identical(versions,expected$packages))
prefix <- dirname(dirname(normalizePath(R.home(),mustWork=TRUE)))
stopifnot(all(startsWith(normalizePath(.libPaths(),mustWork=TRUE),paste0(prefix,"/"))))
guard <- original_namespace_guard(archive,out)
stopifnot(guard$function_count==expected$original_definitions)
maps <- readLines("/proc/self/maps",warn=FALSE)
loaded <- sub("^.*?(/.*)$","\\1",maps[grepl("/",maps)])
loaded <- sort(unique(loaded[file.exists(loaded)]))
write_json(list(edition=edition,r_version=as.character(getRversion()),
    packages=versions,libraries=I(.libPaths()),original_namespace=guard,
    original_payload_unchanged=TRUE,probe_loaded_files=I(loaded)),
    file.path(out,"probe.json"),auto_unbox=TRUE,pretty=TRUE)

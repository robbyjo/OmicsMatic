/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

final class HyprcolocOriginal {
    private HyprcolocOriginal() {}
    static final String HELP = """
            hyprcoloc fit-original --betas FILE.tsv[.gz] --ses FILE.tsv[.gz] --out NEW
              [--binary-traits TRAIT1,TRAIT2] [--trait-cor FILE] [--sample-overlap FILE] [--ld FILE]
              [--independent true|false] [--branch-bound true|false] [--selection regional|align|reg.only]
              [--reg-steps N] [--reg-threshold P] [--align-threshold P] [--uniform-priors true|false]
              [--prior-1 P] [--prior-2 P] [--snp-scores true|false] [--rscript PATH] [--r-library DIR] [--timeout SEC]
            Runs the original R package 1.0 in a single region. Beta/SE tables start with variant and named traits.
            Use aligned, identically ordered variants, alleles and units; prior-2 is ONE MINUS the conditional sharing prior.
            """;
    static final Set<String> OPTIONS = Set.of("betas","ses","out","binary-traits","trait-cor","sample-overlap","ld",
            "independent","branch-bound","selection","reg-steps","reg-threshold","align-threshold","uniform-priors",
            "prior-1","prior-2","snp-scores","rscript","r-library","timeout");

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var pins = new LinkedHashMap<String,Impute5Original.Pin>();
        var request = new LinkedHashMap<String,Object>();
        for (String role : List.of("betas","ses","ld","trait-cor","sample-overlap")) {
            if (!role.equals("betas") && !role.equals("ses") && !opts.containsKey(role)) continue;
            Path path = Path.of(FollowupSupport.required(opts,role)).toAbsolutePath().normalize();
            pins.put(role,Impute5Original.Pin.read(path));
            request.put(role,path.toString());
        }
        request.put("selection", opts.getOrDefault("selection","regional"));
        if (!Set.of("regional","align","reg.only").contains(request.get("selection")))
            throw new IOException("--selection accepts regional, align or reg.only");
        for (String key : List.of("branch-bound","snp-scores","uniform-priors","independent"))
            request.put(key,FollowupSupport.bool(opts,key,key.equals("branch-bound")));
        request.put("reg-steps",FollowupSupport.integer(opts,"reg-steps",1,0,Integer.MAX_VALUE));
        for (String key : List.of("prior-1","prior-2","reg-threshold","align-threshold")) {
            if (!opts.containsKey(key)) continue;
            double p=FollowupSupport.number(opts,key,0);
            if (!(p>0 && (key.contains("threshold") ? p<=1 : p<1)))
                throw new IOException("Invalid probability for --"+key);
            request.put(key,p);
        }
        request.put("binary-traits",opts.getOrDefault("binary-traits",""));
        String library = "";
        if (opts.containsKey("r-library")) {
            Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the --r-library containing hyprcoloc 1.0");
            library=lib.toString();
        }
        request.put("library",library);
        Path work=Files.createTempDirectory(out,"original-work-");
        try {
            Path script=Files.writeString(work.resolve("fit.R"), WORKER);
            Path args=Files.writeString(work.resolve("request.json"),new Gson().toJson(request));
            Path log=out.resolve("original.log");
            String runner=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
            int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
            int code=Impute5Original.process(List.of(runner,"--vanilla",script.toAbsolutePath().toString(),
                    args.toAbsolutePath().toString(),out.toAbsolutePath().toString()), log,work,timeout);
            if (code==3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (code!=0) throw new IOException("HyPrColoc failed. Check matrix alignment, finite effects, positive SE, covariance and priors. "+Impute5Original.diagnostic(log));
            var runtime=new LinkedHashMap<String,String>();
            for(String line:Files.readAllLines(out.resolve("runtime.tsv"))) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=2 || runtime.put(fields[0],fields[1])!=null) throw new IOException("Invalid HyPrColoc runtime metadata");
            }
            if (!"1.0".equals(runtime.get("hyprcoloc"))) throw new IOException("Unexpected HyPrColoc release");
            validateOutput(out.resolve("results.tsv"),Long.parseLong(runtime.get("result_rows")),"traits");
            if(Boolean.TRUE.equals(request.get("snp-scores")))
                validateOutput(out.resolve("snp-scores.tsv"),Long.parseLong(runtime.get("score_rows")),"probability");
            Path noted=out.resolve("original-warnings.txt");
            if (Files.exists(noted)) warnings.addAll(Files.readAllLines(noted));
            manifest.put("upstream_runtime",runtime);
            for(var entry:pins.entrySet()) {
                entry.getValue().check();
                manifest.put(entry.getKey()+"_sha256",entry.getValue().sha256());
            }
        } finally { FollowupSupport.removeTree(work); }
    }

    static void validateOutput(Path source,long expected,String required) throws IOException {
        if(expected<0 || (required.equals("traits") && expected==0)) throw new IOException("Empty HyPrColoc result");
        try(var input=Files.newBufferedReader(source);var csv=CSVFormat.TDF.parse(input)) {
            var rows=csv.iterator();
            if(!rows.hasNext()) throw new IOException("Missing HyPrColoc header");
            var head=rows.next().toList();
            if(!head.contains(required) || (required.equals("probability") && !head.equals(List.of("iteration","variant","probability"))))
                throw new IOException("Unexpected HyPrColoc table schema");
            long n=0;
            while(rows.hasNext()) {
                if(rows.next().size()!=head.size()) throw new IOException("Inconsistent HyPrColoc table width");
                n++;
            }
            if(n!=expected) throw new IOException("Truncated or inconsistent HyPrColoc output");
        }
    }

    private static final String WORKER = """
            a <- commandArgs(TRUE); out <- a[2]
            skip <- function(s) { cat(s,"\\n",file=stderr()); quit(save="no",status=3L) }
            if(!requireNamespace("jsonlite",quietly=TRUE)) skip("Select Rscript with the jsonlite package.")
            o <- jsonlite::read_json(a[1],simplifyVector=TRUE)
            if(nzchar(o$library)) .libPaths(c(o$library,.libPaths()))
            if(!requireNamespace("hyprcoloc",quietly=TRUE)) skip("Restore hyprcoloc 1.0 and its dependencies in the selected R library.")
            if(as.character(utils::packageVersion("hyprcoloc"))!="1.0") skip("Select package hyprcoloc 1.0 from upstream tag v1.0.0.")
            input_matrix <- function(file) {
              if(grepl("[.]gz$",file,ignore.case=TRUE)) f <- gzfile(file,"rt",encoding="UTF-8") else f <- base::file(file,"rt",encoding="UTF-8")
              on.exit(close(f))
              d <- withCallingHandlers(utils::read.delim(f,header=TRUE,check.names=FALSE,colClasses="character",
                na.strings=character(),strip.white=FALSE,fill=FALSE,comment.char="",row.names=NULL),
                warning=function(w) stop("Invalid TSV encoding or record structure."))
              if(nrow(d)<1L || ncol(d)<2L) stop("Supply a matrix with labeled axes.")
              ids <- d[[1]]; cols <- names(d)[-1]
              bad <- function(v) anyNA(v) || any(!nzchar(trimws(v))) || any(grepl("[[:cntrl:]]",v)) || anyDuplicated(v)>0L
              if(bad(ids)||bad(cols)) stop("Matrix axes contain missing, blank, control or duplicate labels.")
              raw <- as.matrix(d[-1])
              num <- suppressWarnings(as.numeric(raw))
              if(any(!is.finite(num))) stop("All numeric matrix entries must be finite and available.")
              list(first=names(d)[1],m=matrix(num,nrow=nrow(d),dimnames=list(ids,cols)))
            }
            b <- input_matrix(o$betas); se <- input_matrix(o$ses)
            if(b$first!="variant" || se$first!="variant") stop("Beta and SE tables must start with the column variant.")
            b <- b$m; se <- se$m
            if(!identical(dimnames(b),dimnames(se))) stop("Beta and SE axes differ; harmonize variants, alleles and traits in identical order.")
            if(nrow(b)<2L || ncol(b)<2L || any(se<=0)) stop("Provide at least two variants, two traits and positive standard errors.")
            tr <- colnames(b); ids <- rownames(b)
            binary <- if(nzchar(o[["binary-traits"]])) strsplit(o[["binary-traits"]],",",fixed=TRUE)[[1]] else character()
            if(anyDuplicated(binary) || !all(binary %in% tr)) stop("Each binary trait must name a distinct beta column.")
            opts <- list(effect.est=b,effect.se=se,trait.names=tr,snp.id=ids,binary.outcomes=as.integer(tr %in% binary))
            map <- c("branch-bound"="bb.alg","selection"="bb.selection","reg-steps"="reg.steps",
                     "reg-threshold"="reg.thresh","align-threshold"="align.thresh","prior-1"="prior.1","prior-2"="prior.2",
                     "uniform-priors"="uniform.priors","independent"="ind.traits","snp-scores"="snpscores")
            for(k in names(map)) if(!is.null(o[[k]])) opts[[map[[k]]]] <- o[[k]]
            for(key in c("ld","trait-cor","sample-overlap")) {
              if(is.null(o[[key]])) next
              m <- input_matrix(o[[key]])$m; axis <- if(key=="ld") ids else tr
              if(!identical(rownames(m),axis)||!identical(colnames(m),axis)) stop(paste(key,"row and column IDs must match the analysis axes in exact order."))
              if(!isTRUE(all.equal(m,t(m),tolerance=1e-10)) || any(abs(diag(m)-1)>1e-10) ||
                 any(abs(m)>1) || (key=="sample-overlap" && any(m<0))) stop(paste("Invalid symmetric unit-diagonal",key,"matrix."))
              opts[[switch(key,"ld"="ld.matrix","trait-cor"="trait.cor","sample-overlap"="sample.overlap")]] <- m
            }
            noted <- character()
            independent <- isTRUE(opts$ind.traits) || is.null(opts$trait.cor) || all(opts$trait.cor[lower.tri(opts$trait.cor)]==0)
            if(independent && (!is.null(opts$ld.matrix)||!is.null(opts$sample.overlap)||(!is.null(opts$trait.cor)&&isTRUE(opts$ind.traits))))
              noted <- c(noted,"The original uses its independent-traits path. Supplied correlation, overlap or LD information does not change that likelihood.")
            fit <- withCallingHandlers(do.call(hyprcoloc::hyprcoloc,opts), warning=function(w) {
              noted <<- unique(c(noted,gsub("[\\r\\n]+"," ",conditionMessage(w))));invokeRestart("muffleWarning")
            })
            res <- fit$results
            if(!is.data.frame(res)||!nrow(res)||!("traits" %in% names(res))) stop("Unexpected original result shape.")
            for(k in intersect(names(res),c("posterior_prob","regional_prob","posterior_explained_by_snp"))) {
              v <- as.numeric(as.character(res[[k]])); if(any(!is.na(v)&(!is.finite(v)|v<0|v>1))) stop("Invalid original posterior probability.")
            }
            escape <- function(v) {
              v <- as.character(v); v[is.na(v)] <- "NA"
              enc <- grepl('[\\t\\r\\n"]',v)
              v[enc] <- paste0('"',gsub('"','""',v[enc],fixed=TRUE),'"')
              v
            }
            write_tsv <- function(x,path) {
              strings <- lapply(x,escape)
              writeLines(c(paste(escape(names(x)),collapse="\\t"),
                if(nrow(x)) do.call(paste,c(strings,sep="\\t")) else character()),path,useBytes=TRUE)
            }
            write_tsv(res,file.path(out,"results.tsv"))
            score_n <- 0L
            if(isTRUE(opts$snpscores)) {
              vs <- fit[["snpscores"]]
              if(is.null(vs)) vs <- list() else if(!is.list(vs)) vs <- list(vs)
              scores <- list()
              for(i in seq_along(vs)) {
                v <- vs[[i]]; if(!length(v)) next
                v <- as.numeric(v)
                if(length(v)!=length(ids)||any(!is.finite(v)|v<0|v>1)||abs(sum(v)-1)>1e-6) stop("Invalid original SNP score vector.")
                scores[[length(scores)+1L]] <- data.frame(iteration=i,variant=ids,probability=sprintf("%.17g",v),check.names=FALSE)
              }
              sc <- if(length(scores)) do.call(rbind,scores) else data.frame(iteration=integer(),variant=character(),probability=numeric())
              score_n <- nrow(sc); write_tsv(sc,file.path(out,"snp-scores.tsv"))
              if(!score_n) noted <- c(noted,"The original returned no SNP probabilities for this analysis.")
            }
            if(all(is.na(res$candidate_snp)) || !("candidate_snp" %in% names(res)))
              noted <- c(noted,"No candidate variant was returned under the selected original settings.")
            if(length(noted)) writeLines(noted,file.path(out,"original-warnings.txt"),useBytes=TRUE)
            info <- c(R=as.character(getRversion()),hyprcoloc=as.character(utils::packageVersion("hyprcoloc")),
                      variants=nrow(b),traits=ncol(b),binary_traits=length(binary),independent_path=independent,
                      result_rows=nrow(res),score_rows=score_n)
            writeLines(paste(names(info),info,sep="\\t"),file.path(out,"runtime.tsv"),useBytes=TRUE)
            """;
}

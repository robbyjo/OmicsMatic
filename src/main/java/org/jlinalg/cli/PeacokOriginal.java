/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Local adapter to the published PEACOK association functions. */
final class PeacokOriginal {
    private PeacokOriginal() {}

    static final Set<String> OPTIONS = Set.of("input", "out", "outcome", "genotype", "family", "covariates",
            "sex", "matching-alpha", "seed", "rscript", "r-library", "expected-version", "timeout");
    static final String HELP = """
            peacok associate-original --input DATA.tsv[.gz] --outcome COLUMN --genotype COLUMN
              --family continuous|binary --out NEW [--covariates X,Y] [--expected-version 1.0.7]
              [--sex FEMALE_0_1 --matching-alpha 0.05 --seed 1234] [--rscript PATH --r-library DIR --timeout SEC]
              Runs PEACOK 1.0.7 on input genotype dosages or precollapsed burdens. Binary outcomes use 0/1.
              Optional binary control matching uses the original function, with female=1 and male=0.
              Covariates must be numeric. Supply explicit dummy columns for categorical covariates.
            """;

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts, "input")).toAbsolutePath().normalize();
        var pin = Impute5Original.Pin.read(input);
        String family = FollowupSupport.required(opts, "family");
        if (!Set.of("continuous", "binary").contains(family))
            throw new IOException("--family must be continuous or binary.");
        if (!"1.0.7".equals(opts.getOrDefault("expected-version", "1.0.7")))
            throw new VariantScoreAnalysis.Unavailable("Select published PEACOK 1.0.7. The R003 1.1.3 source is not verified.");
        String outcome = FollowupSupport.required(opts, "outcome");
        String genotype = FollowupSupport.required(opts, "genotype");
        List<String> covariates = opts.containsKey("covariates")
                ? Arrays.stream(opts.get("covariates").split(",", -1)).map(String::trim).toList() : List.of();
        var names = new HashSet<String>();
        names.add(outcome);
        if (!names.add(genotype) || covariates.stream().anyMatch(s -> s.isBlank() || !names.add(s)))
            throw new IOException("Choose distinct outcome, genotype and covariate columns.");
        boolean match = opts.containsKey("sex");
        if ((match && !family.equals("binary")) || (!match && (opts.containsKey("seed") || opts.containsKey("matching-alpha"))))
            throw new IOException("Sex matching is optional for binary outcomes. Specify --sex before setting matching options.");
        String sex = match ? FollowupSupport.required(opts,"sex") : "";
        if (match && (sex.equals(outcome) || sex.equals(genotype)))
            throw new IOException("--sex must be distinct from outcome and genotype.");
        double alpha = FollowupSupport.number(opts,"matching-alpha",0.05);
        if (!(alpha > 0 && alpha <= 1)) throw new IOException("--matching-alpha must be in (0,1].");
        int seed = FollowupSupport.integer(opts,"seed",1234,0,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        String library = "";
        if (opts.containsKey("r-library")) {
            Path lib = Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library containing PEACOK 1.0.7.");
            library = lib.toString();
        }
        var req = new LinkedHashMap<String,Object>();
        req.put("input",input.toString()); req.put("library",library); req.put("family",family);
        req.put("outcome",outcome); req.put("genotype",genotype); req.put("covariates",covariates);
        req.put("sex",sex); req.put("seed",seed); req.put("alpha",alpha);
        Path temp = Files.createTempDirectory(out,"peacok-r-");
        try {
            Path worker = Files.writeString(temp.resolve("associate.R"),WORKER);
            Path request = Files.writeString(temp.resolve("options.json"),new Gson().toJson(req));
            String r = FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
            Path log = out.resolve("original.log");
            int code = Impute5Original.process(List.of(r,"--vanilla",worker.toAbsolutePath().toString(),
                    request.toAbsolutePath().toString(),out.toAbsolutePath().toString(),library),log,temp,timeout);
            if (code == 3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if (code != 0) throw new IOException("PEACOK could not fit the requested model. " + Impute5Original.diagnostic(log));
            var runtime = readRuntime(out);
            if (!"1.0.7".equals(runtime.get("PEACOK")) || !family.equals(runtime.get("family")))
                throw new IOException("Returned PEACOK release or operation differs from the request.");
            checkResult(out.resolve("association.tsv"),Integer.parseInt(runtime.get("complete_samples")));
            Path notes = out.resolve("original-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            pin.check();
            manifest.put("input_sha256",pin.sha256()); manifest.put("original_runtime",runtime);
            manifest.put("outcome",outcome); manifest.put("genotype",genotype); manifest.put("covariates",covariates);
            if(match) { manifest.put("matching_column",sex); manifest.put("matching_alpha",alpha); manifest.put("seed",seed); }
        } finally {
            FollowupSupport.removeTree(temp);
        }
    }

    static void checkResult(Path file,int samples) throws IOException {
        var lines = Files.readAllLines(file);
        if (lines.size()!=2 || !lines.get(0).equals("nSamples\tnCases\tnControls\tp\tbeta\tlower\tupper\tse\tMedCases\tMedControls"))
            throw new IOException("Expected one association row with the original PEACOK statistics.");
        String[] v=lines.get(1).split("\\t",-1);
        if (v.length != 10) throw new IOException("Incomplete PEACOK association row.");
        try {
            int n=Integer.parseInt(v[0]), carriers=Integer.parseInt(v[1]), controls=Integer.parseInt(v[2]);
            if (n!=samples || n<1 || carriers<0 || controls<0 || carriers+controls!=n)
                throw new IOException("The source genotype counts differ from the complete fitting rows.");
            for(int i=3;i<v.length;i++) if(!"NA".equals(v[i]) && !Double.isFinite(Double.parseDouble(v[i])))
                throw new IOException("Nonfinite PEACOK statistic.");
            double p=Double.parseDouble(v[3]);
            if (!(p>=0 && p<=1) || "NA".equals(v[4]) || "NA".equals(v[7]) || Double.parseDouble(v[7])<0)
                throw new IOException("The source returned an unestimable genotype association.");
        } catch (NumberFormatException e) { throw new IOException("The original association has invalid statistics.",e); }
    }

    static final Set<String> PARSE_OPTIONS = Set.of("input","out","field","indicator","codes","min-group","min-total",
            "dictionary","rscript","r-library","expected-version","timeout");
    static final String PARSE_HELP = """
            peacok parse-original --input DATA.tsv[.gz] --field FIELD --indicator ALL|NO_NAN --out NEW
              [--codes character|numeric --dictionary TREE.tsv[.gz] --min-group 10 --min-total 500]
              [--rscript PATH --r-library DIR --expected-version 1.0.7 --timeout SEC]
              First column userID or sample_id, followed by repeated observations of one field.
              A dictionary with coding, meaning, node_id and parent_id enables original hierarchy expansion.
              Output phenotypes.tsv contains participant-level values and counts.tsv contains aggregates.
            """;

    static void parse(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        var pins = new LinkedHashMap<String,Impute5Original.Pin>();
        pins.put("input",Impute5Original.Pin.read(input));
        String version = opts.getOrDefault("expected-version","1.0.7");
        if (!"1.0.7".equals(version)) throw new VariantScoreAnalysis.Unavailable("Select the published 1.0.7 PEACOK parser.");
        String indicator = FollowupSupport.required(opts,"indicator");
        String codes = opts.getOrDefault("codes","character");
        if (!Set.of("ALL","NO_NAN").contains(indicator) || !Set.of("character","numeric").contains(codes))
            throw new IOException("Use --indicator ALL or NO_NAN and --codes character or numeric.");
        String field = FollowupSupport.required(opts,"field");
        if (field.indexOf('#')>=0 || field.chars().anyMatch(Character::isISOControl))
            throw new IOException("--field cannot include a control character or the original # separator.");
        var req = new LinkedHashMap<String,Object>();
        req.put("field",field); req.put("input",input.toString()); req.put("codes",codes); req.put("indicator",indicator);
        req.put("min_group",FollowupSupport.integer(opts,"min-group",10,1,Integer.MAX_VALUE));
        req.put("min_total",FollowupSupport.integer(opts,"min-total",500,1,Integer.MAX_VALUE));
        if (opts.containsKey("dictionary")) {
            Path d=Path.of(opts.get("dictionary")).toAbsolutePath().normalize();
            pins.put("dictionary",Impute5Original.Pin.read(d)); req.put("dictionary",d.toString());
        }
        String library = "";
        if(opts.containsKey("r-library")) {
            Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if(!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library containing PEACOK 1.0.7.");
            library=lib.toString();
        }
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path work=Files.createTempDirectory(out,"peacok-r-");
        try {
            Path worker=work.resolve("parse.R");
            try (var resource=PeacokOriginal.class.getResourceAsStream("/org/jlinalg/peacok/parse.R")) {
                if(resource==null) throw new IOException("Restore the package containing the PEACOK parser worker.");
                Files.copy(resource,worker);
            }
            Path request=Files.writeString(work.resolve("options.json"),new Gson().toJson(req));
            String r=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
            Path log=out.resolve("original.log");
            int code=Impute5Original.process(List.of(r,"--vanilla",worker.toAbsolutePath().toString(),
                    request.toAbsolutePath().toString(),out.toAbsolutePath().toString(),library),log,work,timeout);
            if(code==3) throw new VariantScoreAnalysis.Unavailable(Impute5Original.diagnostic(log));
            if(code!=0) throw new IOException("PEACOK categorical parser failed. "+Impute5Original.diagnostic(log));
            var runtime=readRuntime(out);
            if(!"1.0.7".equals(runtime.get("PEACOK")) || !(opts.containsKey("dictionary")?"tree":"flat").equals(runtime.get("mode")))
                throw new IOException("Returned original release or dictionary mode does not match the request.");
            checkCounts(out,Integer.parseInt(runtime.get("input_rows")),Integer.parseInt(runtime.get("phenotypes")));
            Path notes=out.resolve("original-warnings.txt");
            if(Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            for(var item:pins.entrySet()) {
                item.getValue().check(); manifest.put(item.getKey()+"_sha256",item.getValue().sha256());
            }
            manifest.put("original_runtime",runtime);
        } finally { FollowupSupport.removeTree(work); }
    }

    private static Map<String,String> readRuntime(Path out) throws IOException {
        var runtime = new LinkedHashMap<String,String>();
        for(String line:Files.readAllLines(out.resolve("runtime.tsv"))) {
            String[] pair=line.split("\\t",-1);
            if(pair.length!=2 || runtime.put(pair[0],pair[1])!=null) throw new IOException("Invalid PEACOK runtime metadata.");
        }
        return runtime;
    }

    static void checkCounts(Path out, int n, int p) throws IOException {
        if(n<=0 || p<0) throw new IOException("Invalid parser output dimensions.");
        long[][] totals=new long[p][3];
        List<String> header;
        try (var reader=Files.newBufferedReader(out.resolve("phenotypes.tsv"));
             var csv=org.apache.commons.csv.CSVFormat.TDF.parse(reader)) {
            var it=csv.iterator();
            if(!it.hasNext()) throw new IOException("Missing phenotype matrix.");
            header=it.next().toList();
            if(header.size()!=p+1 || !header.get(0).equals("userID") || new HashSet<>(header).size()!=header.size())
                throw new IOException("Invalid phenotype matrix columns.");
            var ids=new HashSet<String>();
            while(it.hasNext()) {
                var row=it.next();
                if(row.size()!=header.size() || row.get(0).isBlank() || !ids.add(row.get(0)))
                    throw new IOException("Invalid participant or observation width in original output.");
                for(int j=0;j<p;j++) {
                    int col=switch(row.get(j+1)) {case "1" -> 0; case "0" -> 1; case "NA" -> 2;
                        default -> throw new IOException("Invalid original binary phenotype.");};
                    totals[j][col]++;
                }
            }
            if(ids.size()!=n) throw new IOException("Original matrix has a different participant count.");
        }
        try(var reader=Files.newBufferedReader(out.resolve("counts.tsv"));
            var csv=org.apache.commons.csv.CSVFormat.TDF.parse(reader)) {
            var it=csv.iterator();
            if(!it.hasNext() || !it.next().toList().equals(List.of("phenotype","cases","controls","missing")))
                throw new IOException("Unexpected original prevalence table.");
            for(int j=0;j<p;j++) {
                if(!it.hasNext()) throw new IOException("Incomplete prevalence table.");
                var row=it.next();
                if(row.size()!=4 || !header.get(j+1).equals(row.get(0))) throw new IOException("Unaligned prevalence table.");
                for(int k=0;k<3;k++) if(!Long.toString(totals[j][k]).equals(row.get(k+1)))
                    throw new IOException("Prevalence totals differ from the original binary matrix.");
            }
            if(it.hasNext()) throw new IOException("Extra original prevalence rows.");
        }
    }

    static final String WORKER = """
            a <- commandArgs(TRUE)
            skip <- function(m) {message(m);quit(status=3L)}
            if(nzchar(a[3])) .libPaths(c(a[3],.libPaths()))
            if(!requireNamespace("jsonlite",quietly=TRUE)) skip("Install jsonlite in the Rscript library.")
            o <- jsonlite::fromJSON(a[1]); out <- a[2]
            if(!requireNamespace("PEACOK",quietly=TRUE) || as.character(packageVersion("PEACOK"))!="1.0.7")
              skip("Install the authors' PEACOK_1.0.7.tar.gz and its dependencies, then select its R library.")
            con <- if(grepl("[.]gz$",o$input,ignore.case=TRUE)) gzfile(o$input,"rt",encoding="UTF-8") else file(o$input,"rt",encoding="UTF-8")
            d <- tryCatch(withCallingHandlers(read.delim(con,check.names=FALSE,colClasses="character",quote="",
              fill=FALSE,comment.char="",na.strings=c("","NA"),row.names=NULL),
              warning=function(w) stop("Check TSV field counts and UTF-8 encoding.")),finally=close(con))
            cols <- c(o$outcome,o$genotype,o$covariates,if(nzchar(o$sex)) o$sex)
            if(!nrow(d) || anyDuplicated(names(d)) || any(!nzchar(names(d))) || !all(cols %in% names(d)))
              stop("Check the header for missing, blank or repeated column names.")
            numeric_col <- function(key) {
              raw <- d[[key]]; v <- suppressWarnings(as.numeric(raw))
              if(any(!is.na(raw) & !is.finite(v))) stop(paste("Expected finite numeric data or NA in",key))
              v
            }
            y <- numeric_col(o$outcome); g <- numeric_col(o$genotype)
            if(any(g<0,na.rm=TRUE)) stop("Genotype dosages and precollapsed burdens must be nonnegative.")
            if(o$family=="binary" && any(!is.na(y) & !(y %in% 0:1))) stop("Encode binary outcomes as 0, 1 or NA.")
            n <- length(y); cv <- data.frame(row.names=seq_len(n))
            for(k in seq_along(o$covariates)) cv[[paste0("x",k)]] <- numeric_col(o$covariates[k])
            notes <- character(); removed <- 0L; matched <- nzchar(o$sex)
            if(matched) {
              sx <- numeric_col(o$sex)
              if(anyNA(sx) || any(!(sx %in% 0:1))) stop("Supply a 1=female/0=male indicator for every matching row.")
              before <- !is.na(y)
              if(!all(0:1 %in% y)) stop("Matching requires both observed binary outcome classes.")
              sm <- data.frame(userID=seq_len(n),is.female=as.logical(sx))
              ph <- data.frame(userID=seq_len(n),response=y)
              z <- suppressMessages(PEACOK::downsample.by.gender(sm,ph,alpha=o$alpha,seed=o$seed))
              if(!identical(z$userID,seq_len(n))) stop("Original matcher changed row identity.")
              y <- z$response; removed <- sum(before & is.na(y))
            }
            keep <- complete.cases(y,g) & (if(ncol(cv)) complete.cases(cv) else TRUE)
            cv <- cv[keep,,drop=FALSE]; y <- y[keep]; g <- g[keep]
            if(length(unique(y))<2 || length(unique(g))<2) stop("The complete fitting rows need variable genotype and outcome.")
            design <- cbind(1,g,as.matrix(cv))
            if(nrow(design)<=ncol(design) || qr(design)$rank<ncol(design)) stop("Use a full-rank numeric design with residual degrees of freedom.")
            if(n-sum(keep)-removed>0) notes <- c(notes,"Rows with missing outcome, genotype or covariates were excluded after optional matching.")
            result <- withCallingHandlers(
              if(o$family=="continuous") PEACOK::run.continuous(y,g,if(ncol(cv)) cv else NULL)
              # The stock logistic formula uses geno + . unconditionally. Supplying its existing
              # genotype term in data makes . expand without introducing a nuisance predictor.
              else PEACOK::run.logistic(y,g,if(ncol(cv)) cv else data.frame(geno=g)),
              warning=function(w){notes <<- unique(c(notes,gsub("[[:cntrl:]]"," ",conditionMessage(w))));invokeRestart("muffleWarning")})
            keys <- c("nSamples","nCases","nControls","p","beta","lower","upper","se","MedCases","MedControls")
            if(!all(keys %in% names(result)) || !all(vapply(result[keys],length,integer(1))==1) ||
               !all(is.finite(unlist(result[c("p","beta","se")])))) stop("The original package returned an unestimable genotype effect.")
            fmt <- function(v) if(is.na(v)) "NA" else sprintf("%.17g",v)
            writeLines(c(paste(keys,collapse="\\t"),paste(vapply(result[keys],fmt,character(1)),collapse="\\t")),file.path(out,"association.tsv"))
            meta <- c(PEACOK=as.character(packageVersion("PEACOK")),R=R.version.string,family=o$family,
                      input_samples=n,matched_out_controls=removed,complete_samples=sum(keep))
            writeLines(paste(names(meta),meta,sep="\\t"),file.path(out,"runtime.tsv"))
            if(length(notes)) writeLines(notes,file.path(out,"original-warnings.txt"))
            """;
}

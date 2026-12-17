/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** PUMICE model selection, one-gene training and prediction on harmonized dosages. */
final class PumiceCli {
    private PumiceCli() {}
    private static final String HELP = """
            pumice select --cv COMBINED.tsv --out NEW
            pumice fit --dosages X.tsv --expression Y.tsv --sets REGIONS.tsv --source Model_training
                       --rscript EXE [--folds 5] [--timeout 900] --out NEW
            pumice predict --dosages X.tsv --weights weights.tsv --out NEW
              X starts with snp, overlap (0/1), then sample columns (0 to 2 or NA).
              Y starts with gene_id, then the same samples. Use one quantitative response.
              Regions specify type, region and snp_list (semicolon-separated SNP IDs).
              Supply aligned effect alleles and prepared overlaps. Fit requires the original
              PUMICE scripts pinned in docs/literature/pumice.md and caret, dplyr, tibble, glmnet.
              SKIP3. Restore missing files or R packages. FAIL2. Fix inputs or model failures.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = switch (args[0]) {
                case "select" -> Set.of("cv","out");
                case "predict" -> Set.of("dosages","weights","out");
                case "fit" -> Set.of("dosages","expression","sets","source","rscript","folds","timeout","out");
                default -> throw new IllegalArgumentException("Choose select, fit or predict");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("pumice",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("select")) {
                    Pin cv = input(opts,"cv");
                    m.put("cv_sha256",cv.sha256());
                    m.put("genes",select(cv.path(),dir,w));
                    cv.check();
                    return;
                }
                Pin x = input(opts,"dosages");
                m.put("dosages_sha256",x.sha256());
                if (args[0].equals("fit")) fit(opts,x,dir,m,w);
                else {
                    Pin weights = input(opts,"weights");
                    m.put("weights_sha256",weights.sha256());
                    predict(x.path(),weights.path(),dir,m,w);
                    weights.check();
                }
                x.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pumice --help.");
            return 2;
        }
    }

    private record Choice(String type,String region,int penalty,double mse) {}
    private static int select(Path cv, Path dir, List<String> warnings) throws IOException {
        var best = new TreeMap<String,Choice>();
        int missing = 0;
        try (var rows = open(cv,"gene_id","type","region","penalty","cvm_v")) {
            for (var row : rows) {
                String gene = field(row,"gene_id");
                String k = field(row,"penalty"), loss = field(row,"cvm_v");
                if (k.equals("NA") || loss.equals("NA") || loss.equals("NaN")) { missing++; continue; }
                int p = positive(k,"penalty");
                double mse = number(loss,"cvm_v");
                if (p>7 || mse<0) throw new IOException("Use penalty 1..7 and nonnegative validation MSE");
                Choice c = new Choice(field(row,"type"),field(row,"region"),p,mse);
                if (!best.containsKey(gene) || mse < best.get(gene).mse) best.put(gene,c);
            }
        }
        if (best.isEmpty()) throw new IOException("Supply eligible validation results");
        if (missing>0) warnings.add("Excluded " + missing + " rows with missing penalty or validation error.");
        try (var t = output(dir,"selected.tsv","gene_id","type","region","penalty","cvm_v")) {
            for (var e : best.entrySet()) {
                Choice c = e.getValue();
                t.printRecord(e.getKey(),c.type,c.region,c.penalty,c.mse);
            }
        }
        return best.size();
    }

    private record Weight(double beta,double mean,double scale) {}
    private static void predict(Path x, Path model, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Map<String,Weight> weights = new LinkedHashMap<>();
        String gene = null;
        double baseline = 0;
        boolean nonzero = false;
        try (var rows = open(model,"gene_id","snp","weight","center","scale","baseline")) {
            for (var row : rows) {
                String g = field(row,"gene_id"), id = field(row,"snp");
                double b = number(field(row,"baseline"),"baseline");
                if (gene!=null && (!gene.equals(g) || baseline!=b)) throw new IOException("Use one gene and baseline");
                gene = g;
                baseline = b;
                Weight wt = new Weight(number(field(row,"weight"),"weight"),
                        number(field(row,"center"),"center"),number(field(row,"scale"),"scale"));
                if (wt.mean<0 || wt.mean>2 || wt.scale<=0 || weights.put(id,wt)!=null)
                    throw new IOException("Check unique SNPs, dosage center and positive scale");
                nonzero |= wt.beta!=0;
            }
        }
        if (gene==null) throw new IOException("Empty weights");
        if (!nonzero) warnings.add("All coefficients are zero. Predictions equal the fitted baseline.");
        int imputed = 0;
        try (var rows = open(x,"snp","overlap");
             var t = output(dir,"predictions.tsv","gene_id","sample","prediction")) {
            var header = rows.getHeaderNames();
            if (header.size()<3 || !header.subList(0,2).equals(List.of("snp","overlap")))
                throw new IOException("Start dosage header with snp and overlap followed by samples");
            double[] score = new double[header.size()];
            Arrays.fill(score,baseline);
            var seen = new HashSet<String>();
            for (CSVRecord row : rows) {
                String id = field(row,"snp");
                if (!seen.add(id) || !Set.of("0","1").contains(field(row,"overlap")))
                    throw new IOException("Check unique SNPs and binary overlap flags");
                Weight wt = weights.remove(id);
                for (int j=2;j<header.size();j++) {
                    String s = field(row,header.get(j));
                    if (s.equals("NA")) { if (wt!=null) imputed++; continue; }
                    double value = number(s,"dosage");
                    if (value<0 || value>2) throw new IOException("Use dosages in [0,2] or NA");
                    if (wt!=null) score[j] += (value-wt.mean)/wt.scale*wt.beta;
                }
            }
            if (!weights.isEmpty()) throw new IOException("Missing model SNP " + weights.keySet().iterator().next());
            for (int j=2;j<header.size();j++) {
                if (!Double.isFinite(score[j])) throw new IOException("Nonfinite prediction");
                t.printRecord(gene,header.get(j),score[j]);
            }
            manifest.put("samples",score.length-2);
            manifest.put("imputed",imputed);
        }
        if (imputed>0) warnings.add("Used training means for " + imputed + " missing model dosages.");
    }

    private static void fit(Map<String,String> opts, Pin x, Path dir, Map<String,Object> m, List<String> w)
            throws Exception {
        Pin y = input(opts,"expression"), sets = input(opts,"sets");
        Path source = Path.of(FollowupSupport.required(opts,"source")).toAbsolutePath().normalize();
        Pin nested = Pin.read(source.resolve("PUMICE.nested_cv.R"));
        Pin compute = Pin.read(source.resolve("PUMICE.compute_weights.R"));
        if (!nested.sha256().equals("b1422be39702166c3af277a3629c7dcc6d2c7640d30ab5b42f747605580ccb6a")
                || !compute.sha256().equals("6f53db0bae383c46b024c5fd76fbef17c20e90cc7bbe847b52d1287b1e80a236"))
            throw new IOException("Restore byte-exact PUMICE a9cf13b Model_training scripts, including line endings");
        int folds = FollowupSupport.integer(opts,"folds",5,3,100);
        int timeout = FollowupSupport.integer(opts,"timeout",900,1,86400);
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
        m.put("folds",folds);
        m.put("expression_sha256",y.sha256());
        m.put("sets_sha256",sets.sha256());
        m.put("nested_sha256",nested.sha256());
        m.put("compute_sha256",compute.sha256());
        Path script = dir.resolve("fit.R"), log = dir.resolve("fit.log");
        Path localNested = Files.copy(nested.path(),dir.resolve("nested.R"));
        Path localCompute = Files.copy(compute.path(),dir.resolve("compute.R"));
        if (!FollowupSupport.hash(localNested).equals(nested.sha256())
                || !FollowupSupport.hash(localCompute).equals(compute.sha256()))
            throw new IOException("PUMICE source changed during preparation");
        Files.writeString(script,SCRIPT);
        int rc = process(List.of(exe,"--vanilla",script.toAbsolutePath().toString(),localNested.toAbsolutePath().toString(),
                localCompute.toAbsolutePath().toString(),Integer.toString(folds),x.path().toString(),y.path().toString(),
                sets.path().toString()),log,dir,timeout);
        for (Pin p : List.of(nested,compute,y,sets)) p.check();
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Install caret, glmnet, dplyr and tibble for this Rscript");
        if (rc!=0) throw new IOException("Check PUMICE inputs and model fit. " + diagnostic(log));
        if (!Files.isRegularFile(dir.resolve("cv.tsv")) || !Files.isRegularFile(dir.resolve("weights.tsv")))
            throw new IOException("PUMICE did not produce validation scores and weights");
        select(dir.resolve("cv.tsv"),dir,w);
        predict(x.path(),dir.resolve("weights.tsv"),dir,m,w);
        Files.delete(script);
        Files.delete(localNested);
        Files.delete(localCompute);
        if (Files.exists(dir.resolve("warnings.txt")))
            w.add("R reported warnings or a fallback. Review warnings.txt and fit.log before interpreting these results.");
    }

    private static final String SCRIPT = """
            a <- commandArgs(TRUE)
            deps <- c("caret","glmnet","dplyr","tibble")
            if (!all(vapply(deps,requireNamespace,logical(1),quietly=TRUE))) quit(status=3)
            suppressPackageStartupMessages({library(dplyr); library(tibble); library(glmnet)})
            createFolds <- caret::createFolds
            for (p in deps) cat(p,as.character(packageVersion(p)),"\\n")
            options(warn=1)
            warn <- function(s) cat(s,"\\n",file="warnings.txt",append=TRUE)
            # Keep the upstream mean-prediction fallback visible even when tryCatch consumes the error.
            cv.glmnet <- function(...) withCallingHandlers(glmnet::cv.glmnet(...),error=function(e) warn(conditionMessage(e)))
            glmnet <- function(...) withCallingHandlers(glmnet::glmnet(...),error=function(e) warn(conditionMessage(e)))
            readtab <- function(path) {
              d <- read.delim(path,check.names=FALSE,colClasses="character",na.strings=NULL,fill=FALSE,row.names=NULL)
              stopifnot(nrow(d)>0,!anyDuplicated(names(d)),all(nzchar(names(d))))
              d
            }
            writeout <- function(x,f) write.table(x,f,sep="\\t",row.names=FALSE,quote=FALSE)
            ident <- function(v) all(grepl("^[A-Za-z0-9_.:+-]+$",v)) && all(v!="NA")
            x <- readtab(a[4]); y <- readtab(a[5]); regs <- readtab(a[6])
            opt <- list(fold=as.integer(a[3]),type="prepared",out=".",file_num=1,total_file_num=1)
            stopifnot(ident(x$snp),!anyDuplicated(x$snp),ident(y$gene_id),nrow(y)==1,
                      identical(names(x)[1:2],c("snp","overlap")),names(y)[1]=="gene_id",
                      identical(names(x)[-(1:2)],names(y)[-1]),ncol(x)-2>=4*opt$fold,
                      all(x$overlap %in% c("0","1")),all(c("type","region","snp_list") %in% names(regs)),
                      ident(regs$type),ident(regs$region),!anyDuplicated(regs[c("type","region")]))
            sample_overlap <- as.character(seq_len(ncol(x)-2))
            sample_conversion <- data.frame(sample_ID=sample_overlap)
            geno_bed <- data.frame(snpid=x$snp,overlap=as.integer(x$overlap))
            geno <- x[-(1:2)]
            geno[] <- lapply(geno,function(v) {
              z <- as.numeric(replace(v,v=="NA",NA_character_))
              stopifnot(all(v=="NA" | (is.finite(z) & z>=0 & z<=2)))
              z
            })
            expression <- y[-1]
            expression[] <- lapply(expression,as.numeric)
            stopifnot(all(is.finite(unlist(expression))),sd(unlist(expression))>0)
            names(geno) <- names(expression) <- sample_overlap
            rownames(geno) <- x$snp
            rownames(expression) <- y$gene_id
            map <- data.frame(origin_id=regs$region,gene_id=y$gene_id,snp_list=regs$snp_list)
            for (v in map$snp_list) {
              ids <- strsplit(v,";",fixed=TRUE)[[1]]
              stopifnot(length(ids)>1,paste(ids,collapse=";")==v,!anyDuplicated(ids),all(ids %in% x$snp),
                        any(x$overlap[match(ids,x$snp)]=="0"))
            }
            nested <- readLines(a[1]); compute <- readLines(a[2])
            run <- function(src,lo,hi) eval(parse(text=src[lo:hi]),envir=.GlobalEnv)
            run(nested,16,24)
            run(nested,134,231)
            penalties <- run(nested,397,424)
            colnames(penalties) <- rownames(geno)
            withCallingHandlers(run(nested,439,572),warning=function(e) warn(conditionMessage(e)))
            unlink("result_cv_prepared_1.1.txt")
            stopifnot(nrow(summ_result)==nrow(map)*7,all(is.finite(summ_result$cvm_v)))
            summ_result$type <- rep(regs$type,each=7)
            writeout(summ_result,"cv.tsv")
            # The original compute_weights script selects from serialized validation scores.
            pumice_int_total <- read.delim("cv.tsv",colClasses=c("character","character","character",rep(NA,11)))
            run(compute,315,315)
            i <- 1
            chosen <- which(regs$type==pumice_int_total$type & regs$region==pumice_int_total$region)
            stopifnot(length(chosen)==1)
            geno_subset <- geno[strsplit(map$snp_list[chosen],";",fixed=TRUE)[[1]],,drop=FALSE]
            expression_subset <- expression
            run(compute,133,183)
            run(compute,384,388)
            withCallingHandlers(run(compute,438,483),warning=function(e) warn(conditionMessage(e)))
            stopifnot(is.finite(best_lambda),length(best_lambda)==1,all(is.finite(cvm_testing)),all(is.finite(prediction_testing[,1])),nrow(prediction_testing)==ncol(geno))
            b <- as.matrix(alpha.fit$beta)
            id <- rownames(b)
            writeout(data.frame(gene_id=y$gene_id,snp=id,weight=b[,1],center=center_x_train_all[id],
                                scale=sd_x_train_all[id],baseline=as.numeric(center_y_train+alpha.fit$a0)),
                     "weights.tsv")
            writeout(data.frame(lambda=lambda_list,mse=cvm_testing,selected=lambda_list==best_lambda),"lambda.tsv")
            """;
}

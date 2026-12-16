/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.integer;

/** R021 paired human RNA and ATAC counts, via the authors' EmptyDropsMultiome first release. */
final class EmptyDropMultiomeCli {
    private EmptyDropMultiomeCli() {}

    static final String SOURCE_SHA256 = "77b280ec9ca88fe684de7311d912f506085aa0621020c4678adab7732e62b672";
    private static final String COMMIT = "a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd";
    private static final Pattern BARCODE = Pattern.compile("[A-Za-z0-9_.:+-]+");
    private static final String HELP = """
            emptydropmultiome call --rna RNA.tsv --atac ATAC.tsv --source-file upstream.tar.gz
              --rscript EXE --out NEW [--seed 42] [--fdr 0.001] [--timeout 3600]
              [--niter-rna 10000] [--niter-atac 25000]
              Supply unfiltered sparse counts (barcode, feature, count) in tab-separated columns,
              grouped by barcode, with the same barcode set. Gzip is supported.
              Call if the upstream FDR_multi is strictly below --fdr. Thresholds are fitted by R.
              Requires MarioniLab/EmptyDropsMultiome first_release, DropletUtils and dependencies.
              SKIP3. Restore missing inputs or runtime using docs/literature/emptydropmultiome.md.
              FAIL2. Correct invalid inputs or provider errors. Retry with a new --out.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!"call".equals(args[0])) throw new IllegalArgumentException("Use emptydropmultiome call");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("rna","atac","source-file","rscript","out","seed","fdr","timeout","niter-rna","niter-atac"));
            return VariantScoreAnalysis.execute("emptydropmultiome","call",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See emptydropmultiome --help.");
            return 2;
        }
    }

    // Stream barcode groups, so a full dense feature by droplet table never enters the Java heap.
    static Map<String,Integer> prepare(Path file, Path scratch, String name) throws IOException {
        Map<String,Integer> features = new HashMap<>(), totals = new LinkedHashMap<>();
        Set<Integer> seen = new HashSet<>();
        String current = null;
        int sum = 0;
        try (var input = open(file,"barcode","feature","count");
             var triples = Files.newBufferedWriter(scratch.resolve(name+".tsv"))) {
            for (var row : input) {
                String barcode = field(row,"barcode");
                if (!barcode.equals(current)) {
                    if (!BARCODE.matcher(barcode).matches()) throw new IOException("Invalid barcode in " + name);
                    if (totals.putIfAbsent(barcode,0)!=null) throw new IOException("Group all rows by barcode in " + name);
                    current = barcode;
                    seen.clear();
                    sum = 0;
                }
                int feature = features.computeIfAbsent(field(row,"feature"),k -> features.size()+1);
                if (!seen.add(feature)) throw new IOException("Duplicate barcode and feature in " + name);
                String text = field(row,"count");
                int count;
                try { count = Integer.parseInt(text); }
                catch (NumberFormatException e) { throw new IOException("Use integer counts in " + name); }
                if (count<0 || count>Integer.MAX_VALUE-sum) throw new IOException("Negative count or overflowing total in " + name);
                sum += count;
                totals.put(barcode,sum);
                triples.write(feature + "\t" + totals.size() + "\t" + count + "\n");
            }
        }
        if (features.size()<2 || totals.size()<3 || Collections.max(totals.values())==0)
            throw new IOException("Supply unfiltered counts with at least two features and three droplets for " + name);
        Files.write(scratch.resolve(name+".ids"),totals.keySet());
        return totals;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        int seed = integer(opts,"seed",42,0,Integer.MAX_VALUE);
        int rnaN = integer(opts,"niter-rna",10000,1,Integer.MAX_VALUE-1);
        int atacN = integer(opts,"niter-atac",25000,1,Integer.MAX_VALUE-1);
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        double threshold = FollowupSupport.number(opts,"fdr",0.001);
        if (!(threshold>0 && threshold<=1)) throw new IOException("Use --fdr in (0,1]");
        Pin rna = input(opts,"rna"), atac = input(opts,"atac");
        m.put("counts_sha256",Map.of("rna",rna.sha256(),"atac",atac.sha256()));
        Path scratch = Files.createDirectory(dir.resolve("provider"));
        var rt = prepare(rna.path(),scratch,"rna");
        var at = prepare(atac.path(),scratch,"atac");
        if (!rt.keySet().equals(at.keySet())) throw new IOException("Supply matching RNA and ATAC barcode sets");
        Pin source = input(opts,"source-file"), rscript = input(opts,"rscript");
        Path archive = Files.copy(source.path(),scratch.resolve("upstream.tar.gz"));
        if (!SOURCE_SHA256.equals(FollowupSupport.hash(archive)))
            throw new IOException("Use the exact first_release archive specified in docs/literature/emptydropmultiome.md");
        Path script = Files.writeString(scratch.resolve("run.R"),SCRIPT);
        m.put("script_sha256",FollowupSupport.hash(script));
        m.put("engine","MarioniLab/EmptyDropsMultiome first_release " + COMMIT);
        m.put("droplets",rt.size());
        m.put("seed",seed);
        m.put("niter_rna",rnaN);
        m.put("niter_atac",atacN);
        m.put("fdr_cutoff_exclusive",threshold);
        Path log = dir.resolve("provider.log");
        int code = process(List.of(rscript.path().toString(),"--vanilla","run.R",
                Integer.toString(seed),Integer.toString(rnaN),Integer.toString(atacN)),log,scratch,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install the R dependencies. " + diagnostic(log));
        if (code!=0) throw new IOException("EmptyDropsMultiome failed. Check unfiltered counts. " + diagnostic(log));
        for (Pin pin : List.of(rna,atac,source,rscript)) pin.check();
        warnings.add("R021 reports version 1.0.0. The authors' public first_release declares 0.0.0.9000. "
                + "Review thresholds.tsv and provider.log before interpreting these calls.");
        Path notes = scratch.resolve("warnings.txt");
        if (Files.exists(notes)) warnings.add("R diagnostics. " + Files.readString(notes).strip());
        validateThresholds(scratch.resolve("thresholds.tsv"));
        for (String name : List.of("thresholds.tsv","versions.tsv","droplets.tsv")) {
            Path p = scratch.resolve(name);
            if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing provider output " + name);
            Files.move(p,dir.resolve(name));
        }
        m.put("called",calls(dir,rt,at,threshold,warnings));
        FollowupSupport.removeTree(scratch);
    }

    private static void validateThresholds(Path file) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Missing fitted thresholds");
        var expected = new HashSet<>(List.of("k_means_slope","k_means_intercept","higher_intercept",
                "lower_intercept","lower_rna","lower_atac","barhop_rna","barhop_atac"));
        try (var rows = open(file,"parameter","value")) {
            for (var row : rows) {
                if (!expected.remove(field(row,"parameter"))) throw new IOException("Unexpected fitted parameter");
                number(field(row,"value"),"fitted parameter");
            }
        }
        if (!expected.isEmpty()) throw new IOException("Incomplete fitted thresholds");
    }

    private static double probability(String s) throws IOException {
        if (s.equals("NA")) return Double.NaN;
        double value = number(s,"probability");
        if (value<0 || value>1) throw new IOException("Invalid provider probability");
        return value;
    }

    static int calls(Path dir, Map<String,Integer> rna, Map<String,Integer> atac, double cutoff,
                     List<String> warnings) throws IOException {
        Set<String> seen = new HashSet<>();
        int called=0, limited=0;
        try (var rows = open(dir.resolve("droplets.tsv"),"barcode","Total_RNA","Total_chromatin",
                "PValue_RNA","PValue_chromatin","PValue_multi","FDR","FDR_multi","above_ambiguous");
             var out = VariantScoreAnalysis.output(dir,"calls.tsv","barcode","FDR_multi","called")) {
            for (var row : rows) {
                String id = field(row,"barcode");
                if (!seen.add(id) || !rna.containsKey(id) || number(field(row,"Total_RNA"),"RNA total")!=rna.get(id)
                        || number(field(row,"Total_chromatin"),"ATAC total")!=atac.get(id))
                    throw new IOException("Provider returned duplicate, unknown or mismatched droplet");
                double p = probability(field(row,"PValue_RNA")), q = probability(field(row,"PValue_chromatin"));
                double pooled = probability(field(row,"PValue_multi"));
                if (Double.isNaN(p+q)!=Double.isNaN(pooled) || Math.abs((p+q)/2-pooled)>1e-12)
                    throw new IOException("Invalid combined P value");
                double adjusted = probability(field(row,"FDR")), fdr = probability(field(row,"FDR_multi"));
                String above = field(row,"above_ambiguous");
                if (!Set.of("0","1").contains(above) || Double.isNaN(adjusted)
                        || fdr!=(above.equals("1") ? 0 : adjusted)) throw new IOException("Invalid final FDR");
                if ("1".equals(field(row,"Limited_RNA")) || "1".equals(field(row,"Limited_chromatin"))) limited++;
                if (fdr<cutoff) called++;
                out.printRecord(id,field(row,"FDR_multi"),fdr<cutoff);
            }
        }
        if (seen.size()!=rna.size()) throw new IOException("Provider omitted droplets");
        if (limited>0) warnings.add(limited + " droplets reached a Monte Carlo limit. "
                + "Consider increasing --niter-rna or --niter-atac for decisions near the cutoff.");
        return called;
    }

    private static final String SCRIPT = """
            args <- as.integer(commandArgs(trailingOnly=TRUE))
            pkgs <- c("DropletUtils","Matrix","ggplot2","mixtools","S4Vectors")
            missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
            if (length(missing)) {
                message("Missing R packages: ", paste(missing, collapse=", "))
                quit(status=3)
            }
            write_tsv <- function(d, file)
                write.table(d,file,sep="\\t",quote=FALSE,row.names=FALSE)
            utils::untar("upstream.tar.gz",tar="internal",exdir="src")
            base <- file.path("src","EmptyDropsMultiome-a1b1bbbd55a19c4306ef6e8c438a25e979b3cedd")
            version <- read.dcf(file.path(base,"DESCRIPTION"))[1,"Version"]
            write_tsv(data.frame(package=c("R","EmptyDropsMultiome",pkgs),
                version=c(as.character(getRversion()), version, vapply(pkgs, function(p)
                    as.character(packageVersion(p)), character(1)))),"versions.tsv")
            up <- new.env()
            # globals.R only declares variable names for package checking.
            for (f in list.files(file.path(base,"R"),pattern="[.]R$",full.names=TRUE))
                if (basename(f)!="globals.R") sys.source(f,envir=up)
            counts <- function(name) {
                id <- readLines(paste0(name,".ids"))
                a <- scan(paste0(name,".tsv"),list(integer(),integer(),numeric()),quiet=TRUE)
                Matrix::sparseMatrix(i=a[[1]],j=a[[2]],x=a[[3]],dimnames=list(NULL,id))
            }
            rna <- counts("rna")
            atac <- counts("atac")
            pdf(NULL)
            set.seed(args[1])
            note <- function(w) cat(conditionMessage(w),"\\n",file="warnings.txt",append=TRUE)
            ans <- withCallingHandlers(up$emptydrops_multiome(count_matrix_rna=rna,
                count_matrix_atac=atac, seed=args[1], niter_rna=args[2], niter_atac=args[3],
                verbose=FALSE),warning=note,message=note)
            dev.off()
            fmt <- function(x) {
                stopifnot(!any(is.nan(x)),!any(is.infinite(x)))
                ifelse(is.na(x),"NA",sprintf("%.17g",as.numeric(x)))
            }
            meta <- unlist(S4Vectors::metadata(ans))
            write_tsv(data.frame(parameter=names(meta),value=fmt(meta)),"thresholds.tsv")
            tab <- as.data.frame(ans)
            stopifnot(identical(as.character(tab$Row.names),rownames(ans)))
            names(tab)[1] <- "barcode"
            tab[-1] <- lapply(tab[-1],fmt)
            write_tsv(tab,"droplets.tsv")
            """;
}

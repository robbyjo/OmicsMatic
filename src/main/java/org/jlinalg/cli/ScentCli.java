/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P153 BMMC statistical benchmark. Human numeric matrices and caller-provided candidate pairs. */
final class ScentCli {
    private ScentCli() {}
    private static final String HELP = """
            scent fit --cells CELLS --rna RNA --atac ATAC --pairs PAIRS --rscript PATH --out NEW
              CELLS columns are cell, cell_type, nUMI, nMito. Supply complete library totals.
              RNA and ATAC start with gene and peak respectively, followed by one column per cell.
              PAIRS columns are cell_type, gene, peak. Counts must be nonnegative integers.
              --seed 1 --max-resamples 25000 (500, 2500 or 25000) --keep-draws false --timeout 86400
              Use SCENT 1.0.0 and R boot. Positive counts define accessible cells.
              Check exclusions, stochastic uncertainty and per-type testing scope before interpretation.
            scent score --draws draws.tsv --out NEW
              Native Java. Columns are cell_type, gene, peak, beta, replicate and boot_beta.
              Use the final round per pair, numbered from 1. Preserve complete testing families.
            SKIP3. Restore missing inputs or install SCENT 1.0.0 and dependencies where permitted.
            FAIL2. Check inputs, provider or settings and retry with a new --out.
            See docs/literature/scent.md for statistical scope and comparison details.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("cells","rna","atac","pairs","rscript","out","seed","timeout","max-resamples","keep-draws");
                case "score" -> Set.of("draws","out");
                default -> throw new IllegalArgumentException("Choose fit or score");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("scent", args[0], opts, out, err, (dir,m,w) -> {
                if (args[0].equals("fit")) fit(opts,dir,m,w);
                else score(opts,dir,m,w);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scent --help.");
            return 2;
        }
    }

    record Key(String type, String gene, String peak) {
        static Key read(CSVRecord row) throws IOException {
            return new Key(id(row,"cell_type"),id(row,"gene"),id(row,"peak"));
        }
    }
    record Cell(int type, int nUMI, int nMito) {}
    record Pair(Key key, int group, int gene, int peak) {}
    private static final class Result {
        final Key key;
        final double beta;
        final String se, z, p;
        int reps, lower;
        double adjusted;
        Result(Key key, double beta, String se, String z, String p) {
            this.key = key;
            this.beta = beta;
            this.se = se;
            this.z = z;
            this.p = p;
        }
        void add(int replicate, double estimate) throws IOException {
            if (replicate != ++reps) throw new IOException("Number replicates consecutively from 1 for " + key);
            if (2 * beta - estimate <= 0) lower++;
        }
        double basicP() { return basic(reps,lower); }
    }

    static double basic(int n, int lower) {
        if (n < 2 || lower < 0 || lower > n) throw new IllegalArgumentException("Supply at least two valid draws per pair");
        return 2.0 * Math.max(1,Math.min(lower,n-lower)) / n;
    }

    private static void emit(Path dir, Collection<Result> results, Map<String,Object> m) throws IOException {
        Map<String,List<Result>> families = new LinkedHashMap<>();
        for (var row : results) families.computeIfAbsent(row.key.type,k -> new ArrayList<>()).add(row);
        for (var family : families.values()) {
            family.sort(Comparator.comparingDouble(Result::basicP));
            double bound = 1;
            for (int rank = family.size(); rank > 0; rank--) {
                var row = family.get(rank-1);
                bound = Math.min(bound,row.basicP() * family.size() / rank);
                row.adjusted = bound;
            }
        }
        try (var table = output(dir,"scores.tsv","cell_type","gene","peak","beta","se","z","p","replicates",
                "boot_basic_p","signed_log10","FDR","family_size")) {
            for (var r : results) {
                double probability = r.basicP();
                double signed = probability == 1 ? 0 : (r.beta < 0 ? 1 : -1) * Math.log10(probability);
                table.printRecord(r.key.type,r.key.gene,r.key.peak,r.beta,r.se,r.z,r.p,r.reps,
                        probability,signed,r.adjusted,families.get(r.key.type).size());
            }
        }
        m.put("scored",results.size());
        m.put("correction","BH per cell type across scored pairs");
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        Pin draws = input(opts,"draws");
        Map<Key,Result> rows = new LinkedHashMap<>();
        try (var table = open(draws.path(),"cell_type","gene","peak","beta","replicate","boot_beta")) {
            for (var row : table) {
                Key key = Key.read(row);
                double beta = number(field(row,"beta"),"beta");
                Result r = rows.computeIfAbsent(key,k -> new Result(k,beta,"NA","NA","NA"));
                if (beta != r.beta) throw new IOException("Use one observed beta for " + key);
                r.add(positive(field(row,"replicate"),"replicate"),number(field(row,"boot_beta"),"boot_beta"));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply final-round bootstrap estimates");
        draws.check();
        m.put("draws_sha256",draws.sha256());
        emit(dir,rows.values(),m);
        w.add("WARNING. Standard errors and Wald tests require the fitted model. FDR covers the supplied pairs per cell type.");
    }

    private static String id(CSVRecord r, String key) throws IOException {
        String s = field(r,key);
        if (!s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Remove outer whitespace and control characters from " + key + " at record " + r.getRecordNumber());
        return s;
    }

    private static int count(String value, String key) throws IOException {
        double v = number(value,key);
        if (v < 0 || v != Math.rint(v) || v > Integer.MAX_VALUE)
            throw new IOException("Expected a nonnegative integer for " + key);
        return (int)v;
    }

    private static List<Pair> prepare(Pin cells, Pin rna, Pin atac, Pin pairs, Path scratch) throws IOException {
        Map<String,Cell> metadata = new TreeMap<>();
        Map<String,Integer> groups = new LinkedHashMap<>(), genes = new LinkedHashMap<>(), peaks = new LinkedHashMap<>();
        try (var t = open(cells.path(),"cell","cell_type","nUMI","nMito")) {
            for (var r : t) {
                String name = id(r,"cell"), type = id(r,"cell_type");
                int total = count(field(r,"nUMI"),"nUMI"), mito = count(field(r,"nMito"),"nMito");
                if (total == 0 || mito > total) throw new IOException("Require nUMI > 0 and nMito <= nUMI for " + name);
                int group = groups.computeIfAbsent(type,k -> groups.size()+1);
                if (metadata.put(name,new Cell(group,total,mito)) != null) throw new IOException("Duplicate cell " + name);
            }
        }
        try (var t = output(scratch,"cells.tsv","type","nUMI","nMito")) {
            for (var c : metadata.values()) t.printRecord(c.type,c.nUMI,c.nMito);
        }
        var requests = new ArrayList<Pair>();
        var seen = new HashSet<Key>();
        try (var t = open(pairs.path(),"cell_type","gene","peak");
             var index = output(scratch,"pairs.tsv","type","gene","peak")) {
            for (var row : t) {
                Key k = Key.read(row);
                if (!seen.add(k)) throw new IOException("Duplicate pair " + k);
                Integer group = groups.get(k.type);
                if (group == null) throw new IOException("Unknown cell type " + k.type);
                int g = genes.computeIfAbsent(k.gene,s -> genes.size()+1);
                int p = peaks.computeIfAbsent(k.peak,s -> peaks.size()+1);
                requests.add(new Pair(k,group,g,p));
                index.printRecord(group,g,p);
            }
        }
        if (requests.isEmpty()) throw new IOException("Supply at least one candidate pair");
        matrix(rna,metadata,genes,"gene",scratch.resolve("rna.tsv"));
        matrix(atac,metadata,peaks,"peak",scratch.resolve("atac.tsv"));
        return requests;
    }

    private static void matrix(Pin file, Map<String,Cell> cells, Map<String,Integer> ids, String column, Path dest) throws IOException {
        var seen = new HashSet<String>();
        try (var t = open(file.path(),column); var w = Files.newBufferedWriter(dest)) {
            var headers = t.getHeaderNames();
            if (!column.equals(headers.get(0)) || !new HashSet<>(headers.subList(1,headers.size())).equals(cells.keySet()))
                throw new IOException("Start with " + column + " followed by all cell IDs exactly once");
            for (var row : t) {
                String name = id(row,column);
                if (!seen.add(name)) throw new IOException("Duplicate " + column + " " + name);
                Integer feature = ids.get(name);
                if (feature != null) w.write(feature.toString());
                for (var entry : cells.entrySet()) {
                    int x = count(field(row,entry.getKey()),column + " count");
                    if (column.equals("gene") && x > entry.getValue().nUMI)
                        throw new IOException("RNA count exceeds nUMI for " + entry.getKey());
                    if (feature != null) {
                        w.write('\t');
                        w.write(Integer.toString(x));
                    }
                }
                if (feature != null) w.newLine();
            }
        }
        for (String name : ids.keySet()) if (!seen.contains(name)) throw new IOException("Missing " + column + " " + name);
    }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        int seed = FollowupSupport.integer(opts,"seed",1,0,Integer.MAX_VALUE);
        int limit = FollowupSupport.integer(opts,"max-resamples",25000,500,25000);
        if (limit != 500 && limit != 2500 && limit != 25000)
            throw new IOException("Use --max-resamples 500, 2500 or 25000");
        boolean save = FollowupSupport.bool(opts,"keep-draws",false);
        int timeout = positive(opts.getOrDefault("timeout","86400"),"timeout");
        Pin cells = input(opts,"cells"), rna = input(opts,"rna"), atac = input(opts,"atac"), pairs = input(opts,"pairs");
        Path scratch = Files.createDirectory(dir.resolve("provider"));
        var requests = prepare(cells,rna,atac,pairs,scratch);
        Pin exe = input(opts,"rscript");
        var pins = Map.of("cells",cells,"rna",rna,"atac",atac,"pairs",pairs,"rscript",exe);
        pins.forEach((k,v)->m.put(k+"_sha256",v.sha256()));
        m.put("script_sha256",FollowupSupport.hash(Files.writeString(scratch.resolve("fit.R"),SCRIPT)));
        m.put("study_commit","8096f6548b112f97f0f2eb739f25c6c9dbdba8b4");
        m.put("seed",seed);
        m.put("max_resamples",limit);
        m.put("pairs",requests.size());
        Path log = dir.resolve("provider.log");
        int code = process(List.of(exe.path().toString(),"--vanilla","fit.R",String.valueOf(seed),String.valueOf(limit)),log,scratch,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable("Install SCENT 1.0.0, boot and dependencies for this Rscript. " + diagnostic(log));
        if (code != 0) throw new IOException("SCENT failed. Verify R configuration and counts. " + diagnostic(log));
        for (var p : pins.values()) p.check();
        if (!Files.isRegularFile(scratch.resolve("versions.txt")) || !Files.isRegularFile(scratch.resolve("fits.tsv"))
                || !Files.isRegularFile(scratch.resolve("draws.tsv"))
                || !Files.readString(scratch.resolve("versions.txt")).replace("\r\n","\n").startsWith("SCENT 1.0.0\n"))
            throw new IOException("Incomplete SCENT 1.0.0 result. Check the Rscript executable");
        Files.copy(scratch.resolve("versions.txt"), dir.resolve("versions.txt"));
        if (Files.size(log) > 0) warnings.add("WARNING. Review R diagnostics in provider.log. " + diagnostic(log));
        if (limit < 25000) warnings.add("WARNING. Intermediate benchmark round. Final P153 BMMC scoring allows 25000 resamples.");
        readFits(dir,scratch,requests,limit,save,m,warnings);
        FollowupSupport.removeTree(scratch);
    }

    private static void readFits(Path dir, Path scratch, List<Pair> requests, int limit, boolean save,
                                 Map<String,Object> m, List<String> warnings) throws Exception {
        var results = new ArrayList<Result>();
        int current = 0, failed = 0;
        try (var table = open(scratch.resolve("fits.tsv"),"index","n","rna","atac","status","beta","se","z","p","reps","basic");
             var estimates = open(scratch.resolve("draws.tsv"),"index","replicate","value");
             var audit = output(dir,"audit.tsv","cell_type","gene","peak","n","rna_positive","atac_positive","status");
             var draws = save ? output(dir,"draws.tsv","cell_type","gene","peak","beta","replicate","boot_beta") : null) {
            var iterator = estimates.iterator();
            for (var row : table) {
                if (++current > requests.size() || current != positive(field(row,"index"),"index"))
                    throw new IOException("Unexpected SCENT pair order");
                var k = requests.get(current-1).key;
                int n = positive(field(row,"n"),"n"), a = count(field(row,"atac"),"atac"), x = count(field(row,"rna"),"rna");
                String status = field(row,"status");
                if (x > n || a > n || !Set.of("support","constant","fit_error","nonfinite","ok").contains(status)
                        || (x <= .05*n || a <= .05*n) != status.equals("support"))
                    throw new IOException("Invalid SCENT status for " + k);
                audit.printRecord(k.type,k.gene,k.peak,n,x,a,status);
                if (!status.equals("ok")) {
                    if (status.equals("fit_error") || status.equals("nonfinite")) failed++;
                    continue;
                }
                var res = new Result(k,number(field(row,"beta"),"beta"),field(row,"se"),field(row,"z"),field(row,"p"));
                double p = number(res.p,"p");
                number(res.z,"z");
                if (number(res.se,"se") <= 0 || p < 0 || p > 1) throw new IOException("Invalid Wald test for " + k);
                int reps = positive(field(row,"reps"),"reps");
                if (!Set.of(100,500,2500,25000).contains(reps) || reps > limit) throw new IOException("Invalid resampling count");
                for (int j = 0; j < reps; j++) {
                    if (!iterator.hasNext()) throw new IOException("Missing SCENT bootstrap estimates");
                    var b = iterator.next();
                    if (positive(field(b,"index"),"index") != current) throw new IOException("Unexpected bootstrap pair order");
                    double estimate = number(field(b,"value"),"value");
                    res.add(positive(field(b,"replicate"),"replicate"),estimate);
                    if (save) draws.printRecord(k.type,k.gene,k.peak,res.beta,res.reps,estimate);
                }
                if (Math.abs(res.basicP() - number(field(row,"basic"),"basic")) > 1e-13)
                    throw new IOException("SCENT and Java bootstrap probabilities disagree for " + k);
                results.add(res);
            }
            if (iterator.hasNext() || current != requests.size()) throw new IOException("Incomplete or excessive SCENT output");
        }
        if (failed > 0 && results.isEmpty()) throw new IOException("No estimable models. Inspect covariates and support for bootstrap fits");
        if (results.size() != current) warnings.add("WARNING. " + (current-results.size()) + " pairs excluded, including "
                + failed + " numerical failures. Review audit.tsv. FDR uses only scored pairs per cell type.");
        emit(dir,results,m);
    }

    private static final String SCRIPT = """
            args <- commandArgs(TRUE)
            if (!requireNamespace("SCENT", quietly=TRUE) ||
                as.character(packageVersion("SCENT")) != "1.0.0" || !requireNamespace("boot", quietly=TRUE)) {
                message("Required provider is SCENT 1.0.0 with boot.")
                quit(status=3)
            }
            writeLines(c("SCENT 1.0.0",paste("boot",packageVersion("boot")), R.version.string), "versions.txt")
            cells <- read.delim("cells.tsv")
            pairs <- read.delim("pairs.tsv")
            counts <- function(path) as.matrix(read.table(path, header=FALSE, sep="\\t", row.names=1))
            expr <- counts("rna.tsv")
            access <- counts("atac.tsv")
            set.seed(as.integer(args[1]))
            limit <- as.integer(args[2])
            sink1 <- file("fits.tsv","wt")
            sink2 <- file("draws.tsv","wt")
            cat("index\\tn\\trna\\tatac\\tstatus\\tbeta\\tse\\tz\\tp\\treps\\tbasic\\n",file=sink1)
            cat("index\\treplicate\\tvalue\\n",file=sink2)
            fit <- function(df) {
                f <- exprs ~ atac + log.nUMI + percent.mito
                base <- glm(f,family="poisson",data=df)
                co <- summary(base)$coefficients["atac",]
                if (!base$converged || any(!is.finite(co)) || co[[2]] <= 0)
                    return(list(status="nonfinite"))
                for (size in c(100,500,2500,25000)) {
                    bs <- boot::boot(df, SCENT::assoc_poisson, R=size, formula=f,
                                     stype="i",parallel="no",ncpus=1)
                    b <- bs$t[,1]
                    if (!is.finite(bs$t0[1]) || any(!is.finite(b))) return(list(status="nonfinite"))
                    p <- SCENT::basic_p(bs$t0[1],b)
                    if (size == limit || size == 25000 || p >= switch(as.character(size),
                        "100"=0.1,"500"=0.05,"2500"=0.01)) break
                }
                list(status="ok",values=c(co,length(b),p),draws=b)
            }
            for (i in seq_len(nrow(pairs))) {
                ix <- which(cells$type == pairs$type[i])
                df <- data.frame(exprs=as.numeric(expr[as.character(pairs$gene[i]),ix]),
                         atac=as.numeric(access[as.character(pairs$peak[i]),ix] > 0),
                         log.nUMI=log(cells$nUMI[ix]), percent.mito=cells$nMito[ix]/cells$nUMI[ix])
                n <- nrow(df)
                x <- sum(df$exprs > 0)
                a <- sum(df$atac > 0)
                if (x/n <= 0.05 || a/n <= 0.05) result <- list(status="support")
                else if (a == n) result <- list(status="constant")
                else result <- tryCatch(fit(df),error=function(e) {
                    message("Model ",i," failed. ",conditionMessage(e))
                    list(status="fit_error")
                })
                if (result$status == "ok") {
                    values <- sprintf("%.17g",result$values)
                    writeLines(sprintf("%d\\t%d\\t%.17g",i,seq_along(result$draws),result$draws),sink2)
                } else values <- rep("NA",6)
                writeLines(paste(c(i,n,x,a,result$status,values),collapse="\\t"),sink1)
            }
            close(sink1)
            close(sink2)
            """;
}

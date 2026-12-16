/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R037. Score components for prespecified binary contrasts followed by adjusted logistic models. */
final class PlsRglmCli {
    private PlsRglmCli() {}

    private static final String HELP = """
            plsrglm --input SCORES.tsv --covariates COV.tsv --max-components K --out NEW
              --rscript FILE [--library R_DIRECTORY] [--timeout 900]
            Scores begin with id, outcome (0/1), then numeric PRS columns. Covariates begin with id.
            Use matching ID sets, indicator-code categories, omit the intercept and preselect the two groups.
            Fit logistic plsRglm 1.7.1 and select the minimum package AIC including zero components.
            The adjusted likelihood comparison is descriptive after selection. See docs/plsrglm.md.
            SKIP3. Restore the named prerequisite. FAIL2. Correct invalid data or an unstable fit and retry.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("input","covariates","max-components",
                    "rscript","library","out","timeout"));
            return VariantScoreAnalysis.execute("plsrglm","logistic",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check plsrglm --help.");
            return 2;
        }
    }

    private record Table(List<String> header, Map<String,double[]> rows) {}

    private static Table read(Path path, boolean scores) throws IOException {
        try (var table = open(path,"id")) {
            var fields = table.getHeaderNames();
            int first = scores ? 2 : 1;
            if (fields.size()<=first || !fields.get(0).equals("id") || scores && !fields.get(1).equals("outcome")
                    || !scores && fields.contains("outcome"))
                throw new IOException("Check column order and remove outcome from the covariate file");
            Map<String,double[]> rows = new LinkedHashMap<>();
            for (var row : table) {
                String id = field(row,"id");
                double[] data = new double[fields.size()-1];
                for (int i=1; i<fields.size(); i++) data[i-1] = number(field(row,fields.get(i)),fields.get(i));
                if (scores && data[0]!=0 && data[0]!=1) throw new IOException("Expected binary outcome (0 or 1)");
                if (rows.putIfAbsent(id,data)!=null) throw new IOException("Duplicate ID in " + path);
            }
            return new Table(fields,rows);
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings)
            throws Exception {
        var a = input(opts,"input");
        var b = input(opts,"covariates");
        var scores = read(a.path(),true);
        var cov = read(b.path(),false);
        int n = scores.rows.size(), p = scores.header.size()-2, c = cov.header.size()-1;
        int k = positive(required(opts,"max-components"),"max-components");
        if (!cov.rows.keySet().equals(scores.rows.keySet())) throw new IOException("Match exactly the two ID sets");
        if (scores.rows.values().stream().map(v -> v[0]==1).distinct().count()!=2)
            throw new IOException("Include both outcome groups");
        if (!Collections.disjoint(scores.header.subList(2,p+2),cov.header.subList(1,c+1)))
            throw new IOException("Keep score and adjustment variables distinct");
        if (k>p || k>=n-c-1) throw new IOException("Reduce max-components for this sample and score count");
        int seconds = positive(opts.getOrDefault("timeout","900"),"timeout");
        if (!opts.containsKey("rscript")) throw new VariantScoreAnalysis.Unavailable("Supply --rscript FILE and plsRglm 1.7.1");
        var exe = input(opts,"rscript");
        Path lib = opts.containsKey("library") ? Path.of(required(opts,"library")).toAbsolutePath() : null;
        if (lib!=null && !Files.isDirectory(lib))
            throw new VariantScoreAnalysis.Unavailable("Restore --library with plsRglm 1.7.1");
        m.put("model_inputs",Map.of("input",a.sha256(),"covariates",b.sha256(),"rscript",exe.sha256()));
        m.put("score_order",scores.header.subList(2,p+2));
        m.put("adjustment_order",cov.header.subList(1,c+1));
        Path data = dir.resolve("numeric.tsv"), script = dir.resolve("fit.R"), log = dir.resolve("run.log");
        try (var file = Files.newBufferedWriter(data)) {
            for (var row : scores.rows.entrySet()) {
                file.write(Double.toString(row.getValue()[0]));
                for (int j=1; j<=p; j++) file.write("\t"+row.getValue()[j]);
                for (double value : cov.rows.get(row.getKey())) file.write("\t"+value);
                file.newLine();
            }
        }
        Files.writeString(script,PlsRglmFit.SCRIPT);
        int code = process(List.of(exe.path().toString(),"--vanilla","fit.R",String.valueOf(p),String.valueOf(k),
                lib==null ? "-" : lib.toString()),log,dir,seconds);
        exe.check();
        a.check();
        b.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install plsRglm 1.7.1 with dependencies where permitted. " + diagnostic(log));
        if (code!=0) throw new IOException("Check model rank, separation and convergence. " + diagnostic(log));
        validate(dir,n,k,scores.rows.keySet());
        m.put("backend",Files.readString(dir.resolve("versions.txt")).strip());
        warnings.add("Components and AIC use these same outcomes. Treat the likelihood test and partial Cox-Snell R² as in-sample summaries. Validate with independent data.");
        Files.delete(data);
        Files.delete(script);
        Files.delete(log);
        Files.delete(dir.resolve("components.raw"));
    }

    private static void validate(Path dir, int n, int k, Set<String> ids) throws IOException {
        int best = -1, count = 0;
        double min = Double.POSITIVE_INFINITY;
        try (var path = open(dir.resolve("aic.tsv"),"components","aic")) {
            for (var row : path) {
                if (!field(row,"components").equals(Integer.toString(count))) throw new IOException("Unexpected AIC path");
                double value = number(field(row,"aic"),"AIC");
                if (value<min) { best = count; min = value; }
                count++;
            }
        }
        if (count!=k+1) throw new IOException("Incomplete component path. Reduce --max-components");
        try (var rows = open(dir.resolve("results.tsv"),"n","components","null_loglik","full_loglik",
                "lr","df","p_value","partial_cox_snell_r2")) {
            var records = rows.getRecords();
            if (records.size()!=1) throw new IOException("Expected a single model comparison");
            var row = records.get(0);
            if (number(field(row,"n"),"n")!=n || number(field(row,"components"),"components")!=best
                    || number(field(row,"df"),"df")!=best) throw new IOException("AIC selection or dimensions differ");
            double lr = number(field(row,"lr"),"likelihood ratio");
            double nullLL = number(field(row,"null_loglik"),"null likelihood");
            double fullLL = number(field(row,"full_loglik"),"full likelihood");
            double r2 = number(field(row,"partial_cox_snell_r2"),"partial R2");
            double p = number(field(row,"p_value"),"p_value");
            if (lr<0 || Math.abs(lr-2*(fullLL-nullLL))>1e-8*(1+Math.abs(nullLL)) ||
                    Math.abs(-Math.expm1(-lr/n)-r2)>1e-10 || p<0 || p>1 || best==0 && (lr!=0 || p!=1))
                throw new IOException("Inconsistent likelihood results");
        }
        var names = new ArrayList<>(List.of("id"));
        for (int j=1; j<=k; j++) names.add("PLS"+j);
        try (var raw = Files.newBufferedReader(dir.resolve("components.raw"));
             var table = output(dir,"components.tsv",names.toArray(String[]::new))) {
            for (String id : ids) {
                String s = raw.readLine();
                if (s==null) throw new IOException("Incomplete components");
                String[] x = s.split("\t",-1);
                if (x.length!=k) throw new IOException("Unexpected component count");
                Object[] values = new Object[k+1];
                values[0] = id;
                for (int j=0; j<k; j++) values[j+1] = number(x[j],"score component");
                table.printRecord(values);
            }
            if (raw.readLine()!=null) throw new IOException("Extra component rows");
        }
    }
}

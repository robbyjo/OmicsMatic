/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import org.jlinalg.genetics.PredictDb;
import org.jlinalg.multipletesting.WeightedBenjaminiHochberg;
import static org.jlinalg.cli.FollowupSupport.*;

/** Selects transcriptomic imputation models from their original PredictDB performance tables. */
final class PredictDbCli {
    private record Model(String ancestry, String name, Path database) {}
    private record Metric(Model model, String gene, Long snps, Double r2, Double p, Double q) {}
    private PredictDbCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    predictdb --method imputability --models LIST.tsv --fdr within-ancestry|deposited --out NEW_DIR
                      LIST.tsv columns: ancestry, model, database (tab separated, relative paths resolve beside the list).
                      Supply every tested cell type per ancestry when recomputing BH. Deposited mode uses the SQLite q values.
                      Keeps every model row. Selects R2 >= 0.01, FDR <= 0.05 and at least one predictor SNP.
                    predictdb --method train-v7 --genotypes FILE --expression FILE --covariates FILE --genes FILE
                      --variants FILE --chromosome N --seed N --out NEW_DIR [--training-script FILE] [--rscript FILE]
                      Uses the original v7 trainer and one-megabase windows around the supplied protein-coding TSSs.
                    """);
            return 0;
        }
        try {
            for (int i=0; i+1<args.length; i++)
                if (args[i].equals("--method") && args[i+1].equals("train-v7"))
                    return PredictDbTraining.run(args, out, err);
            var options = options(args, Set.of("method", "models", "fdr", "out"));
            if (!required(options,"method").equals("imputability")) throw new IOException("Choose imputability or train-v7.");
            String mode = required(options,"fdr");
            if (!Set.of("deposited","within-ancestry").contains(mode)) throw new IOException("Choose deposited or within-ancestry FDR.");
            Path list = Path.of(required(options,"models")).toRealPath();
            String listHash = hash(list);
            var models = readList(list);
            int[] code = {0};
            externalTransaction(options,"predictdb",(dir,manifest) -> {
                var sources = new LinkedHashMap<String,String>();
                sources.put(list.toString(),listHash);
                Path results = dir.resolve("results");
                try {
                    Class.forName("org.sqlite.JDBC");
                    var groups = new LinkedHashMap<String,List<Metric>>();
                    for (var model : models) {
                        String digest = hash(model.database());
                        var metrics = readMetrics(model);
                        if (!hash(model.database()).equals(digest)) throw new IOException("Model changed during reading: "+model.database());
                        sources.put(model.database().toString(),digest);
                        groups.computeIfAbsent(model.ancestry(),ignored -> new ArrayList<>()).addAll(metrics);
                    }
                    Files.createDirectory(results);
                    int missing = writeResults(groups,mode,results);
                    if (!hash(list).equals(listHash)) throw new IOException("Model list changed during reading.");
                    String warning = missing == 0 ? "" : "Incomplete performance data prevent a decision for "+missing+(missing==1 ? " model row." : " model rows.")+" Review models.tsv.";
                    if (!warning.isEmpty()) {
                        Files.writeString(dir.resolve("WARNINGS.md"),"WARNING. "+warning+"\n");
                        err.println("WARNING. "+warning);
                    }
                    manifest.put("analysis_status",missing==0 ? "completed" : "completed-with-warnings");
                    manifest.put("fdr",mode);
                } catch (ClassNotFoundException | LinkageError e) {
                    code[0]=3;
                    report(dir,manifest,err,"skipped","Use a complete OmicsMatic JAR with the SQLite JDBC driver and an executable temporary directory.");
                } catch (Exception e) {
                    if (Files.exists(results)) PredictDbTraining.remove(results);
                    boolean unavailable = e instanceof SQLException && String.valueOf(e.getMessage()).toLowerCase(Locale.ROOT).contains("native");
                    code[0]=unavailable ? 3 : 2;
                    report(dir,manifest,err,unavailable ? "skipped" : "failed",e.getMessage());
                }
                manifest.put("source_sha256",sources);
            });
            if (code[0]==0) out.println("Wrote gene/model decisions and ancestry-specific counts.");
            return code[0];
        } catch (Exception e) {err.println("ERROR. "+e.getMessage());return 2;}
    }

    static void report(Path dir, Map<String,Object> manifest, PrintStream err, String status, String action) throws IOException {
        String message=status.toUpperCase(Locale.ROOT)+". "+action;
        Files.writeString(dir.resolve("WARNINGS.md"),"WARNINGS AND REQUIRED ACTIONS\n\n"+message+"\n");
        err.println(message);
        manifest.put("analysis_status",status);
    }

    private static List<Model> readList(Path list) throws IOException {
        var models=new ArrayList<Model>();
        var labels=new HashSet<List<String>>();
        var files=new HashSet<Path>();
        try (var in=Files.newBufferedReader(list)) {
            if (!"ancestry\tmodel\tdatabase".equals(in.readLine())) throw new IOException("Expected ancestry, model, database in the model-list header.");
            String line;
            while ((line=in.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=3 || Arrays.stream(f).anyMatch(String::isBlank)) throw new IOException("Incomplete model-list row "+(models.size()+2));
                Path database=list.getParent().resolve(f[2]).toRealPath();
                if (!Files.isRegularFile(database) || !labels.add(List.of(f[0],f[1])) || !files.add(database))
                    throw new IOException("Duplicate ancestry/model, repeated database, or invalid file at "+f[2]);
                models.add(new Model(f[0],f[1],database));
            }
        }
        if (models.isEmpty()) throw new IOException("The model list is empty.");
        return models;
    }

    private static List<Metric> readMetrics(Model model) throws Exception {
        Path file=model.database();
        PredictDb.requireStandalone(file);
        var metrics=new ArrayList<Metric>();
        var genes=new HashSet<String>();
        try (var db=DriverManager.getConnection("jdbc:sqlite:"+file.toUri().toASCIIString()+"?mode=ro&immutable=1");
             var query=db.createStatement()) {
            query.execute("PRAGMA trusted_schema=OFF");
            query.execute("PRAGMA query_only=ON");
            try (var r=query.executeQuery("PRAGMA table_list('extra')")) {
                if (!r.next() || !"table".equals(r.getString("type"))) throw new IOException("Expected ordinary PredictDB extra table in "+file);
            }
            var cols=new HashSet<String>();
            try (var r=query.executeQuery("PRAGMA table_info(extra)")) {while(r.next()) cols.add(r.getString("name"));}
            String count=cols.contains("n_snps_in_model") ? "n_snps_in_model" : "n.snps.in.model";
            if (!cols.containsAll(List.of("gene",count,"pred.perf.R2","pred.perf.pval","pred.perf.qval")))
                throw new IOException("Required PredictDB performance columns are missing from "+file);
            try (var r=query.executeQuery("SELECT gene,["+count+"],[pred.perf.R2],[pred.perf.pval],[pred.perf.qval] FROM extra ORDER BY gene")) {
                while (r.next()) {
                    String gene=r.getString(1);
                    if (gene==null || gene.isBlank() || gene.contains("\t") || !genes.add(gene)) throw new IOException("Missing or duplicate gene in "+file);
                    Object n=r.getObject(2);
                    if (n!=null && (!(n instanceof Number value) || value.doubleValue()!=value.longValue() || value.longValue()<0)) throw new IOException("Invalid predictor count for "+gene);
                    metrics.add(new Metric(model,gene,n==null ? null : ((Number)n).longValue(),probability(r,3),probability(r,4),probability(r,5)));
                }
            }
        }
        if (metrics.isEmpty()) throw new IOException("No performance records in "+file);
        PredictDb.requireStandalone(file);
        return metrics;
    }

    private static Double probability(ResultSet r,int col) throws SQLException,IOException {
        Object value=r.getObject(col);
        if (value==null) return null;
        if (value instanceof Number n && Double.isFinite(n.doubleValue()) && n.doubleValue()>=0 && n.doubleValue()<=1) return n.doubleValue();
        throw new IOException("Invalid value in "+r.getMetaData().getColumnName(col)+" for "+r.getString(1));
    }

    private static String show(Double v) {return v==null ? "NA" : v.toString();}

    private static int writeResults(Map<String,List<Metric>> groups,String mode,Path dir) throws IOException {
        int missing=0;
        try (var detail=Files.newBufferedWriter(dir.resolve("models.tsv"));
             var counts=Files.newBufferedWriter(dir.resolve("counts.tsv"))) {
            row(detail,new String[]{"ancestry","model","gene","n_snps_in_model","cv_r2","cv_p","deposited_q","analysis_q","decision"});
            row(counts,new String[]{"ancestry","model","tested","selected","unassessable"});
            for (var entry : groups.entrySet()) {
                var metrics=entry.getValue();
                boolean recompute=mode.equals("within-ancestry");
                double[] p=recompute ? metrics.stream().map(Metric::p).filter(Objects::nonNull).mapToDouble(Double::doubleValue).toArray() : new double[0];
                double[] q=p.length==0 ? new double[0] : WeightedBenjaminiHochberg.adjust(p);
                var sums=new LinkedHashMap<String,int[]>();
                int cursor=0;
                for (var m : metrics) {
                    Double adjusted=m.q();
                    if (recompute) adjusted=m.p()==null ? null : Double.valueOf(q[cursor++]);
                    String decision;
                    int[] n=sums.computeIfAbsent(m.model().name(),ignored -> new int[3]);n[0]++;
                    if (adjusted==null || m.r2()==null || m.snps()==null) {decision="unassessable";missing++;n[2]++;}
                    else if (m.snps()>0 && m.r2()>=.01 && adjusted<=.05) {decision="selected";n[1]++;}
                    else decision="excluded";
                    row(detail,new String[]{entry.getKey(),m.model().name(),m.gene(),m.snps()==null ? "NA" : m.snps().toString(),show(m.r2()),show(m.p()),show(m.q()),show(adjusted),decision});
                }
                for (var model : sums.entrySet()) {
                    int[] n=model.getValue();
                    row(counts,new String[]{entry.getKey(),model.getKey(),""+n[0],""+n[1],""+n[2]});
                }
            }
        }
        return missing;
    }
}

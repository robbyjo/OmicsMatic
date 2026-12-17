/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.LdscExpressionTables.Pair;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.ScipyCorrelation;

/** Spearman concordance of genetic and transcriptomic similarity across trait pairs. */
final class LdscExpression {
    private LdscExpression() {}
    static final String HELP="""
            ldsc-tools rg-expression --traits AD,DLBD,PD,FTD,SCZ,BD --correlations correlations.tsv
              (--expression similarities.tsv | --matrices assays.tsv) --out NEW
              [--missing complete|available] [--assay-pairs complete|available]
            Compare signed genetic correlations with expression similarities across unordered pairs.
            Genetic header: trait1 trait2 rg. Use admitted rg-batch rows only. All pairs are required.
            Expression header: assay trait1 trait2 rho. Alternatively list assay file in assays.tsv
            and point each file at a symmetric raw.tsv from complexheatmap prepare-correlations.
            Both mean and median similarities are computed before ranking. NA stays undefined.
            --missing available uses observed assays per pair. --assay-pairs available permits
            incomplete individual assays with at least three observed pairs. Both default to complete.
            Read WARNINGS.md, analysis-status.json and concordance.tsv. NO_RESULT means undefined.
            SKIP3 restore files. FAIL2 correct inputs. Retry in a new directory.
            See docs/literature/ldsc-expression.md for Figure 5 and missing-data choices.
            """;
    private static final Set<String> OPTIONS=Set.of("traits","correlations","expression","matrices",
            "missing","assay-pairs","out");
    private record Estimate(String scope, String assay, int count, double rho, String reason) {
        boolean ok() { return Double.isFinite(rho); }
    }
    static int run(String[] args, PrintStream stdout, PrintStream stderr) {
        if (args.length==0 || args.length==1 && Set.of("-h","--help").contains(args[0])) {
            stdout.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            FollowupSupport.externalTransaction(opts,"ldsc-tools rg-expression",(root,manifest)->{
                int admitted=0;
                String status;
                try {
                    boolean available=available(opts,"missing"), partial=available(opts,"assay-pairs");
                    var data=new LdscExpressionTables(opts,manifest,warnings);
                    manifest.put("aggregate_missing",available ? "available" : "complete");
                    manifest.put("assay_pair_policy",partial ? "available" : "complete");
                    manifest.put("method","Spearman with average tie ranks across signed unordered trait pairs");
                    admitted=compare(root,data,available,partial,warnings);
                    status=admitted==0 ? "NO_RESULT" : "completed";
                } catch (IOException | UncheckedIOException | IllegalArgumentException ex) {
                    if (Files.exists(root.resolve("pairs.tsv"))) throw ex;
                    boolean skip=ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof NoSuchFileException
                            || ex instanceof AccessDeniedException;
                    exit[0]=skip ? 3 : 2;
                    status=skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore the required input. " : "FAIL2. Check inputs and options. ")
                            +message(ex)+". Retry in a new directory.");
                }
                manifest.put("analysis_status",status);
                manifest.put("admitted_concordances",admitted);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+",\"admitted_concordances\":"+admitted+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# Genetic and expression concordance — "+status+
                        "\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.stream().limit(8).forEach(stderr::println);
            stdout.println("Check analysis-status.json and WARNINGS.md in "+opts.get("out"));
            return exit[0];
        } catch (Exception ex) {
            stderr.println("FAIL2. "+message(ex)+". Check rg-expression --help and use a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static boolean available(Map<String,String> opts,String key) {
        return switch(opts.getOrDefault(key,"complete")) {
            case "complete" -> false;
            case "available" -> true;
            default -> throw new IllegalArgumentException("Choose complete or available for --"+key);
        };
    }
    private static Estimate test(String scope,String name,Map<Pair,Double> rg,Map<Pair,Double> expression,
                                 boolean partial) {
        double[] x=new double[rg.size()],y=new double[rg.size()];
        int k=0;
        for (var row : rg.entrySet()) {
            double v=expression.getOrDefault(row.getKey(),Double.NaN);
            if (Double.isFinite(v)) {
                x[k]=row.getValue();
                y[k++]=v;
            }
        }
        if (!partial && k!=x.length) return new Estimate(scope,name,k,Double.NaN,"incomplete panel");
        if (k<3) return new Estimate(scope,name,k,Double.NaN,"fewer than three pairs");
        var method=ScipyCorrelation.Method.SPEARMAN;
        var a=new ScipyCorrelation.Column(Arrays.copyOf(x,k),method);
        var b=new ScipyCorrelation.Column(Arrays.copyOf(y,k),method);
        double rho=ScipyCorrelation.test(a,b,Alternative.TWO_SIDED,ScipyCorrelation.Missing.RAISE,"1.10.1").statistic();
        return new Estimate(scope,name,k,rho,Double.isFinite(rho) ? "" : "constant ranks");
    }
    private static String value(double x) {
        return Double.isFinite(x) ? Double.toString(x) : "NA";
    }

    private static int compare(Path out,LdscExpressionTables data,boolean available,boolean partial,
                               List<String> warnings) throws IOException {
        Map<Pair,Double> mean=new HashMap<>(), median=new HashMap<>();
        int incomplete=0;
        try (var pairs=VariantScoreAnalysis.output(out,"pairs.tsv","trait1","trait2","rg","assays_expected",
                    "assays_available","mean","median");
             var observed=VariantScoreAnalysis.output(out,"observations.tsv","assay","trait1","trait2","rg",
                    "rho","status")) {
            for (var item : data.genetic.entrySet()) {
                Pair p=item.getKey();
                var stats=new DoubleSummaryStatistics();
                double[] x=new double[data.assays.size()];
                int n=0;
                for (var assay : data.assays.entrySet()) {
                    Double v=assay.getValue().get(p);
                    String state=v==null ? "absent" : Double.isNaN(v) ? "undefined" : "observed";
                    observed.printRecord(assay.getKey(),p.first(),p.second(),item.getValue(),
                            v==null ? "NA" : value(v),state);
                    if (v!=null && Double.isFinite(v)) {
                        stats.accept(v);
                        x[n++]=v;
                    }
                }
                if (n<x.length) incomplete++;
                if (n>0 && (available || n==x.length)) {
                    Arrays.sort(x,0,n);
                    mean.put(p,stats.getAverage());
                    median.put(p,(x[(n-1)/2]+x[n/2])/2);
                }
                pairs.printRecord(p.first(),p.second(),item.getValue(),x.length,n,
                        value(mean.getOrDefault(p,Double.NaN)),value(median.getOrDefault(p,Double.NaN)));
            }
        }
        if (incomplete>0) warnings.add(incomplete+" trait pairs have missing expression values. "+
                (available ? "Aggregates use available assays only. Inspect the varying counts in pairs.tsv."
                           : "Aggregates require all assays. Restore the missing values or explicitly select --missing available.")+
                (partial ? " Individual assays use available pairs. Compare their denominators before interpreting the order."
                         : " Incomplete assays are unreportable."));
        var results=new ArrayList<Estimate>();
        results.add(test("mean","NA",data.genetic,mean,false));
        results.add(test("median","NA",data.genetic,median,false));
        var assays=new ArrayList<Estimate>();
        data.assays.forEach((name,values)->assays.add(test("assay",name,data.genetic,values,partial)));
        assays.sort(Comparator.comparing((Estimate x)->!x.ok())
                .thenComparing(Comparator.comparingDouble(Estimate::rho).reversed()).thenComparing(Estimate::assay));
        results.addAll(assays);
        int admitted=0;
        try (var table=VariantScoreAnalysis.output(out,"concordance.tsv","scope","assay","pairs_expected",
                     "pairs_used","spearman_rho","status","reason")) {
            for (Estimate r : results) {
                table.printRecord(r.scope,r.assay,data.genetic.size(),r.count,value(r.rho),
                        r.ok() ? "OK" : "NO_RESULT",r.reason);
                if (r.ok()) admitted++;
            }
        }
        if (admitted<results.size()) warnings.add(0,"NO_RESULT for "+(results.size()-admitted)+
                " comparisons. Check missing pairs and constant ranks in concordance.tsv. Do not replace NA with zero.");
        warnings.add("Pairs share traits. These signed Spearman coefficients are descriptive. "+
                "Ordinary independent-pair significance tests would ignore this dependence.");
        return admitted;
    }
}

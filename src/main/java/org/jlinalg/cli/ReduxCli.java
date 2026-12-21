/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R048 prediction accuracy, uncertainty and paired comparisons. */
final class ReduxCli {
    private ReduxCli() {}
    private static final String HELP = """
            r2redux var --input TABLE --outcome Y --scores A[,B,...] [--nv N] --out NEW
            r2redux diff --input TABLE --outcome Y --first A[,B] --second B [--nv N] --out NEW
            r2redux summary --rsq VALUE --n N [--predictors K] [--nv N] --out NEW
            r2redux compare --input TABLE --id IID --outcome Y --first A --second B
              [--family quantitative|binary12] --out NEW
            r2redux combine --input TABLE --id IID --outcome Y --first A --second B
              --split COLUMN --out NEW
            r2redux replicates --input TABLE --out NEW
            r2redux original --input TABLE --outcome Y --first A[,B,...] [--second B[,C]]
              --function r2_var|r2_diff|r_diff|r2_beta_var|r2_enrich_beta --version VERSION
              [--expected VALUE] [--nv N] [--library DIR] [--rscript PATH] [--timeout SECONDS] --out NEW
              Use a tab-separated header. var and diff require complete data. compare and
              combine follow R048 and omit -9 outcomes. Use validation/test split labels.
              r2_diff estimates changes in R squared. r_diff compares signed correlations.
              Check WARNINGS.md and docs/literature/r2redux.md before interpreting results.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var keys=switch (op) {
                case "var" -> Set.of("input","outcome","scores","nv","out");
                case "diff" -> Set.of("input","outcome","first","second","nv","out");
                case "summary" -> Set.of("rsq","n","predictors","nv","out");
                case "compare" -> Set.of("input","id","outcome","first","second","family","out");
                case "combine" -> Set.of("input","id","outcome","first","second","split","out");
                case "replicates" -> Set.of("input","out");
                case "original" -> Set.of("input","outcome","first","second","function","nv","out",
                        "version","rscript","library","timeout","expected");
                default -> throw new IllegalArgumentException("Unknown r2redux operation "+op);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("r2redux",op,opts,out,err,(dir,m,w)->{
                switch (op) {
                    case "original" -> ReduxOriginal.run(opts,dir,m,w);
                    case "replicates" -> ReduxReplicates.run(opts,dir,m,w);
                    default -> analyze(op,opts,dir,m,w);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See r2redux --help.");
            return 2;
        }
    }

    private static void writeModel(Path dir, ReduxStats.Model v, int k, int n, int nv) throws IOException {
        try (var f=output(dir,"r2_var.tsv","rsq","var","LRT_p","r2_based_p","lower_r2","upper_r2","n","nv","predictors")) {
            f.printRecord(v.rsq(),v.variance(),v.lrt(),v.p(),v.lower(),v.upper(),n,nv,k);
        }
    }

    private static void model(Path dir, double[] y, double[][] x, int nv) throws IOException {
        var v=ReduxStats.fit(y,x,nv);
        writeModel(dir,v,x.length,y.length,nv);
        if (x.length==1) {
            double r=ReduxStats.correlation(y,x[0]);
            try (var f=output(dir,"correlation.tsv","correlation","correlation_squared","corr_p","r2redux_p","CI_LOW","CI_HIGH")) {
                f.printRecord(r,v.rsq(),ReduxStats.pearsonP(r,y.length),v.p(),v.lower(),v.upper());
            }
        }
    }

    private static void differences(Path dir, ReduxStats.Pair pair) throws IOException {
        var d=pair.squared();
        try (var f=output(dir,"r2_diff.tsv","rsq1","rsq2","var1","var2","var_diff","r2_based_p",
                "r2_based_p_one_tail","mean_diff","upper_diff","lower_diff","p.nested","p.nonnested","p.LRT")) {
            f.printRecord(d.first(),d.second(),d.varFirst(),d.varSecond(),d.variance(),d.p(),d.p()/2,
                    d.delta(),d.upper(),d.lower(),d.nested(),d.p(),d.lrt());
        }
        d=pair.signed();
        try (var f=output(dir,"r_diff.tsv","r1","r2","var1","var2","var_diff","r_based_p",
                "r_based_p_one_tail","mean_diff","upper_diff","lower_diff")) {
            f.printRecord(d.first(),d.second(),d.varFirst(),d.varSecond(),d.variance(),d.p(),d.p()/2,
                    d.delta(),d.upper(),d.lower());
        }
    }

    private static void nested(Path dir, ReduxStats.Difference d) throws IOException {
        try (var f=output(dir,"r2_diff.tsv","rsq1","rsq2","var1","var","var_diff","LRT_p",
                "r2_based_p","r2_based_p_one_tail","mean_diff","upper_diff","lower_diff")) {
            f.printRecord(d.first(),d.second(),d.varFirst(),d.varSecond(),d.variance(),d.lrt(),d.p(),d.p()/2,
                    d.delta(),d.upper(),d.lower());
        }
    }

    private static void analyze(String op, Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws IOException {
        if (op.equals("summary")) {
            int n=positive(required(opts,"n"),"n");
            int k=positive(opts.getOrDefault("predictors","1"),"predictors");
            int nv=positive(opts.getOrDefault("nv",String.valueOf(n)),"nv");
            var v=ReduxStats.model(number(required(opts,"rsq"),"rsq"),k,n,nv);
            warnings.add("Aggregate calculation only. Verify n, nv and the predictor count against the fitted model.");
            writeModel(dir,v,k,n,nv);
            return;
        }
        boolean compare=op.equals("compare"), combine=op.equals("combine"), study=compare||combine;
        String family=opts.getOrDefault("family","quantitative");
        if (!Set.of("quantitative","binary12").contains(family))
            throw new IOException("Use --family quantitative or binary12");
        String target=required(opts,"outcome");
        String id=study ? required(opts,"id") : null;
        String split=combine ? required(opts,"split") : null;
        boolean var=op.equals("var");
        var scores=new ArrayList<>(Arrays.asList(required(opts,var?"scores":"first").split(",",-1)));
        boolean nested=!var && scores.size()==2;
        if (!var) {
            String second=required(opts,"second");
            if (scores.size()==1 && !second.contains(",")) scores.add(second);
            else if (nested && !study && scores.contains(second)) {
                if (!scores.get(0).equals(second)) Collections.swap(scores,0,1);
            } else throw new IOException("Use single scores, or use diff --first A,B --second B for nested models");
        }
        var names=new ArrayList<>(scores);
        names.add(target);
        if (study) names.add(id);
        if (combine) names.add(split);
        if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Use distinct nonempty outcome, score, ID and split columns");
        var data=input(opts,"input");
        var ids=new HashSet<String>();
        var test=new BitSet();
        var labels=new ArrayList<String>();
        var rows=new ArrayList<double[]>();
        int omitted=0;
        try (var table=open(data.path(),names.toArray(String[]::new))) {
            for (var row:table) {
                String key=study?field(row,id):null;
                if (study && (key.equals("NA") || !ids.add(key)))
                    throw new IOException("Missing or duplicate ID at data row "+row.getRecordNumber());
                double y=number(field(row,target),target);
                if (compare && (y == -9 || field(row,scores.get(0)).equals("NA") || field(row,scores.get(1)).equals("NA"))) {
                    omitted++;
                    continue;
                }
                if (family.equals("binary12")) {
                    if (y!=1 && y!=2) throw new IOException("Binary outcomes must use 1 and 2, with -9 for missing");
                    y--;
                }
                double[] record=new double[scores.size()+1];
                record[0]=y;
                for (int j=0;j<scores.size();j++) record[j+1]=number(field(row,scores.get(j)),scores.get(j));
                if (combine) {
                    switch (field(row,split)) {
                        case "validation" -> { }
                        case "test" -> test.set(rows.size());
                        default -> throw new IOException("Label every split row validation or test");
                    }
                    if (y == -9) omitted++;
                    labels.add(key);
                }
                rows.add(record);
            }
        }
        data.check();
        int n=rows.size();
        if (n<3) throw new IOException("Provide at least three usable observations");
        m.put("input_sha256",data.sha256());
        m.put("observations",combine?n-omitted:n);
        m.put("omitted",omitted);
        if (omitted>0) warnings.add("Omitted "+omitted+" observations with -9 outcomes"+(compare?" or NA scores.":"."));
        double[] y=rows.stream().mapToDouble(a->a[0]).toArray();
        double[][] x=new double[scores.size()][n];
        for (int i=0;i<n;i++) {
            double[] row=rows.get(i);
            for (int j=0;j<scores.size();j++) x[j][i]=row[j+1];
        }
        int nv=positive(opts.getOrDefault("nv",String.valueOf(n)),"nv");
        if (nv!=n) warnings.add("Using --nv "+nv+" with "+n+" observations. Check this variance sample size.");
        if (var) model(dir,y,x,nv);
        else if (combine) combine(dir,m,warnings,labels,test,y,x);
        else if (nested) nested(dir,ReduxStats.nested(y,x[0],x[1],nv));
        else {
            var pair=ReduxStats.paired(y,x[0],x[1],nv);
            warnings.add("R048 refers to r2_diff for squared correlations. Its PRSComparator script uses signed r_diff. "
                    +"Check the chosen statistic and direction. One-tail fields halve P irrespective of sign.");
            if (compare) {
                var tests=ReduxPrediction.likelihood(y,x[0],x[1],family.equals("binary12"));
                try (var f=output(dir,"comparison.tsv","r2redux_p","LRT_p_PRS1","LRT_p_PRS2")) {
                    f.printRecord(pair.signed().p(),tests.addSecond(),tests.addFirst());
                }
            }
            differences(dir,pair);
        }
    }

    private static void combine(Path dir, Map<String,Object> m, List<String> warnings, List<String> ids,
                                BitSet test, double[] y, double[][] x) throws IOException {
        warnings.add("R048 scales scores across all rows and outcomes across all usable rows before splitting. "
                +"This uses test data during preprocessing. Reserve independent data for prospective evaluation.");
        double[] a=ReduxStats.standardize(x[0]), b=ReduxStats.standardize(x[1]);
        double[] target=ReduxStats.standardize(Arrays.stream(y).filter(v->v!=-9).toArray());
        int nt=0;
        for (int i=0;i<y.length;i++) if (y[i]!=-9 && test.get(i)) nt++;
        int nv=target.length-nt;
        if (nt<3 || nv<3) throw new IOException("Require at least three usable rows in each of validation and test");
        double[][] tr=new double[3][nv], te=new double[3][nt];
        String[] held=new String[nt];
        int u=0,v=0;
        for (int i=0;i<y.length;i++) {
            if (y[i]==-9) continue;
            boolean hold=test.get(i);
            double[][] dest=hold?te:tr;
            if (hold) held[v]=ids.get(i);
            double response=target[u+v];
            int j=hold?v++:u++;
            dest[0][j]=response;
            dest[1][j]=a[i];
            dest[2][j]=b[i];
        }
        var fit=ReduxPrediction.combine(tr[0],tr[1],tr[2],te[1],te[2]);
        var prediction=fit.prediction();
        model(dir,te[0],new double[][]{prediction},nt);
        m.put("validation_rows",nv);
        m.put("test_rows",nt);
        try (var f=output(dir,"coefficients.tsv","first","second")) {
            f.printRecord(fit.first(),fit.second());
        }
        try (var f=output(dir,"predictions.tsv","id","prediction","standardized_outcome")) {
            for (int i=0;i<nt;i++) f.printRecord(held[i],prediction[i],te[0][i]);
        }
    }
}

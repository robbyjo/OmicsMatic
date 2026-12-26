/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class PerseusCli {
    private PerseusCli() {}
    private static final String HELP = """
            perseus webgestalt --input ranks.tsv --gmt sets.gmt --seed N --out NEW
              Supply gene and score columns. Use --min-size 10 --max-size 500 --permutations 1000.
              For WebGestaltR 1.0.1, omit --seed and supply --engine webgestaltr [--rscript PATH].
              Review sets.tsv, results.tsv and leading.tsv. See docs/literature/perseus/webgestalt.md.
            perseus ibaq --reference GROUP [--variance pooled|welch] --input matrix.tsv --design samples.tsv --out NEW
            perseus dia --seed N [--permutations 250] --input intensities.tsv --design samples.tsv --out NEW
              Optional dia --rank-by p|p-s0 writes ranked.tsv using log2 difference times P.
              With --permutations all, add --imputation-seeds N,N,... to vary only imputation.
              This includes --seed once, defaults to --rank-by p and writes seed-tests.tsv,
              seed-summary.tsv and seed-stability.tsv. See docs/literature/perseus/dia-ranks.md.
            perseus ttest|anova --seed N [--permutations 250] [--s0 0] --input matrix.tsv --design samples.tsv --out NEW
              For small designs, --permutations all enumerates every ordered balanced shuffle.
              In this mode omit --seed for ttest and anova. dia still needs --seed for imputation.
              Review thresholds.tsv for cumulative counts, q and the final 5% cutoff decision.
              Use protein_id and one column per sample. Design columns are sample and group.
              ibaq compares prepared log2 values to a reference (see protein-groups ibaq).
              dia takes unlogged nonnegative values, filters, log2 transforms and imputes by sample.
              For ttest or anova use --transform as-is (default) or log2-median on positive values.
              For ttest or dia, optional --first G1 --second G2 selects groups after preparation.
              Supply at least two samples per group.
              dia and ttest compare the first group minus the second in design order.
              Review WARNINGS.md. SKIP3 means restore a missing input. FAIL2 means correct inputs or options.
              Use a fresh output directory. Numerical comparisons only. See docs/literature/perseus.md.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args[0].equals("webgestalt")) return WebGestaltCli.run(args,out,err);
            String mode=args[0];
            var allowed=new HashSet<>(List.of("input","design","out"));
            switch (mode) {
                case "ibaq" -> allowed.addAll(List.of("reference","variance"));
                case "ttest" -> allowed.addAll(List.of("seed","s0","permutations","transform","first","second"));
                case "anova" -> allowed.addAll(List.of("seed","s0","permutations","transform"));
                case "dia" -> allowed.addAll(List.of("seed","permutations","first","second","rank-by","imputation-seeds"));
                default -> throw new IllegalArgumentException("Choose ibaq, dia, webgestalt, ttest or anova");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("perseus",mode,opts,out,err,
                    (dir,m,w) -> analyze(mode,opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See perseus --help.");
            return 2;
        }
    }

    private record Design(String[] samples,String[] groups,int[] membership,int[][] columns) {}

    private static Design design(Path file,boolean two) throws IOException {
        var samples=new LinkedHashSet<String>();
        var members=new LinkedHashMap<String,List<Integer>>();
        try (var table=open(file,"sample","group")) {
            for (var row:table) {
                var name=field(row,"sample");
                if (name.equals("protein_id") || !samples.add(name))
                    throw new IOException("Repeated or reserved sample "+name);
                members.computeIfAbsent(field(row,"group"),key->new ArrayList<>()).add(samples.size()-1);
            }
        }
        if (members.size()<2 || (two && members.size()!=2))
            throw new IOException(two?"Supply exactly two groups":"Supply at least two groups");
        var columns=new int[members.size()][];
        var membership=new int[samples.size()];
        int g=0;
        for (var group:members.values()) {
            if (group.size()<2) throw new IOException("Supply at least two samples in every group");
            columns[g]=group.stream().mapToInt(Integer::intValue).toArray();
            for (int i:group) membership[i]=g;
            g++;
        }
        return new Design(samples.toArray(String[]::new),members.keySet().toArray(String[]::new),membership,columns);
    }

    private static void analyze(String mode,Map<String,String> opts,Path dir,Map<String,Object> m,
                                List<String> warnings) throws IOException {
        Pin file=input(opts,"input"), layout=input(opts,"design");
        boolean dia=mode.equals("dia"), ibaq=mode.equals("ibaq"), anova=mode.equals("anova");
        Design d=design(layout.path(),!anova && !ibaq && !opts.containsKey("first"));
        int seed=0;
        boolean exhaustive="all".equals(opts.get("permutations"));
        if (exhaustive && !dia && opts.containsKey("seed"))
            throw new IOException("Remove --seed with --permutations all or use a numeric permutation count");
        if (!ibaq && (!exhaustive || dia)) {
            try { seed=Integer.parseInt(FollowupSupport.required(opts,"seed")); }
            catch (NumberFormatException ex) { throw new IOException("Supply a signed 32-bit integer --seed"); }
        }
        var ranking = dia ? PerseusDiaRanks.settings(opts,seed) : null;
        String[] header=new String[d.samples.length+1];
        header[0]="protein_id";
        System.arraycopy(d.samples,0,header,1,d.samples.length);
        var source=new ArrayList<double[]>();
        var ids=new ArrayList<String>();
        var unique=new HashSet<String>();
        try (var table=open(file.path(),header)) {
            for (var row:table) {
                var id=field(row,"protein_id");
                if (!unique.add(id)) throw new IOException("Repeated protein_id at row "+row.getRecordNumber());
                var values=new double[d.samples.length];
                for (int i=0;i<values.length;i++) {
                    String s=row.get(d.samples[i]);
                    values[i]=(s.isBlank() || s.equals("NA"))?Double.NaN:number(s,d.samples[i]);
                }
                ids.add(id);
                source.add(values);
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one measurement row");
        m.put("input_sha256",file.sha256());
        m.put("design_sha256",layout.sha256());
        m.put("groups",List.of(d.groups));
        m.put("samples",List.of(d.samples));
        m.put("input_rows",ids.size());
        var labels=new ArrayList<String>();
        var kept=new ArrayList<double[]>();
        double[][] raw = dia ? source.toArray(double[][]::new) : null;
        PerseusImputation.Result prepared = null;
        try (var exclude=output(dir,"excluded.tsv","protein_id","reason")) {
            if (dia) {
                prepared=PerseusImputation.prepare(raw,d.membership,seed);
                int j=0;
                for (int i=0;i<ids.size();i++) {
                    if (j<prepared.indices().length && prepared.indices()[j]==i) {
                        labels.add(ids.get(i));
                        kept.add(prepared.values()[j++]);
                    } else exclude.printRecord(ids.get(i),"no_complete_group");
                }
                writeImputation(dir,prepared,header,labels,source,m,warnings);
            } else {
                for (int i=0;i<ids.size();i++) {
                    double[] v=source.get(i);
                    if (Arrays.stream(v).anyMatch(Double::isNaN)) exclude.printRecord(ids.get(i),"incomplete");
                    else { labels.add(ids.get(i)); kept.add(v); }
                }
            }
        }
        m.put("retained_rows",kept.size());
        if (kept.size()!=ids.size()) warnings.add("Excluded "+(ids.size()-kept.size())+
                " incomplete rows. Check excluded.tsv and the selected samples.");
        if (kept.isEmpty()) warnings.add("NO TESTABLE ROWS. Check the design, missing values and measurement units.");
        double[][] data=kept.toArray(double[][]::new);
        if (ibaq) contrasts(dir,opts,d,labels,data,m,warnings);
        else {
            String transform=opts.getOrDefault("transform","as-is");
            if (transform.equals("log2-median")) transform(dir,data,d);
            else if (!transform.equals("as-is")) throw new IOException("Use --transform as-is or log2-median");
            m.put("transform",dia?"log2_shifted_normal":transform);
            Design chosen=select(d,opts);
            m.put("test_groups",List.of(chosen.groups));
            if (ranking != null && ranking.seeds().length > 1)
                PerseusDiaRanks.checkSize(ranking.seeds().length,data.length,
                        PerseusBalanced.all(chosen.columns).repetitions(),raw.length,d.samples.length);
            var report = permute(dir,opts,chosen,labels,data,m,warnings,seed,anova,dia);
            if (ranking != null)
                PerseusDiaRanks.write(dir,ranking,labels,raw,d.membership,prepared,chosen.columns,report,m,warnings);
        }
        file.check();
        layout.check();
    }

    private static Design select(Design d,Map<String,String> opts) throws IOException {
        if (!opts.containsKey("first") && !opts.containsKey("second")) return d;
        var levels=Arrays.asList(d.groups);
        int a=levels.indexOf(FollowupSupport.required(opts,"first"));
        int b=levels.indexOf(FollowupSupport.required(opts,"second"));
        if (a<0 || b<0 || a==b) throw new IOException("Specify two distinct design groups for --first and --second");
        return new Design(d.samples,new String[]{d.groups[a],d.groups[b]},d.membership,
                          new int[][]{d.columns[a],d.columns[b]});
    }

    private static void transform(Path dir,double[][] data,Design d) throws IOException {
        try (var writer=output(dir,"medians.tsv","sample","median_log2")) {
            if (data.length==0) return;
            double[] sample=new double[data.length];
            for (int j=0;j<d.samples.length;j++) {
                for (int i=0;i<data.length;i++) {
                    if (data[i][j]<=0) throw new IOException("Use positive intensities or NA with log2-median");
                    data[i][j]=Math.log(data[i][j])/Math.log(2);
                    sample[i]=data[i][j];
                }
                Arrays.sort(sample);
                double median=(sample[(sample.length-1)/2]+sample[sample.length/2])*0.5;
                writer.printRecord(d.samples[j],median);
                for (double[] row:data) row[j]-=median;
            }
        }
    }

    private static void writeImputation(Path dir,PerseusImputation.Result result,String[] header,List<String> ids,
                                         List<double[]> source,Map<String,Object> m,List<String> warnings) throws IOException {
        int changes=0;
        try (var mat=output(dir,"matrix.tsv",header);
             var report=output(dir,"imputed.tsv","protein_id","sample","log2_value");
             var parameters=output(dir,"parameters.tsv","sample","observed","missing","center","scale")) {
            for (int j=0;j<result.missing().length;j++)
                parameters.printRecord(header[j+1],ids.size()-result.missing()[j],result.missing()[j],
                        numeric(result.centers()[j]),numeric(result.scales()[j]));
            for (int i=0;i<ids.size();i++) {
                double[] row=result.values()[i], raw=source.get(result.indices()[i]);
                Object[] line=new Object[row.length+1];
                line[0]=ids.get(i);
                for (int j=0;j<row.length;j++) {
                    line[j+1]=row[j];
                    if (raw[j]==0 || Double.isNaN(raw[j])) {
                        report.printRecord(ids.get(i),header[j+1],row[j]);
                        changes++;
                    }
                }
                mat.printRecord(line);
            }
        }
        m.put("log2_imputed",changes);
        m.put("width",0.3);
        m.put("downshift",2.4);
        if (changes>0) warnings.add("Imputed "+changes+" values. Review imputed.tsv and parameters.tsv before using tests.");
    }
    private static Object numeric(double value) { return Double.isNaN(value)?"NA":value; }

    static boolean ibaqPass(PerseusStatistics.Test t) {
        return t.p()<0.05 && Math.abs(t.difference())>=Math.log(1.5)/Math.log(2);
    }

    private static void contrasts(Path dir,Map<String,String> opts,Design d,List<String> ids,double[][] rows,
                                  Map<String,Object> m,List<String> warnings) throws IOException {
        String ref=FollowupSupport.required(opts,"reference");
        int index=Arrays.asList(d.groups).indexOf(ref);
        if (index<0) throw new IOException("Choose an existing group as --reference");
        String variance=opts.getOrDefault("variance","pooled");
        if (!Set.of("welch","pooled").contains(variance)) throw new IOException("Use --variance pooled or welch");
        m.put("reference",ref);
        m.put("variance",variance);
        m.put("input_scale","log2");
        m.put("two_sided",true);
        m.put("minimum_fold_magnitude",1.5);
        m.put("p_strict_upper_bound",0.05);
        int zero=0, pass=0;
        try (var writer=output(dir,"results.tsv","protein_id","group","reference","difference","se","df","t","p","pass")) {
            for (int i=0;i<rows.length;i++) {
                for (int g=0;g<d.groups.length;g++) {
                    if (g==index) continue;
                    var t=PerseusStatistics.two(rows[i],d.columns[g],d.columns[index],variance.equals("welch"),0);
                    if (t.se()==0) zero++;
                    boolean selected=ibaqPass(t);
                    if (selected) pass++;
                    writer.printRecord(ids.get(i),d.groups[g],ref,t.difference(),t.se(),t.df(),t.statistic(),t.p(),selected);
                }
            }
        }
        m.put("passing_contrasts",pass);
        if (zero>0) warnings.add("Zero variance in "+zero+" comparisons. Review the original data. These tests return P=1.");
        warnings.add("Two-sided "+variance+" contrasts on log2 measurements. The P230 threshold uses unadjusted P. Check multiplicity before interpretation.");
    }

    private static PerseusStatistics.Report permute(Path dir,Map<String,String> opts,Design d,List<String> ids,double[][] rows,
                                Map<String,Object> m,List<String> warnings,int seed,boolean anova,boolean dia) throws IOException {
        double s0=dia?0.1:number(opts.getOrDefault("s0","0"),"s0");
        if (s0<0) throw new IOException("Use a nonnegative --s0");
        PerseusBalanced plan;
        if ("all".equals(opts.get("permutations"))) {
            plan=PerseusBalanced.all(d.columns);
            if (dia) m.put("imputation_seed",seed);
            m.put("randomization","balanced_exhaustive");
            warnings.add("Enumerated all "+plan.repetitions()+" ordered balanced permutations. "
                    +"Check thresholds.tsv for cumulative counts. This distribution is conditional on the prepared matrix.");
        } else {
            plan=PerseusBalanced.sampled(positive(opts.getOrDefault("permutations","250"),"permutations"),seed);
            m.put("seed",seed);
            m.put("randomization",anova?"balanced_separate_seeds":"balanced_shared_stream");
        }
        m.put("s0",s0);
        m.put("permutations",plan.repetitions());
        m.put("fdr_limit",0.05);
        m.put("ties","inclusive_joint_threshold");
        m.put("input_scale",dia?"unlogged":"as_supplied");
        var report=PerseusStatistics.permutation(rows,d.columns,anova,s0,plan);
        if (plan.exhaustive()) {
            try (var writer=output(dir,"thresholds.tsv","p_s0","observed_at_or_below","null_at_or_below",
                    "permutations","q","pass")) {
                for (var t:report.thresholds())
                    writer.printRecord(t.p(),t.observed(),t.nullCount(),plan.repetitions(),t.q(),t.selected());
            }
        }
        int zero=0,pass=0;
        try (var writer=output(dir,"results.tsv","protein_id","difference","df1","df2","statistic","p",
                               "statistic_s0","p_s0","q","pass")) {
            for (int i=0;i<rows.length;i++) {
                var t=report.tests()[i];
                if (t.se()==0) zero++;
                if (report.selected()[i]) pass++;
                writer.printRecord(ids.get(i),numeric(t.difference()),anova?d.groups.length-1:1,t.df(),
                        t.statistic(),t.p(),t.adjusted(),t.adjustedP(),report.q()[i],report.selected()[i]);
            }
        }
        m.put("selected_rows",pass);
        if (zero>0) warnings.add("Zero within-group variance in "+zero+" rows. Review those measurements. These tests return P=1.");
        warnings.add("Check the selected scale and group order. The 5% FDR cutoff uses the last qualifying threshold. Tied tails enter together.");
        return report;
    }
}

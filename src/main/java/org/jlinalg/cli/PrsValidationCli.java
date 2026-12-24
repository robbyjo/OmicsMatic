/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Discrimination in an independent cohort from fixed predictions or released estimates. */
final class PrsValidationCli {
    private PrsValidationCli() {}

    static final String HELP = """
            prs-validation evaluate --input TSV --scores COL,COL,... --case-rule caption|plot|all --out NEW
              Use cohort, trait, sample, outcome (0 or 1) and numeric score columns. Higher predicts case.
              Supply fixed predictions. Use NA to exclude a row from every paired model for that trait.
              auc.tsv gives rank AUC and Hanley-McNeil SE. paired.tsv gives paired DeLong differences
              from the first score, the baseline. No covariate fitting or group inference is performed.
            prs-validation reported --input TSV --case-rule caption|plot|all --out NEW
              Use cohort, trait, model, cases, controls, auc, se. Preserve supplied AUC and SE.
              The R037 caption uses >30 cases. The authors' plot code uses >40. Select explicitly.
              With all, keep every group with both classes. Intervals are AUC +/- 1.96 SE.
              Review exclusions.tsv and WARNINGS.md. Authorized local input only. No Workbench access.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP + PrsDcm.HELP + PrsComparison.HELP + EmergeWeights.HELP + AouPrsCli.HELP + PrsCalibration.HELP);
            return 0;
        }
        try {
            if (args[0].equals("emerge")) return EmergeWeights.run(args,out,err);
            if (args[0].equals("aouprs")) return AouPrsCli.run(args,out,err);
            if (args[0].equals("calibrate")) return PrsCalibration.run(args,out,err);
            if (args[0].equals("compare")) return PrsComparison.run(args,out,err);
            if (args[0].equals("dcm")) return PrsDcm.run(args,out,err);
            boolean reported = args[0].equals("reported");
            if (!reported && !args[0].equals("evaluate")) throw new IllegalArgumentException("Use evaluate, reported, compare, dcm, emerge, aouprs or calibrate");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), reported
                    ? Set.of("input","out","case-rule") : Set.of("input","out","case-rule","scores"));
            return VariantScoreAnalysis.execute("prs-validation",args[0],opts,out,err,
                    (dir,manifest,warnings) -> evaluate(opts,reported,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See prs-validation --help.");
            return 2;
        }
    }

    private record Group(String cohort, String trait) {
        String prefix() { return cohort + "\t" + trait + "\t"; }
    }
    private record Observation(boolean positive, double[] scores) {}
    private record Estimate(double auc, double[] placements) {}
    private static final class Stratum {
        final Set<String> samples = new HashSet<>();
        final List<Observation> rows = new ArrayList<>();
        int cases;
    }

    // Count opposite-class observations below each score block. Tied pairs receive half credit.
    // Store placements by input index so covariance is paired even if score order changes.
    private static Estimate empirical(Stratum stratum, int column) {
        var rows = stratum.rows;
        int p=stratum.cases, n=rows.size()-p;
        Integer[] order = new Integer[rows.size()];
        for (int i=0;i<order.length;i++) order[i]=i;
        Arrays.sort(order, Comparator.comparingDouble(i -> rows.get(i).scores[column]));
        int pos=0, neg=0;
        double[] placements = new double[order.length];
        double wins=0;
        for (int i=0;i<order.length;) {
            int j=i, dp=0;
            double score=rows.get(order[i]).scores[column];
            while (j<order.length && rows.get(order[j]).scores[column]==score) {
                if (rows.get(order[j]).positive) dp++;
                j++;
            }
            int dn=j-i-dp;
            wins += dp*(neg+dn*0.5);
            for (int k=i;k<j;k++) {
                int id=order[k];
                placements[id]=rows.get(id).positive ? (neg+dn*0.5)/n : (p-pos-dp*0.5)/p;
            }
            pos+=dp;
            neg+=dn;
            i=j;
        }
        return new Estimate(wins/((double)p*n),placements);
    }

    private static final class Results {
        final StringBuilder estimates = new StringBuilder("cohort\ttrait\tmodel\tcases\tcontrols\tauc\tse\tlower95\tupper95\tse_source\n");
        final StringBuilder paired = new StringBuilder("cohort\ttrait\tmodel\tbaseline\tauc_difference\tse\tlower95\tupper95\n");
        final StringBuilder excluded = new StringBuilder("cohort\ttrait\tmodel\treason\trows\n");
        int kept, filtered, incomplete, small, outside, degenerate;
        final int minimum;

        Results(int minimum) { this.minimum=minimum; }

        boolean eligible(Group g, String model, int p, int n) {
            if (p>=minimum && n>0) return true;
            filtered++;
            excluded.append(g.prefix()).append(model).append(p==0 || n==0 ? "\tclass_absent\t" : "\tcase_rule\t")
                    .append((long)p+n).append('\n');
            return false;
        }

        void add(Group g, String name, int p, int n, double auc, double se, String source) {
            double lo=auc-1.96*se, hi=auc+1.96*se;
            if (lo<0 || hi>1) outside++;
            if (auc==0 || auc==1 || se==0) degenerate++;
            estimates.append(g.prefix()).append(name).append('\t').append(p).append('\t').append(n)
                    .append('\t').append(auc).append('\t').append(se).append('\t').append(lo).append('\t')
                    .append(hi).append('\t').append(source).append('\n');
            kept++;
        }

        void contrast(Group g, Stratum s, String name, String baseline, Estimate a, Estimate b) {
            int p=s.cases, n=s.rows.size()-p;
            double delta=a.auc-b.auc;
            paired.append(g.prefix()).append(name).append('\t').append(baseline).append('\t').append(delta);
            if (p<2 || n<2) {
                small++;
                paired.append("\tNA\tNA\tNA\n");
                return;
            }
            double pos=0, neg=0;
            for (int i=0;i<s.rows.size();i++) {
                double dev=(a.placements[i]-b.placements[i])-delta;
                if (s.rows.get(i).positive) pos+=dev*dev;
                else neg+=dev*dev;
            }
            double se=Math.sqrt(pos/((double)p*(p-1))+neg/((double)n*(n-1)));
            paired.append('\t').append(se).append('\t').append(delta-1.96*se).append('\t').append(delta+1.96*se).append('\n');
        }
    }

    private static String label(CSVRecord row, String key) throws IOException {
        String x=field(row,key);
        if (!x.equals(x.strip()) || x.chars().anyMatch(Character::isISOControl) || x.equals("NA"))
            throw new IOException("Invalid "+key+" at row "+row.getRecordNumber()+". Check whitespace and missing labels");
        return x;
    }

    private static int count(CSVRecord row, String key) throws IOException {
        String value=field(row,key);
        return value.equals("0") ? 0 : positive(value,key);
    }

    private static void reported(Path file, Results results) throws IOException {
        record Key(Group group, String model) {}
        var seen=new HashSet<Key>();
        try (var table=open(file,"cohort","trait","model","cases","controls","auc","se")) {
            for (var row:table) {
                Group g=new Group(label(row,"cohort"),label(row,"trait"));
                String model=label(row,"model");
                if (!seen.add(new Key(g,model))) throw new IOException("Duplicate model for a cohort and trait");
                int p=count(row,"cases"), n=count(row,"controls");
                double auc=number(field(row,"auc"),"auc"), se=number(field(row,"se"),"se");
                if (auc<0 || auc>1 || se<0 || se>1) throw new IOException("Check proportions. AUC and SE must be in [0,1]");
                if (results.eligible(g,model,p,n)) results.add(g,model,p,n,auc,se,"supplied");
            }
        }
        if (seen.isEmpty()) throw new IOException("No reported estimates in input");
    }

    private static void predictions(Path file, Results results, String[] columns) throws IOException {
        var names=new HashSet<>(List.of("cohort","trait","sample","outcome"));
        for (String c:columns)
            if (c.isBlank() || !c.equals(c.strip()) || c.chars().anyMatch(Character::isISOControl) || !names.add(c))
                throw new IOException("Check --scores for duplicate, blank or reserved names");
        var strata=new LinkedHashMap<Group,Stratum>();
        try (var table=open(file,names.toArray(String[]::new))) {
            for (var row:table) {
                Group g=new Group(label(row,"cohort"),label(row,"trait"));
                var s=strata.computeIfAbsent(g,k -> new Stratum());
                if (!s.samples.add(label(row,"sample")))
                    throw new IOException("Repeated sample within a cohort and trait at row "+row.getRecordNumber());
                String outcome=field(row,"outcome");
                if (!outcome.equals("NA") && !outcome.equals("0") && !outcome.equals("1"))
                    throw new IOException("Expected outcome 0, 1 or NA at row "+row.getRecordNumber());
                boolean complete=!outcome.equals("NA");
                double[] values=new double[columns.length];
                for (int i=0;i<columns.length;i++) {
                    String value=field(row,columns[i]);
                    if (value.equals("NA")) complete=false;
                    else values[i]=number(value,columns[i]);
                }
                if (complete) {
                    boolean positive=outcome.equals("1");
                    s.rows.add(new Observation(positive,values));
                    if (positive) s.cases++;
                }
            }
        }
        if (strata.isEmpty()) throw new IOException("No validation rows in input");
        for (var entry:strata.entrySet()) {
            Group g=entry.getKey();
            Stratum s=entry.getValue();
            int missing=s.samples.size()-s.rows.size();
            if (missing>0) {
                results.incomplete+=missing;
                results.excluded.append(g.prefix()).append("*\tincomplete\t").append(missing).append('\n');
            }
            int p=s.cases,n=s.rows.size()-p;
            if (!results.eligible(g,"*",p,n)) continue;
            Estimate baseline=null;
            for (int j=0;j<columns.length;j++) {
                Estimate fit=empirical(s,j);
                results.add(g,columns[j],p,n,fit.auc,StudyStatsTests.seAuc(fit.auc,p,n),"Hanley-McNeil");
                if (j==0) baseline=fit;
                else results.contrast(g,s,columns[j],columns[0],fit,baseline);
            }
        }
    }

    private static void evaluate(Map<String,String> opts, boolean summary, Path dir,
                                 Map<String,Object> manifest, List<String> warnings) throws IOException {
        String rule=FollowupSupport.required(opts,"case-rule");
        int minimum=switch(rule) {
            case "caption" -> 31;
            case "plot" -> 41;
            case "all" -> 1;
            default -> throw new IOException("Specify --case-rule caption, plot or all");
        };
        Pin file=input(opts,"input");
        var results=new Results(minimum);
        if (summary) reported(file.path(),results);
        else predictions(file.path(),results,FollowupSupport.required(opts,"scores").split(",",-1));
        file.check();
        if (results.kept==0) throw new VariantScoreAnalysis.Unavailable(
                "No eligible estimates. Check missing values, both outcome classes and the selected case rule");
        if (results.incomplete>0) warnings.add(results.incomplete+" incomplete rows removed from every score in the corresponding group. Review exclusions.tsv.");
        if (results.filtered>0) warnings.add(results.filtered+" groups failed the case rule or lacked both classes. Review exclusions.tsv.");
        if (results.small>0) warnings.add("Paired SE and limits require at least two observations in each class. NA marks unavailable results.");
        if (results.outside>0) warnings.add("Normal AUC limits extend beyond [0,1]. Review the sample size and supplied uncertainty. Limits were left untruncated.");
        if (results.degenerate>0) warnings.add("Boundary AUC or zero SE. Review ties, prediction independence and sample size before interpreting limits.");
        manifest.put("input_sha256",file.sha256());
        manifest.put("minimum_cases",minimum);
        manifest.put("estimates",results.kept);
        manifest.put("incomplete_rows",results.incomplete);
        manifest.put("filtered_groups",results.filtered);
        manifest.put("paired_method",summary ? "none" : "DeLong, model minus first score");
        Files.writeString(dir.resolve("auc.tsv"),results.estimates);
        Files.writeString(dir.resolve("exclusions.tsv"),results.excluded);
        if (!summary) Files.writeString(dir.resolve("paired.tsv"),results.paired);
    }
}

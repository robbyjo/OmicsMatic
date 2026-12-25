/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.stats.MarginalComparisons;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class FactorialCli {
    private FactorialCli() {}
    private static final String HELP="""
            factorial MODE --input FILE --out NEW
              ordinary   id, A, B, value. Unique independent rows. Default full interaction.
                         [--model full|additive] [--ss III|II|I]
                         [--compare none|cells|A|B|A-within-B|B-within-A] [--adjust METHOD] [--alpha 0.05]
              repeated   Complete subject blocks. Default --design matched uses subject, A, B, value.
                         For one repeated factor use --design one-way with subject, B, value.
                         [--correction gg|none] [--compare none|A-within-B|B-within-A] (one-way uses B)
                         [--control LABEL] [--family separate|joint] [--alpha 0.05]
                         [--adjust holm|holm-sidak|sidak|bonferroni|dunnett|none] (default holm)
                         Dunnett requires --control for B comparisons within a single stratum at a time.
                         gg uses paired or Welch follow-ups. none uses pooled error terms.
                         See docs/literature/repeated-comparisons.md.
              mixed      subject, A, B, value. Random intercept REML for observed visits. NA allowed.
                         [--design matched|block] [--df satterthwaite|kenward-roger|legacy] [--boundary fail|legacy]
                         [--compare none|A|B|A-within-B|B-within-A|cells] [--family separate|joint]
                         [--posthoc model|observed-welch] [--alpha 0.05] [--adjust METHOD]
                         Also supports holm / holm-sidak. See docs/literature/factorial-mixed.md.
              contrasts  level, estimate. Supply a square named --covariance FILE plus --df NUMBER.
                         [--adjust METHOD] [--alpha 0.05]  Use estimates on a common fitted scale.
              letters    level and a symmetric matrix of adjusted p-values. Diagonal 1. [--alpha 0.05]
            METHOD is tukey (default), sidak, bonferroni or none. Use tab-separated files. Only mixed permits missing responses.
            See docs/literature/factorial.md. Read WARNINGS.md. SKIP3 means restore the missing file.
            FAIL2 means fix the input or options. Retry in a fresh output directory.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var options=new HashSet<>(Set.of("input","out"));
            options.addAll(switch (mode) {
                case "ordinary" -> Set.of("model","ss","compare","adjust","alpha");
                case "mixed" -> Set.of("compare","alpha","adjust","design","df","boundary","posthoc","family");
                case "repeated" -> Set.of("design","correction","compare","control","family","alpha","adjust");
                case "contrasts" -> Set.of("covariance","df","adjust","alpha");
                case "letters" -> Set.of("alpha");
                default -> throw new IllegalArgumentException("Choose ordinary, repeated, mixed, contrasts or letters");
            });
            String[] local=Arrays.stream(args).skip(1).filter(a->!a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var opts=FollowupSupport.options(local,options);
            return VariantScoreAnalysis.execute("factorial",mode,opts,out,err,(dir,meta,warnings)->{
                Pin file=input(opts,"input");
                meta.put("input_sha256",file.sha256());
                double alpha=number(opts.getOrDefault("alpha","0.05"),"alpha");
                if (!(alpha>0 && alpha<1)) throw new IOException("Choose alpha strictly between zero and one");
                String adjust=opts.getOrDefault("adjust","tukey");
                switch (mode) {
                    case "mixed" -> MixedFactorial.run(file.path(),dir,opts,meta,warnings,alpha);
                    case "repeated" -> repeated(file.path(),dir,opts,meta,warnings,alpha);
                    case "ordinary" -> ordinary(file.path(),dir,opts,meta,warnings,alpha,adjust);
                    case "contrasts" -> contrasts(file.path(),dir,opts,meta,warnings,alpha,adjust);
                    case "letters" -> letters(file.path(),dir,meta,warnings,alpha);
                }
                file.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See factorial --help.");
            return 2;
        }
    }

    private static String label(CSVRecord row,String name) throws IOException {
        String value=field(row,name);
        if (value.equals("NA")) throw new IOException("Missing "+name+" at row "+row.getRecordNumber());
        return value;
    }

    private static final String[] EFFECTS={"term","ss","df","ms","error_ss","error_df","error_ms",
            "F","p","epsilon","tested_df","tested_error_df"};

    private static void repeated(Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                                 List<String> warnings,double alpha) throws IOException {
        boolean gg=switch (opts.getOrDefault("correction","gg")) {
            case "gg" -> true;
            case "none" -> false;
            default -> throw new IOException("Choose gg or none");
        };
        boolean oneWay=switch (opts.getOrDefault("design","matched")) {
            case "one-way" -> true;
            case "matched" -> false;
            default -> throw new IOException("Choose --design matched or one-way");
        };
        var data=new ArrayList<RepeatedFactorial.Row>();
        String[] fields=oneWay ? new String[]{"subject","B","value"} : new String[]{"subject","A","B","value"};
        try (var in=open(file,org.apache.commons.csv.CSVFormat.TDF.builder()
                .setIgnoreSurroundingSpaces(false).get(),fields)) {
            if (oneWay && in.getHeaderNames().size()!=fields.length)
                throw new IOException("Supply only subject, B and value for one-way. Check the design before removing any grouping");
            for (var row:in) data.add(new RepeatedFactorial.Row(label(row,"subject"),oneWay ? "B" : label(row,"A"),
                    label(row,"B"),number(field(row,"value"),"value")));
        }
        var fit=RepeatedFactorial.fit(data,gg,oneWay);
        RepeatedComparisons.write(dir,data,fit,opts,meta,warnings,gg,oneWay,alpha);
        try (var out=output(dir,"anova.tsv",EFFECTS)) {
            for (var e:fit.effects()) out.printRecord(e.term(),e.ss(),e.df(),e.ss()/e.df(),e.errorSS(),
                    e.errorDf(),e.errorSS()/e.errorDf(),e.f(),e.p(),e.epsilon(),e.epsilon()*e.df(),e.epsilon()*e.errorDf());
        }
        meta.put("subjects",fit.subjects());
        meta.put("observations",data.size());
        meta.put("greenhouse_geisser_epsilon",fit.epsilon());
        meta.put("correction",gg ? "gg" : "none");
        meta.put("design",oneWay ? "one-way" : "matched");
        warnings.add("Verify subject identifiers and complete matching across B."
                + (oneWay ? "" : " A is a between-subject factor."));
        if (!gg) warnings.add("Uncorrected within-subject tests assume sphericity. Review --correction gg.");
    }

    private static void ordinary(Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                                 List<String> warnings,double alpha,String adjust) throws IOException {
        boolean additive=switch (opts.getOrDefault("model","full")) {
            case "full" -> false;
            case "additive" -> true;
            default -> throw new IOException("Choose full or additive");
        };
        String type=opts.getOrDefault("ss","III"),compare=opts.getOrDefault("compare","none");
        if (compare.equals("none") && (opts.containsKey("adjust") || opts.containsKey("alpha")))
            throw new IOException("Specify a --compare family for --adjust or --alpha");
        var data=new ArrayList<OrdinaryFactorial.Row>();
        var ids=new HashSet<String>();
        try (var in=open(file,"id","A","B","value")) {
            if (in.getHeaderNames().contains("subject"))
                throw new IOException("Check matching. Use repeated for subject-level blocks or supply independent id rows");
            for (var row:in) {
                if (!ids.add(label(row,"id"))) throw new IOException("Repeated id. Check independence or choose repeated");
                data.add(new OrdinaryFactorial.Row(label(row,"A"),label(row,"B"),number(field(row,"value"),"value")));
            }
        }
        var fit=OrdinaryFactorial.fit(data,type,compare,additive);
        try (var out=output(dir,"anova.tsv",EFFECTS);
             var cells=output(dir,"cells.tsv","level","A","B","n","mean")) {
            for (var e:fit.effects()) out.printRecord(e.term(),e.ss(),e.df(),e.ss()/e.df(),e.errorSS(),
                    e.errorDf(),e.errorSS()/e.errorDf(),e.f(),e.p(),1,e.df(),e.errorDf());
            for (var c:fit.cells()) cells.printRecord(c.level(),c.a(),c.b(),c.observations(),c.estimate());
        }
        meta.put("model",additive ? "additive" : "full");
        meta.put("ss",type);
        meta.put("compare",compare);
        meta.put("observations",data.size());
        warnings.add("Confirm independent observations and common error variance. Use repeated for matched blocks.");
        if (additive) warnings.add("Additive fit assumes zero interaction. No interaction test was performed.");
        if (!compare.equals("none")) {
            if (compare.equals("A") || compare.equals("B"))
                warnings.add("Marginal comparisons weight levels equally. Review any interaction before interpreting averages.");
            if (fit.families().size()>1)
                warnings.add("Multiplicity is adjusted separately within each family. No across-family adjustment was applied.");
            pairs(dir,fit.families(),null,fit.errorDf(),adjust,alpha,meta,warnings);
        }
    }

    private static void pairs(Path dir,List<OrdinaryFactorial.Family> families,double[][] supplied,
                              double df,String adjust,double alpha,Map<String,Object> meta,
                              List<String> warnings) throws IOException {
        try (var means=output(dir,"means.tsv","family","level","A","B","estimate","se");
             var pairs=output(dir,"pairs.tsv","family","first","second","estimate","se","df","t","p","adjusted","lower","upper")) {
            for (var family:families) {
                int n=family.means().size();
                if (n>512) throw new IOException("Choose a comparison family with at most 512 means");
                double[] estimates=new double[n];
                double[][] cov=supplied==null ? new double[n][n] : supplied;
                for (int i=0;i<n;i++) {
                    var m=family.means().get(i);
                    estimates[i]=m.estimate();
                    if (supplied==null) cov[i][i]=m.variance();
                    means.printRecord(family.id(),m.level(),m.a(),m.b(),m.estimate(),Math.sqrt(cov[i][i]));
                }
                for (var p:MarginalComparisons.compare(estimates,cov,df,adjust,alpha))
                    pairs.printRecord(family.id(),family.means().get(p.first()).level(),
                            family.means().get(p.second()).level(),p.estimate(),p.se(),df,p.t(),
                            p.p(),p.adjusted(),p.lower(),p.upper());
            }
        }
        meta.put("adjust",adjust);
        meta.put("alpha",alpha);
        meta.put("families",families.size());
        if (adjust.equals("none")) warnings.add("Pairwise tests and intervals are unadjusted for multiple comparisons.");
        if (adjust.equals("sidak")) warnings.add("Sidak calibration assumes independent tests. Review overlapping contrasts.");
    }

    private record Matrix(List<String> names,double[][] values) {}

    private static Matrix matrix(Path file) throws IOException {
        try (var in=open(file,"level")) {
            var header=in.getHeaderNames();
            int n=header.size()-1;
            if (n<2 || n>512 || !header.get(0).equals("level"))
                throw new IOException("Use level followed by 2 to 512 unique column labels");
            var names=List.copyOf(header.subList(1,n+1));
            double[][] values=new double[n][n];
            int i=0;
            for (var row:in) {
                if (i>=n || !label(row,"level").equals(names.get(i)))
                    throw new IOException("Match matrix row names to column names in order");
                for (int j=0;j<n;j++) values[i][j]=number(row.get(j+1),names.get(j));
                i++;
            }
            if (i!=n) throw new IOException("Complete the square matrix");
            return new Matrix(names,values);
        }
    }

    private static void contrasts(Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                                  List<String> warnings,double alpha,String adjust) throws IOException {
        if (!opts.containsKey("df")) throw new IOException("Supply common finite --df for all comparisons");
        double df=number(opts.get("df"),"df");
        Pin pin=input(opts,"covariance");
        var cov=matrix(pin.path());
        var means=new ArrayList<OrdinaryFactorial.Mean>();
        try (var in=open(file,"level","estimate")) {
            for (var row:in) {
                String level=label(row,"level");
                int i=means.size();
                if (i>=cov.names.size() || !level.equals(cov.names.get(i)))
                    throw new IOException("Match estimate levels with the covariance matrix in order");
                means.add(new OrdinaryFactorial.Mean(level,"","",number(field(row,"estimate"),"estimate"),cov.values[i][i],0));
            }
        }
        if (means.size()!=cov.names.size()) throw new IOException("Supply one estimate per covariance row");
        pairs(dir,List.of(new OrdinaryFactorial.Family("estimates",means)),cov.values,df,adjust,alpha,meta,warnings);
        pin.check();
        meta.put("covariance_sha256",pin.sha256());
        meta.put("df",df);
        warnings.add("Verify the means, covariance and common degrees of freedom came from the same fitted model and scale.");
    }

    private static void letters(Path file,Path dir,Map<String,Object> meta,List<String> warnings,
                                double alpha) throws IOException {
        var p=matrix(file);
        var result=CompactLetters.assign(p.values,alpha);
        try (var out=output(dir,"letters.tsv","level","letters")) {
            for (int i=0;i<result.size();i++) out.printRecord(p.names.get(i),result.get(i));
        }
        meta.put("alpha",alpha);
        meta.put("levels",result.size());
        warnings.add("Supply adjusted p-values for one family. Shared letters indicate failure to reject a difference. They do not establish equivalence.");
    }
}

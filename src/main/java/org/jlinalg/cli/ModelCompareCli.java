/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import org.apache.commons.csv.CSVRecord;
import jdistlib.Normal;

/** Comparisons on supplied outcomes, predictions and fitted model summaries. */
final class ModelCompareCli {
    private ModelCompareCli() {}
    private static final double LIMIT = 1.959963984540054;
    private static final String HELP = """
            model-compare MODE --input table.tsv --out NEW [options]
              roc --scores A[,B,...] [--direction higher|lower|auto] [--compare first|previous]
                  [--subset all|evaluation|unrelated|evaluation-unrelated]
                  Supply id, outcome (0/1), selected columns and requested split or unrelated flags.
              reported [--compare first|previous]   model, n, auc and optional published_delta
              nagelkerke                           model, n, null_deviance, deviance
              cocor [--alternative two-sided|greater|less]   id, r1, n1, r2, n2 (independent groups)
              bootstrap --seed N                   id, y, first and optional second
              residual --seed N                    id, y, x, covariate (paired differences)
              partial --seed N [--covariates A,B]  id, y, score and any named numeric covariates
              Resampling modes accept --draws N (default 10000, ordinary paired row draws).
              Use independent rows. Supply complete numeric values except NA as documented for roc.
              Review WARNINGS.md. SKIP3 means restore missing inputs. FAIL2 means fix inputs or options.
              See docs/literature/model-compare.md for assumptions and limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var allowed=new HashSet<>(List.of("input","out"));
            switch (mode) {
                case "roc" -> allowed.addAll(List.of("scores","direction","compare","subset"));
                case "reported" -> allowed.add("compare");
                case "nagelkerke" -> { }
                case "cocor" -> allowed.add("alternative");
                case "bootstrap","residual" -> allowed.addAll(List.of("seed","draws"));
                case "partial" -> allowed.addAll(List.of("seed","draws","covariates"));
                default -> throw new IllegalArgumentException("Choose a documented model-compare mode");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("model-compare",mode,opts,out,err,(dir,m,w) -> {
                Pin file=input(opts,"input");
                m.put("input_sha256",file.sha256());
                switch (mode) {
                    case "roc" -> ModelRoc.run(file.path(),dir,opts,m,w);
                    case "reported" -> reported(file.path(),dir,opts,m,w);
                    case "nagelkerke" -> nagelkerke(file.path(),dir,m,w);
                    case "cocor" -> cocor(file.path(),dir,opts,m,w);
                    default -> resample(file.path(),dir,mode,opts,m,w);
                }
                file.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See model-compare --help.");
            return 2;
        }
    }

    private static String unique(CSVRecord row, String name, Set<String> seen) throws IOException {
        String id=field(row,name);
        if (!seen.add(id)) throw new IOException("Duplicate "+name+" at record "+row.getRecordNumber());
        return id;
    }

    private static void recordCount(Set<String> seen, Map<String,Object> meta) throws IOException {
        if (seen.isEmpty()) throw new IOException("Supply at least one data row");
        meta.put("rows",seen.size());
    }

    private static double value(CSVRecord r, String name) throws IOException {
        return number(field(r,name),name);
    }

    // The supplied null may include covariates. Both fits must use the same subjects.
    private static void nagelkerke(Path file, Path dir, Map<String,Object> meta, List<String> warnings) throws IOException {
        var seen=new HashSet<String>();
        int worse=0;
        try (var in=open(file,"model","n","null_deviance","deviance");
             var out=output(dir,"results.tsv","model","n","null_deviance","deviance","r2")) {
            for (var r:in) {
                String id=unique(r,"model",seen);
                int n=positive(field(r,"n"),"n");
                double d0=value(r,"null_deviance"), d=value(r,"deviance");
                if (d0<=0 || d<0) throw new IOException("Require positive null and nonnegative fitted deviances");
                double r2=Math.expm1((d-d0)/n)/Math.expm1(-d0/n);
                if (!Double.isFinite(r2)) throw new IOException("Deviances exceed numeric range");
                if (d>d0) worse++;
                out.printRecord(id,n,d0,d,r2==0 ? 0.0 : r2);
            }
        }
        if (worse>0) warnings.add(worse+" fitted deviances exceed the null. Check model order and identical rows.");
        recordCount(seen,meta);
    }

    private record Fisher(double r,double z,double scale) {
        static Fisher read(CSVRecord row, String suffix) throws IOException {
            double r=value(row,"r"+suffix);
            int n=positive(field(row,"n"+suffix),"n"+suffix);
            if (Math.abs(r)>=1 || n<=3) throw new IOException("Require -1 < r < 1 and n > 3 at row "+row.getRecordNumber());
            return new Fisher(r,(Math.log1p(r)-Math.log1p(-r))/2,1/Math.sqrt(n-3));
        }
        double lower() { return Math.tanh(z-LIMIT*scale); }
        double upper() { return Math.tanh(z+LIMIT*scale); }
    }

    private static void cocor(Path file, Path dir, Map<String,String> opts, Map<String,Object> meta,
                              List<String> warnings) throws IOException {
        String alt=opts.getOrDefault("alternative","two-sided");
        if (!Set.of("two-sided","greater","less").contains(alt)) throw new IOException("Invalid --alternative");
        meta.put("alternative",alt);
        var seen=new HashSet<String>();
        try (var in=open(file,"id","r1","n1","r2","n2");
             var out=output(dir,"results.tsv","id","difference","z","p","lower95","upper95")) {
            for (var r:in) {
                String id=unique(r,"id",seen);
                Fisher a=Fisher.read(r,"1"), b=Fisher.read(r,"2");
                double d=a.r-b.r, z=(a.z-b.z)/Math.hypot(a.scale,b.scale);
                double p=switch (alt) {
                    case "greater" -> Normal.cumulative(-z,0,1,true,false);
                    case "less" -> Normal.cumulative(z,0,1,true,false);
                    default -> 2*Normal.cumulative(-Math.abs(z),0,1,true,false);
                };
                out.printRecord(id,d,z,p,d-Math.hypot(a.r-a.lower(),b.upper()-b.r),
                        d+Math.hypot(a.upper()-a.r,b.r-b.lower()));
            }
        }
        recordCount(seen,meta);
        warnings.add("Check that the two groups are independent. The Zou interval is two-sided for every alternative.");
    }

    private static void reported(Path file, Path dir, Map<String,String> opts, Map<String,Object> meta,
                                 List<String> warnings) throws IOException {
        String compare=opts.getOrDefault("compare","first");
        if (!Set.of("first","previous").contains(compare)) throw new IOException("Invalid --compare");
        meta.put("compare",compare);
        var seen=new HashSet<String>();
        try (var in=open(file,"model","n","auc");
             var out=output(dir,"results.tsv","model","baseline","n","auc","delta","published_delta","residual")) {
            String baseline=null;
            double reference=0;
            int count=0;
            for (var row:in) {
                String id=unique(row,"model",seen);
                int n=positive(field(row,"n"),"n");
                double auc=value(row,"auc");
                if (auc<0 || auc>1) throw new IOException("AUC must be in [0,1]");
                if (baseline!=null) {
                    if (n!=count) throw new IOException("Check unequal model sizes before comparing");
                    double delta=auc-reference;
                    boolean given=row.isMapped("published_delta") && !field(row,"published_delta").equals("NA");
                    double pub=given ? value(row,"published_delta") : 0;
                    if (Math.abs(pub)>1) throw new IOException("Published difference must be in [-1,1]");
                    out.printRecord(id,baseline,n,auc,delta,given ? pub : "NA",given ? delta-pub : "NA");
                }
                if (baseline==null || compare.equals("previous")) {
                    baseline=id;
                    count=n;
                    reference=auc;
                }
            }
        }
        if (seen.size()<2) throw new IOException("Supply at least two AUCs");
        recordCount(seen,meta);
        warnings.add("Reported AUCs only. Check rounding and common membership. Paired uncertainty requires individual scores.");
    }

    private static void resample(Path file, Path dir, String mode, Map<String,String> opts,
                                 Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!opts.containsKey("seed")) throw new IOException("Supply --seed");
        boolean partial=mode.equals("partial"), residual=mode.equals("residual");
        int seed=positive(opts.get("seed"),"seed");
        int draws=positive(opts.getOrDefault("draws","10000"),"draws");
        if (draws<2 || draws>1_000_000) throw new IOException("Choose 2 to 1000000 draws");
        var seen=new HashSet<String>();
        List<String> columns=new ArrayList<>(residual ? List.of("y","x","covariate") : List.of("y",partial ? "score" : "first"));
        if (opts.containsKey("covariates")) {
            for (String c:opts.get("covariates").split(",",-1)) {
                if (c.isBlank() || c.equals("id") || columns.contains(c))
                    throw new IOException("Supply distinct named covariates");
                columns.add(c);
            }
        }
        List<double[]> data=new ArrayList<>();
        try (var in=open(file,"id","y",columns.get(1))) {
            if (!partial && !residual && in.getHeaderMap().containsKey("second")) columns.add("second");
            if (!in.getHeaderMap().keySet().containsAll(columns)) throw new IOException("Missing covariate column");
            for (var row:in) {
                unique(row,"id",seen);
                if ((long)seen.size()*draws>25_000_000L || (long)seen.size()*columns.size()>5_000_000L)
                    throw new IOException("Reduce draw count or table size. Limit 25M resampled rows and 5M input cells");
                double[] a=new double[columns.size()];
                for (int i=0;i<a.length;i++) a[i]=value(row,columns.get(i));
                data.add(a);
            }
        }
        recordCount(seen,meta);
        meta.put("columns",columns);
        meta.put("seed",seed);
        meta.put("draws",draws);
        var series=new double[columns.size()][data.size()];
        for (int i=0;i<data.size();i++)
            for (int j=0;j<columns.size();j++) series[j][i]=data.get(i)[j];

        ModelBootstrap.Result fit;
        String[] metrics;
        if (partial) {
            fit=ModelRefit.compute(series[0],series[1],Arrays.copyOfRange(series,2,series.length),draws,seed);
            metrics=new String[]{"partial_r2","adjusted_partial_r2"};
        } else if (residual) {
            fit=ModelBootstrap.residual(series[0],series[1],series[2],draws,seed);
            metrics=new String[]{"difference_r_fixed","difference_r_squared_refit"};
        } else {
            fit=ModelBootstrap.compute(series[0],series[1],series.length==3 ? series[2] : null,draws,seed);
            metrics=new String[]{"r1","r1_squared","r2","r2_squared","difference_r","difference_r_squared"};
        }
        meta.put("undefined_draws",fit.invalid());
        if (fit.invalid()>0)
            warnings.add(fit.invalid()+" undefined bootstrap draws. Check constant series, rank and valid counts.");
        if (residual || (!partial && series.length==3))
            warnings.add("The nonpositive fraction counts paired draws at or below zero. It is descriptive, not a calibrated test.");
        if (draws<1000) warnings.add("Few resamples. Increase --draws to check interval stability.");
        try (var out=output(dir,"results.tsv","metric","estimate","valid","bias","se",
                "normal_lower95","normal_upper95","percentile_lower95","percentile_upper95","fraction_nonpositive")) {
            for (int i=0;i<fit.observed().length;i++) {
                int index=i;
                double[] x=Arrays.stream(fit.replicates()).mapToDouble(a->a[index]).filter(Double::isFinite).toArray();
                if (x.length<2) throw new IOException("Too few defined draws. Check input variation and increase --draws");
                double t=fit.observed()[i], mean=Arrays.stream(x).average().orElseThrow();
                double se=Math.sqrt(Arrays.stream(x).map(v->(v-mean)*(v-mean)).sum()/(x.length-1));
                double[] limits=ModelBootstrap.percentile(x,.95);
                double center=2*t-mean;
                if (!Double.isFinite(center) || !Double.isFinite(se)) throw new IOException("Resampling exceeded numeric range");
                if (se==0) warnings.add("Constant replicates for "+metrics[i]+". Interpret zero-width intervals cautiously.");
                out.printRecord(metrics[i],t,x.length,mean-t,se,center-LIMIT*se,center+LIMIT*se,limits[0],limits[1],
                        metrics[i].startsWith("difference_") && x.length==draws
                                ? Arrays.stream(x).filter(v->v<=0).count()/(double)draws : "NA");
            }
        }
    }
}

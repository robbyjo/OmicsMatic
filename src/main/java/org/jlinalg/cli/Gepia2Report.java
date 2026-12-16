/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.function.IntPredicate;
import jdistlib.T;

/** Invert reported two-sided Pearson tests using declared reporting intervals. */
final class Gepia2Report {
    private Gepia2Report() {}

    static final String HELP = """
            gepia2 audit-report --input FILE.tsv[.gz] --out NEW [--min-n 3 --max-n 5000]
            Header: cohort, feature, r, p, r_half_width, p_half_width, p_mode (tabs).
            In rounded mode, half-widths specify closed intervals clipped to [-1,1] and [0,1].
            In upper-bound mode, P is an inclusive upper bound and p_half_width must be zero.
            intervals.tsv gives compatible integer complete-pair counts for each cohort and feature.
            cohorts.tsv intersects them assuming a common cohort size. Two-sided Pearson, n-2 df.
            These conditional ranges may continue beyond the supplied search bounds.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input","out","min-n","max-n"));
            return VariantScoreAnalysis.execute("GEPIA2","audit-report",opt,out,err,
                    (work, manifest, warnings) -> audit(opt,work,manifest,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gepia2 audit-report --help.");
            return 2;
        }
    }

    private record Pair(String cohort, String feature) {}
    private record Range(int low, int high) {
        boolean empty() { return low > high; }
        int count() { return empty() ? 0 : high-low+1; }
        Object first() { return empty() ? "NA" : low; }
        Object last() { return empty() ? "NA" : high; }
        Range intersect(Range other) { return new Range(Math.max(low,other.low), Math.min(high,other.high)); }
    }

    private static double number(String text,double min,double max,String name,int line) throws IOException {
        double value;
        try { value=Double.parseDouble(text); }
        catch (NumberFormatException ex) { throw new IOException("Invalid " + name + " at line " + line); }
        if (!Double.isFinite(value) || value < min || value > max) throw new IOException("Invalid " + name + " at line " + line);
        return value;
    }

    private static double logProbability(double r,int n) {
        if (r==0) return 0;
        if (r==1) return Double.NEGATIVE_INFINITY;
        double df=n-2.0;
        double t=r*Math.sqrt(df/((1-r)*(1+r)));
        return Math.min(0,Math.log(2.0)+T.cumulative(t,df,false,true));
    }

    private static int firstTrue(int min,int max,IntPredicate condition) {
        int left=min, right=max+1;
        while (left<right) {
            int mid=left+(right-left)/2;
            if (condition.test(mid)) right=mid;
            else left=mid+1;
        }
        return left;
    }

    private static Range compatible(double rLow,double rHigh,double pLow,double pHigh,int min,int max) {
        double minR=rLow<=0 && rHigh>=0 ? 0 : Math.min(Math.abs(rLow),Math.abs(rHigh));
        double maxR=Math.max(Math.abs(rLow),Math.abs(rHigh));
        double logLo=Math.log(pLow), logHi=Math.log(pHigh);
        // Preserve mathematical equality at finite floating-point endpoints.
        double lo=Double.isFinite(logLo) ? logLo-8*Math.ulp(Math.max(1,Math.abs(logLo))) : logLo;
        double hi=Double.isFinite(logHi) ? logHi+8*Math.ulp(Math.max(1,Math.abs(logHi))) : logHi;
        int first=firstTrue(min,max,n -> logProbability(maxR,n)<=hi);
        int last=firstTrue(min,max,n -> logProbability(minR,n)<lo)-1;
        return new Range(first,last);
    }

    private static void audit(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=Path.of(FollowupSupport.required(opt,"input"));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing reported correlations " + path);
        int min=FollowupSupport.integer(opt,"min-n",3,3,10000000);
        int max=FollowupSupport.integer(opt,"max-n",5000,min,10000000);
        if (max<min) throw new IOException("--max-n must be at least --min-n");
        var common=new LinkedHashMap<String,Range>();
        var rows=new LinkedHashMap<String,Integer>();
        var seen=new HashSet<Pair>();
        try (var in=FollowupSupport.textReader(path);
             var out=VariantScoreAnalysis.output(work,"intervals.tsv","cohort","feature","r","p","p_mode","r_low","r_high",
                     "p_low","p_high","n_min","n_max","count","touches_min","touches_max")) {
            String header=in.readLine();
            var h=PascalNative.header(header,"cohort","feature","r","p","r_half_width","p_half_width","p_mode");
            int width=header.split("\\t",-1).length;
            int line=1;
            for (String s; (s=in.readLine())!=null;) {
                line++;
                String[] f=s.split("\\t",-1);
                if (f.length!=width) throw new IOException("Incorrect column count at line " + line);
                String cohort=f[h.get("cohort")].strip(), feature=f[h.get("feature")].strip(), mode=f[h.get("p_mode")].strip();
                if (cohort.isEmpty() || feature.isEmpty() || !seen.add(new Pair(cohort,feature)))
                    throw new IOException("Empty or repeated cohort/feature at line " + line);
                double r=number(f[h.get("r")],-1,1,"r",line);
                double p=number(f[h.get("p")],0,1,"p",line);
                double rw=number(f[h.get("r_half_width")],0,2,"r_half_width",line);
                double pw=number(f[h.get("p_half_width")],0,1,"p_half_width",line);
                if (!(mode.equals("rounded") || mode.equals("upper-bound") && pw==0))
                    throw new IOException("Expected rounded or upper-bound with zero p_half_width at line " + line);
                double rLow=Math.max(-1,r-rw), rHigh=Math.min(1,r+rw);
                double pLow=mode.equals("upper-bound") ? 0 : Math.max(0,p-pw);
                double pHigh=Math.min(1,p+pw);
                Range range=compatible(rLow,rHigh,pLow,pHigh,min,max);
                common.merge(cohort,range,Range::intersect);
                rows.merge(cohort,1,Integer::sum);
                out.printRecord(cohort,feature,r,p,mode,rLow,rHigh,pLow,pHigh,range.first(),range.last(),range.count(),
                                !range.empty() && range.low==min,!range.empty() && range.high==max);
            }
        }
        if (seen.isEmpty()) throw new IOException("Empty reported correlation table");
        try (var out=VariantScoreAnalysis.output(work,"cohorts.tsv","cohort","reported_rows","shared_n_min","shared_n_max","count")) {
            for (var e:common.entrySet()) {
                Range r=e.getValue();
                out.printRecord(e.getKey(),rows.get(e.getKey()),r.first(),r.last(),r.count());
            }
        }
        manifest.put("min_n",min);
        manifest.put("max_n",max);
        manifest.put("assumed_test","ordinary two-sided Pearson t, df=n-2; inclusive reporting bounds");
        if (common.values().stream().anyMatch(Range::empty))
            warnings.add("At least one cohort has no common integer sample size under the supplied assumptions and search bounds.");
    }
}

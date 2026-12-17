/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Retrospective audit of R019 human blood cohort probability and count summaries. */
final class LoFreqCli {
    private LoFreqCli() {}

    private static final String HELP = """
            lofreq tail --input probabilities.tsv[.gz] --out NEW
            lofreq panel --input counts.tsv[.gz] --out NEW
              Audit previously summarized, anonymous human blood evidence for R019.
              tail uses ordered probability groups, supplied test counts and the 2.1.5
              probability recurrence. Review pruning and both quality conventions.
              panel computes the ArCH control comparison and LoFreq summary columns.
              SKIP3 missing input. FAIL2 invalid or duplicate records.
              Check WARNINGS.md, analysis-status.json and docs/literature/lofreq.md.
              No raw data, caller execution, event discovery or clinical interpretation.
            """;
    private static final double ALPHA = .01;
    private static final double EPS = Math.ulp(1.0);
    private static final BigDecimal LN10 = new BigDecimal("2.302585092994045684017991454684364207601101488628772976");
    private static final String[] TAIL = {
            "evidence_id","observed","probabilities","multiplicities","local_tests","family_tests"};
    private static final String[] PANEL = {
            "sample_id","event_id","status","fraction","ref_fwd","ref_rev","alt_fwd","alt_rev","panel_ref","panel_alt",
            "fp_fwd","fp_rev"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            check(op.equals("tail") || op.equals("panel"),"Choose tail or panel");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("input","out"));
            return VariantScoreAnalysis.execute("lofreq",op,opts,out,err,(dir,manifest,w)->{
                Pin pin = input(opts,"input");
                manifest.put("input_sha256",pin.sha256());
                manifest.put("study","R019");
                manifest.put("numerical_profile","LoFreq 2.1.5 and ArCH 2.2.0");
                var summary = new LinkedHashMap<String,Integer>();
                summary.put("rows",0);
                if (op.equals("tail")) {
                    manifest.put("parallel_alpha",ALPHA);
                    tails(pin.path(),dir,summary,w);
                } else {
                    panels(pin.path(),dir,summary,w);
                }
                check(summary.get("rows")>0,"Supply at least one record");
                try (var table = output(dir,"summary.tsv","metric","count")) {
                    for (var e : summary.entrySet()) table.printRecord(e.getKey(),e.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See lofreq --help.");
            return 2;
        }
    }

    private static void check(boolean value,String message) {
        if (!value) throw new IllegalArgumentException(message);
    }
    private static void tally(Map<String,Integer> m,String key,boolean add) {
        m.merge(key,add ? 1 : 0,Math::addExact);
    }
    private static int flag(boolean yes) { return yes ? 1 : 0; }
    private static String id(CSVRecord row,String column) throws IOException {
        String value=field(row,column);
        check(value.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") && !value.equals("NA"),"Supply opaque "+column);
        return value;
    }
    private static double fraction(String value,String column) throws IOException {
        check(value.matches("[+]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?"),
                "Supply decimal fractions for "+column);
        double p=number(value,column);
        check(p>=0 && p<=1 && (p!=0 || new BigDecimal(value).signum()==0),"Invalid fraction for "+column);
        return p;
    }
    private static int count(CSVRecord row,String field) throws IOException {
        String s=field(row,field);
        check(s.matches("[0-9]+"),"Supply nonnegative integer "+field);
        return Integer.parseInt(s);
    }
    private static long tests(CSVRecord row,String column) throws IOException {
        long n=Long.parseLong(field(row,column));
        check(n>=0,"Supply a nonnegative number of "+column);
        return n;
    }

    private static double logSum(double a,double b) {
        return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
    }

    // dp[0..k-1] stores log point masses. dp[k] stores the log inclusive upper tail.
    // Continue after the upstream stopping point to give a separately labeled full tail.
    private record Tail(double logP,int prefix,double prefixLog,int edges) {}
    private static Tail evaluate(double[] p,int[] n,int k,long local) {
        check((k+1L)*Double.BYTES<Runtime.getRuntime().maxMemory(),"Count exceeds available heap for the probability table");
        double[] dp = new double[k+1];
        Arrays.fill(dp, -1e100);
        dp[0]=0;
        int steps=0, prefix=0, edges=0;
        double prefixLog=0;
        for (int group=0;group<p.length;group++) {
            double v=p[group];
            if (v<EPS || 1-v<EPS) edges+=n[group];
            double yes=Math.log(v<EPS ? EPS : v);
            double no=Math.log1p(1-v<EPS ? -v+EPS : -v);
            for (int h=0;h<n[group];h++) {
                steps++;
                if (steps==k) dp[k]=dp[k-1]+yes;
                else if (steps>k) dp[k]=logSum(dp[k],dp[k-1]+yes);
                for (int j=Math.min(steps,k-1); j>0; j--)
                    dp[j]=logSum(dp[j]+no,dp[j-1]+yes);
                dp[0]+=no;
                if (prefix==0 && steps>k && Math.exp(dp[k])*local>ALPHA) {
                    prefix=steps;
                    prefixLog=dp[k];
                }
            }
        }
        return new Tail(dp[k],prefix==0 ? steps : prefix,prefix==0 ? dp[k] : prefixLog,edges);
    }

    private static Object probability(double logP) {
        double p=Math.exp(logP);
        return p==0 ? "NA" : Double.toString(p);
    }
    private static int quality(double logP) {
        // Extended precision matters just below powers of ten in the C truncation.
        return new BigDecimal(-logP).scaleByPowerOfTen(1).divideToIntegralValue(LN10).intValueExact();
    }
    private static void tails(Path input,Path dir,Map<String,Integer> summary,List<String> w) throws IOException {
        Set<String> seen = new HashSet<>();
        try (var rows = open(input,TAIL);
             var table = output(dir,"tails.tsv","evidence_id","trials","observed","source_trials","source_p",
                     "full_log_p","full_p","below_local","quality","parallel_minimum","meets_minimum","edge_trials")) {
            check(rows.getHeaderNames().size()==TAIL.length,"Use only the six numerical review columns");
            for (var row : rows) {
                String key=id(row,"evidence_id");
                check(seen.add(key),"Duplicate evidence_id "+key);
                int k=count(row,"observed");
                String[] values=field(row,"probabilities").split(",",-1);
                String[] multiplicities=field(row,"multiplicities").split(",",-1);
                check(values.length==multiplicities.length,"Mismatched probability groups for "+key);
                double[] p=new double[values.length];
                int[] n=new int[p.length];
                int total=0;
                for (int i=0;i<p.length;i++) {
                    p[i]=fraction(values[i],"probabilities");
                    n[i]=positive(multiplicities[i],"multiplicities");
                    total=Math.addExact(total,n[i]);
                }
                check(k<=total,"Observed count exceeds trial count for "+key);
                long local=tests(row,"local_tests"), family=tests(row,"family_tests");
                check(family>=local,"family_tests cannot be smaller than local_tests");
                if (k==0) {
                    table.printRecord(key,total,0,0,"NA","NA","NA","NA","NA","NA","NA",0);
                    tally(summary,"rows",true);
                    tally(summary,"untested",true);
                    continue;
                }
                check(local>0,"A tested summary requires positive test counts");
                Tail t=evaluate(p,n,k,local);
                boolean below=Math.exp(t.logP)*local<ALPHA;
                int minimum=(int)Math.rint(-10*Math.log10(ALPHA/family));
                boolean saturated=t.logP < -16382*Math.log(2);
                int q=quality(saturated ? -16382*Math.log(2) : t.logP);
                table.printRecord(key,total,k,t.prefix,probability(t.prefixLog),t.logP,probability(t.logP),
                        flag(below),q,minimum,flag(q>=minimum),t.edges);
                tally(summary,"rows",true);
                tally(summary,"pruned",t.prefix<total);
                tally(summary,"edge_groups",t.edges>0);
                tally(summary,"underflow",Math.exp(t.logP)==0);
                tally(summary,"saturated",saturated);
                tally(summary,"quality_boundary",Math.abs(-10*t.logP/Math.log(10)-Math.rint(-10*t.logP/Math.log(10)))<1e-10);
            }
        }
        if (summary.containsKey("untested"))
            w.add("Zero observations have no source test. Keep their scores and comparisons missing.");
        if (summary.getOrDefault("pruned",0)>0)
            w.add("An early stop gives a lower bound in source_p. Use full_p for the completed sum.");
        if (summary.getOrDefault("edge_groups",0)>0)
            w.add("Near-zero or near-one probabilities use the source epsilon rule. Inspect edge_trials.");
        if (summary.getOrDefault("underflow",0)>0)
            w.add("A tail underflowed binary64. Read full_log_p instead of an NA probability.");
        if (summary.getOrDefault("saturated",0)>0)
            w.add("Very small tails reach the extended-precision floor used for the reported quality.");
        if (summary.getOrDefault("quality_boundary",0)>0)
            w.add("An integer quality boundary is sensitive to rounding. Different math libraries can differ by one.");
    }

    // Two-sided Fisher probability using R's relative tie tolerance. Weight 1
    // at the observed table, then traverse the hypergeometric support outward.
    private static double fisher(long a,long b,long c,long d) {
        double total=0, selected=0;
        final double tie=Math.log1p(1e-7);
        for (int side=0;side<2;side++) {
            double weight=0;
            long limit=side==0 ? Math.min(a,d) : Math.min(b,c);
            for (long j=0;j<limit;j++) {
                double ratio=side==0
                        ? ((double)(a-j)*(d-j))/((double)(b+j+1)*(c+j+1))
                        : ((double)(b-j)*(c-j))/((double)(a+j+1)*(d+j+1));
                weight+=Math.log(ratio);
                total=logSum(total,weight);
                if (weight<=tie) selected=logSum(selected,weight);
            }
        }
        return Math.min(1,Math.exp(selected-total));
    }

    private record Comparison(double p,String rule) {}
    private static Comparison compare(long a,long b,long c,long d) {
        if (a+b==0 || c+d==0) return new Comparison(0,"zero-depth");
        if (b==0) return new Comparison(0,"zero-control-support");
        if (a==0 && c==0) return new Comparison(1,"all-support");
        if ((double)b/(a+b)>=(double)d/(c+d)) return new Comparison(1,"control-not-lower");
        return new Comparison(fisher(a,b,c,d),"fisher-two-sided");
    }

    private static void panels(Path input,Path dir,Map<String,Integer> summary,List<String> w) throws IOException {
        Set<String> seen=new HashSet<>();
        try (var rows=open(input,PANEL);
             var table=output(dir,"panel.tsv","sample_id","event_id","status_Lofreq","gt_AF_Lofreq",
                     "gt_AD_ref_Lofreq","gt_AD_alt_Lofreq","AltFwd_Lofreq","AltRev_Lofreq",
                     "panel_rule","panel_p_double","pon_pvalue_Lofreq","within_panel_limit")) {
            check(rows.getHeaderNames().size()==PANEL.length,"Use only the specified panel summary fields");
            for (var row : rows) {
                String sample=id(row,"sample_id"), event=id(row,"event_id");
                check(seen.add(sample+"\t"+event),"Duplicate sample and event");
                String status=field(row,"status");
                check(status.equals("PASS") || status.equals("FILTERED"),"Use PASS or FILTERED for a reported summary");
                double af=fraction(field(row,"fraction"),"fraction");
                int ref=Math.addExact(count(row,"ref_fwd"),count(row,"ref_rev"));
                int alt=Math.addExact(count(row,"alt_fwd"),count(row,"alt_rev"));
                int forward=count(row,"fp_fwd"),reverse=count(row,"fp_rev");
                var value=compare(count(row,"panel_ref"),count(row,"panel_alt"),ref,alt);
                double single=(float)value.p;
                table.printRecord(sample,event,status,af,ref,alt,forward,reverse,value.rule,value.p,single,
                        flag(single<=2.114164905e-6));
                tally(summary,"rows",true);
                tally(summary,value.rule,true);
                tally(summary,"different_direction_totals",(long)forward+reverse!=alt);
                tally(summary,"precision_changes",(value.p<=2.114164905e-6)!=(single<=2.114164905e-6));
                tally(summary,"rounded_zero",value.rule.equals("fisher-two-sided") && single==0);
            }
        }
        if (summary.containsKey("zero-depth") || summary.containsKey("zero-control-support"))
            w.add("ArCH assigns zero by convention to missing depth or zero control support. Review these rows separately.");
        if (summary.getOrDefault("different_direction_totals",0)>0)
            w.add("Independent directional counts differ from the four-count totals. Check the supplied summaries.");
        if (summary.getOrDefault("precision_changes",0)>0)
            w.add("The binary32 conversion changes a panel threshold comparison. Review both P columns.");
        if (summary.getOrDefault("rounded_zero",0)>0)
            w.add("A Fisher probability rounded to zero. Inspect the double-precision column.");
    }
}

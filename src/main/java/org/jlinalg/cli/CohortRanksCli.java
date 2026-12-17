/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Independent two-group comparisons, with exact conditional label probabilities for small samples. */
final class CohortRanksCli {
    private CohortRanksCli() {}
    private static final int EXACT_LIMIT = 60;
    private static final String NA = "NA";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                cohort-ranks compare --input table.tsv --first A --second B --out NEW
                  [--method auto|exact|asymptotic] [--alternative two-sided|greater|less]
                  [--missing omit|error] [--continuity true|false] [--tie-correction true|false]
                Unpaired observations only. One row per unique id. TSV columns id, group, then numeric variables.
                Default: omit NA, . or empty cells per variable. Exact conditional rank sums through 60
                observations including ties, otherwise use tie and continuity corrections. Raw P values.
                SKIP3 restore missing input. FAIL2 check options and data. See docs/literature/cohort-ranks.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("compare")) throw new IOException("Choose compare");
            var opts = options(Arrays.copyOfRange(args,1,args.length), Set.of("input","out","first","second",
                    "method","alternative","missing","continuity","tie-correction"));
            return execute("cohort-ranks","compare",opts,out,err,(dir,m,w) -> analyze(opts,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cohort-ranks --help.");
            return 2;
        }
    }

    private record Point(BigDecimal value, boolean first) {}
    private record Policy(String method, String alternative, boolean continuity, boolean ties) {}
    private record Tail(double p, double logP, String z, String permutations) {}

    private static boolean label(String s) {
        return !s.isBlank() && s.strip().equals(s) && s.chars().noneMatch(Character::isISOControl);
    }

    private static void analyze(Map<String,String> opt, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        String first = required(opt,"first"), second = required(opt,"second");
        if (!label(first) || !label(second) || first.equals(second))
            throw new IOException("Supply two different nonblank group labels");
        var policy = new Policy(opt.getOrDefault("method","auto"),opt.getOrDefault("alternative","two-sided"),
                bool(opt,"continuity",true),bool(opt,"tie-correction",true));
        String missing = opt.getOrDefault("missing","omit");
        if (!Set.of("omit","error").contains(missing) || !Set.of("auto","exact","asymptotic").contains(policy.method)
                || !Set.of("two-sided","greater","less").contains(policy.alternative))
            throw new IOException("Check --missing, --method and --alternative");
        var pin = AnalysisFileSupport.input(opt,"input");
        var ids = new HashSet<String>();
        int n = 0;
        long omitted = 0;
        try (var r = textReader(pin.path())) {
            String[] h = r.readLine().split("\t",-1);
            if (h.length < 3 || !h[0].equals("id") || !h[1].equals("group") ||
                    Arrays.stream(h).anyMatch(x -> !label(x)) || new HashSet<>(List.of(h)).size() != h.length)
                throw new IOException("Start with id and group, then unique nonblank numeric variable names");
            var variables = new ArrayList<List<Point>>();
            for (int j=2; j<h.length; j++) variables.add(new ArrayList<>());
            String line;
            while ((line=r.readLine()) != null) {
                int row = ids.size()+2;
                String[] f = line.split("\t",-1);
                if (f.length != h.length || !label(f[0]) || !ids.add(f[0]))
                    throw new IOException("Check columns and unique id on row " + row);
                boolean inFirst = first.equals(f[1]);
                if (inFirst) n++;
                else if (!second.equals(f[1])) throw new IOException("Unexpected group on row " + row);
                for (int j=2; j<h.length; j++) {
                    String s = f[j];
                    if (s.isEmpty() || s.equals(NA) || s.equals(".")) {
                        if (missing.equals("error")) throw new IOException("Missing measurement on row " + row + ", column " + (j+1));
                        omitted++;
                        continue;
                    }
                    try {
                        if (s.length() > 128) throw new NumberFormatException();
                        var value = new BigDecimal(s);
                        if (value.scale() < -1000 || value.scale() > 1000) throw new NumberFormatException();
                        variables.get(j-2).add(new Point(value,inFirst));
                    } catch (NumberFormatException ex) {
                        throw new IOException("Check decimal value on row " + row + ", column " + (j+1));
                    }
                }
            }
            if (n == 0 || n == ids.size()) throw new IOException("Supply independent observations from both groups");
            if (omitted > 0) w.add("Omitted " + omitted + " missing cells in total. Review group denominators in summaries.tsv.");
            if (variables.size() > 1) w.add("P values are unadjusted. Account for multiple comparisons before interpreting results.");
            m.put("input_sha256",pin.sha256());
            m.put("subjects",ids.size());
            m.put("variables",variables.size());
            m.put("missing_cells",omitted);
            m.put("exact_limit",EXACT_LIMIT);
            m.put("missing_policy",missing);
            m.put("method_requested",policy.method);
            try (var summary = output(dir,"summaries.tsv","variable","group","observed","missing","min","q1","median","q3","max");
                 var tests = output(dir,"tests.tsv","variable","first","second","n_first","n_second","rank_sum_first",
                         "u_first","u_second","superiority","tie_blocks","tied_observations","method","alternative",
                         "tie_correction","continuity","assignments","z","p","neg_log10_p","status")) {
                for (int j=2; j<h.length; j++)
                    compare(h[j],variables.get(j-2),first,second,n,ids.size()-n,policy,summary,tests,w);
            }
        }
        pin.check();
    }

    private static String quantile(List<BigDecimal> sorted, int quarter) {
        if (sorted.isEmpty()) return NA;
        long offset = quarter*(sorted.size()-1L);
        int left = (int)(offset/4);
        BigDecimal value = sorted.get(left);
        if (offset%4 != 0) {
            var weight = BigDecimal.valueOf(offset%4).multiply(new BigDecimal("0.25"));
            value = value.add(sorted.get(left+1).subtract(value).multiply(weight));
        }
        return value.stripTrailingZeros().toPlainString();
    }

    private static int summarize(TableWriter table, String key, String label, int groupSize, List<BigDecimal> x)
            throws IOException {
        table.printRecord(key,label,x.size(),groupSize-x.size(),quantile(x,0),quantile(x,1),
                quantile(x,2),quantile(x,3),quantile(x,4));
        return x.size();
    }

    private static void compare(String key, List<Point> values, String first, String second, int n, int m, Policy policy,
                                TableWriter summary, TableWriter tests, List<String> warnings) throws IOException {
        values.sort(Comparator.comparing(Point::value));
        var a = new ArrayList<BigDecimal>();
        var b = new ArrayList<BigDecimal>();
        for (var x : values) (x.first ? a : b).add(x.value);
        n = summarize(summary,key,first,n,a);
        m = summarize(summary,key,second,m,b);
        int size = values.size();
        long[] ranks = new long[size];
        int blocks = 0, tied = 0;
        long rankSum2 = 0;
        double tieTerm = 0;
        for (int i=0; i<size;) {
            int end = i+1;
            while (end<size && values.get(i).value.compareTo(values.get(end).value)==0) end++;
            int count = end-i;
            if (count > 1) {
                blocks++;
                tied += count;
                tieTerm += count*((double)count*count-1);
            }
            for (int j=i; j<end; j++) {
                ranks[j] = (long)i+1+end;
                if (values.get(j).first) rankSum2 += ranks[j];
            }
            i = end;
        }
        boolean empty = n==0 || m==0;
        boolean constant = blocks==1 && tied==size;
        long product = (long)n*m;
        double u = (rankSum2 - (long)n*(n+1L))/2.0;
        String method = policy.method.equals("auto") ? (size<=EXACT_LIMIT ? "exact" : "asymptotic") : policy.method;
        Tail result = null;
        String status = "ok";
        if (empty || constant) {
            method = NA;
            status = empty ? "empty_group" : "all_tied";
            warnings.add(key + " has " + (empty ? "an empty group after omissions" : "no variation") + ". No P value is reported.");
        } else if (method.equals("exact")) {
            if (size>EXACT_LIMIT) throw new IOException(key + " exceeds 60 observations. Use --method auto or asymptotic.");
            result = exact(ranks,n,(int)rankSum2,policy.alternative);
        } else {
            if (n<8 || m<8) warnings.add(key + " has a small group. The normal approximation may be unreliable.");
            if (tied>0 && !policy.ties) warnings.add(key + " has ties with variance correction disabled. Review --tie-correction.");
            result = normal(u,product,size,tieTerm,policy);
            if (result.p == 0) {
                status = "underflow";
                warnings.add(key + " has a P value below double precision. Use neg_log10_p.");
            }
        }
        boolean normal = method.equals("asymptotic");
        tests.printRecord(key,first,second,n,m,empty ? NA : rankSum2/2.0,empty ? NA : u,empty ? NA : product-u,
                empty ? NA : u/product,blocks,tied,method,policy.alternative,normal ? policy.ties : NA,
                normal ? policy.continuity : NA,result==null ? NA : result.permutations,result==null ? NA : result.z,
                result==null ? NA : result.p,result==null ? NA : Math.max(0,-result.logP/Math.log(10)),status);
    }

    // Doubled midranks are integral. At most C(60,30) distinguishable label assignments fit in a long.
    private static Tail exact(long[] ranks, int n, int observed, String alternative) {
        int total = ranks.length;
        boolean complement = n > total-n;
        int k = Math.min(n,total-n);
        int max = 2*total*k;
        long[][] ways = new long[k+1][max+1];
        ways[0][0] = 1;
        int seen = 0;
        for (long rank : ranks) {
            int r = (int)rank;
            for (int j=Math.min(++seen,k); j>=1; j--)
                for (int sum=r; sum<=2*total*j; sum++)
                    ways[j][sum] += ways[j-1][sum-r];
        }
        long lower = 0, upper = 0, all = 0;
        for (int i=0; i<=max; i++) {
            int sum = complement ? total*(total+1)-i : i;
            if (sum<=observed) lower += ways[k][i];
            if (sum>=observed) upper += ways[k][i];
            all += ways[k][i];
        }
        long tail = switch (alternative) {
            case "less" -> lower;
            case "greater" -> upper;
            default -> Math.min(all,2*Math.min(lower,upper));
        };
        double p = (double)tail/all;
        return new Tail(p,Math.log(p),NA,Long.toString(all));
    }

    private static Tail normal(double u, long product, int size, double tieTerm, Policy policy) {
        double correction = policy.ties ? tieTerm/((double)size*(size-1)) : 0;
        double sd = Math.sqrt(product/12.0*(size+1.0-correction));
        double delta = u-product/2.0;
        double half = policy.continuity ? 0.5 : 0;
        boolean two = policy.alternative.equals("two-sided");
        boolean less = policy.alternative.equals("less");
        double z = (two ? Math.copySign(Math.max(0,Math.abs(delta)-half),delta) : delta+(less ? half : -half))/sd;
        double logP = Normal.cumulative(two ? Math.abs(z) : z,0,1,less,true);
        if (two) logP = Math.min(0,logP+Math.log(2));
        if (!Double.isFinite(logP)) throw new ArithmeticException("Check rank variance and normal probability");
        return new Tail(Math.exp(logP),logP,Double.toString(z),NA);
    }
}

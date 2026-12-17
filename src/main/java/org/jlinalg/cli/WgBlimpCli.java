/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numerical summaries of human methylation reports. See docs/literature/wg-blimp.md. */
final class WgBlimpCli {
    private WgBlimpCli() {}
    private static final String HELP = """
            wg-blimp metrics --input counts.tsv --out NEW [--axes axes.tsv]
              Sample means from anonymous counts with sample, axis, methylated, other.
            wg-blimp combine --input regions.tsv --order axes.tsv --out NEW
              [--coverage coverage.tsv [--roster samples.tsv]] [--tools bsseq,camel,metilene]
              [--bsseq-min-sites 5] [--bsseq-min-diff 0.20] [--min-sites 5] [--max-sites N]
              [--min-diff 0.20] [--max-diff 1] [--min-length 0] [--max-length N]
              [--min-cov 5] [--min-q 0] [--max-q 0.05]
              Combine existing numerical reports in supplied axis order, review coverage and
              compare inclusive browser settings with the separate R031 Methods criteria.
            wg-blimp groups --input samples.tsv --out NEW
              R031 Table S2 group summaries, with cohort, group, sample, value and include.
            Supply anonymous human summary tables. No raw assay processing or region discovery.
            See docs/literature/wg-blimp.md for schemas, missing evidence and version limits.
            SKIP3 missing input. FAIL2 invalid input. Read WARNINGS.md before using results.
            """;
    private static final String NA = "NA";
    private static final List<String> CALLERS = List.of("bsseq","camel","metilene");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = switch (op) {
                case "metrics" -> Set.of("input","axes","out");
                case "groups" -> Set.of("input","out");
                case "combine" -> Set.of("input","out","order","coverage","roster","tools",
                        "bsseq-min-sites","bsseq-min-diff","min-sites","max-sites","min-diff","max-diff",
                        "min-length","max-length","min-cov","min-q","max-q");
                default -> throw new IllegalArgumentException("Choose metrics, combine or groups");
            };
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("wg-blimp",op,o,out,err,(dir,m,w) -> {
                var files = new LinkedHashMap<String,Pin>();
                for (String key : List.of("input","axes","order","coverage","roster")) {
                    if (key.equals("input") || (op.equals("combine") && key.equals("order")) || o.containsKey(key)) {
                        var file = input(o,key);
                        files.put(key,file);
                        m.put(key + "_sha256",file.sha256());
                    }
                }
                m.put("study","R031");
                m.put("release","0.10.0");
                m.put("revision","b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f");
                switch (op) {
                    case "metrics" -> metrics(files.get("input").path(),files.get("axes"),dir,w);
                    case "groups" -> groups(files.get("input").path(),dir,w);
                    case "combine" -> combine(files,o,dir,w,m);
                    default -> throw new AssertionError(op);
                }
                for (var file : files.values()) file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See wg-blimp --help.");
            return 2;
        }
    }

    private static void check(boolean condition,String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }

    private static String id(CSVRecord r,String col) throws IOException {
        String value = field(r,col);
        check(!NA.equals(value) && value.matches("[A-Za-z0-9][A-Za-z0-9_.-]*"),
                "Invalid " + col + " at row " + r.getRecordNumber());
        return value;
    }

    private static double limited(String value,String col,double low,double high) throws IOException {
        double x = number(value,col);
        check(x >= low && x <= high,"Out of range " + col);
        return x;
    }

    private static double optional(CSVRecord r,String col,double max) throws IOException {
        return !r.isMapped(col) || NA.equals(field(r,col)) ? Double.NaN : limited(field(r,col),col,0,max);
    }

    private static String display(double x) {
        return Double.isNaN(x) ? NA : Double.toString(x);
    }

    private static int count(CSVRecord r,String col) throws IOException {
        try {
            int n = Integer.parseInt(field(r,col));
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {
            // Add the column and input row below.
        }
        throw new IOException("Supply a nonnegative integer " + col + " at row " + r.getRecordNumber());
    }

    private static int flag(CSVRecord r,String col) throws IOException {
        String s = field(r,col);
        check(s.equals("0") || s.equals("1"),"Use 0 or 1 for " + col);
        return Integer.parseInt(s);
    }

    private static String cohort(CSVRecord r,String col) throws IOException {
        String s = field(r,col);
        check("CTR".equals(s) || "CZ".equals(s),"Expected CTR or CZ in " + col);
        return s;
    }

    private static Map<String,Integer> axes(Pin pin) throws IOException {
        var index = new LinkedHashMap<String,Integer>();
        if (pin != null) {
            try (var t = open(pin.path(),"axis")) {
                for (var r : t) {
                    String axis = id(r,"axis");
                    check(!axis.equals("ALL") && index.put(axis,index.size()) == null,
                            "Duplicate or reserved axis " + axis);
                }
            }
            check(!index.isEmpty(),"Supply axis labels");
        }
        return index;
    }

    private static void metrics(Path input,Pin requested,Path dir,List<String> warnings) throws IOException {
        var axes = axes(requested);
        var total = new LinkedHashMap<String,DoubleSummaryStatistics>();
        var parts = new HashMap<String,Map<String,DoubleSummaryStatistics>>();
        int zero = 0, absent = 0;
        try (var t = open(input,"sample","axis","methylated","other")) {
            for (var r : t) {
                String sample = id(r,"sample"), axis = id(r,"axis");
                check(!axis.equals("ALL"),"ALL is reserved for the sample total");
                double n = count(r,"methylated"), sum = n + count(r,"other");
                check(sum <= Integer.MAX_VALUE,"Total count exceeds R integer range at row " + r.getRecordNumber());
                if (sum == 0) zero++;
                double fraction = n / sum;
                total.computeIfAbsent(sample,k -> new DoubleSummaryStatistics()).accept(fraction);
                if (axes.containsKey(axis)) parts.computeIfAbsent(sample,k -> new HashMap<>())
                        .computeIfAbsent(axis,k -> new DoubleSummaryStatistics()).accept(fraction);
            }
        }
        check(!total.isEmpty(),"Supply sample counts");
        try (var f = output(dir,"metrics.tsv","sample","axis","mean")) {
            for (var e : total.entrySet()) {
                String sample = e.getKey();
                f.printRecord(sample,"ALL",e.getValue().getAverage());
                for (var axis : axes.keySet()) {
                    var stats = parts.getOrDefault(sample,Map.of()).get(axis);
                    if (stats == null) absent++;
                    f.printRecord(sample,axis,stats == null ? Double.NaN : stats.getAverage());
                }
            }
        }
        if (zero > 0) warnings.add("Zero totals affect " + zero + (zero == 1 ? " row." : " rows.")
                + " The affected means are NaN. Check the supplied counts.");
        if (absent > 0) warnings.add("Empty subsets affect " + absent + (absent == 1 ? " mean." : " means.")
                + " Check the requested axes. Empty means are NaN.");
    }

    private record Group(String cohort,String group) {}
    private static final class GroupData {
        final Set<String> samples = new HashSet<>();
        final DoubleSummaryStatistics all = new DoubleSummaryStatistics(), kept = new DoubleSummaryStatistics();
    }

    private static double retained(GroupData d) {
        return d == null || d.kept.getCount() == 0 ? Double.NaN : d.kept.getAverage();
    }

    private static void groups(Path file,Path dir,List<String> warnings) throws IOException {
        var data = new LinkedHashMap<Group,GroupData>();
        var groups = new LinkedHashSet<String>();
        try (var t = open(file,"cohort","group","sample","value","include")) {
            for (var r : t) {
                String group = id(r,"group");
                groups.add(group);
                var d = data.computeIfAbsent(new Group(cohort(r,"cohort"),group),k -> new GroupData());
                check(d.samples.add(id(r,"sample")),"Duplicate sample in cohort and group at row " + r.getRecordNumber());
                double x = limited(field(r,"value"),"value",0,1);
                d.all.accept(x);
                if (flag(r,"include") == 1) d.kept.accept(x);
            }
        }
        check(!data.isEmpty(),"Supply group summaries");
        try (var f = output(dir,"groups.tsv","cohort","group","rows","retained","mean","range",
                "retained_mean","retained_range");
             var g = output(dir,"differences.tsv","group","ctr_minus_cz")) {
            for (var e : data.entrySet()) {
                var d = e.getValue();
                f.printRecord(e.getKey().cohort,e.getKey().group,d.all.getCount(),d.kept.getCount(),
                        d.all.getAverage(),d.all.getMax()-d.all.getMin(),display(retained(d)),
                        d.kept.getCount() == 0 ? NA : d.kept.getMax()-d.kept.getMin());
            }
            for (String group : groups) {
                double diff = retained(data.get(new Group("CTR",group))) - retained(data.get(new Group("CZ",group)));
                if (Double.isNaN(diff)) warnings.add("Missing retained cohort for " + group + ". Review inclusion flags.");
                g.printRecord(group,display(diff));
            }
        }
        warnings.add("These are descriptive contrasts of global summaries. Do not infer per-region ranges or pairing.");
    }

    private record Span(String axis,int start,int end) {
        static Span read(CSVRecord r) throws IOException {
            String axis = id(r,"axis");
            int a = positive(field(r,"start"),"start"), b = positive(field(r,"end"),"end");
            check(!axis.equals("ALL") && a <= b,"Check axis or reversed boundaries at row " + r.getRecordNumber());
            return new Span(axis,a,b);
        }
        int length() { return end-start; }
    }

    private record Subject(String contrast,String sample) {
        static Subject read(CSVRecord r) throws IOException {
            return new Subject(id(r,"contrast"),id(r,"sample"));
        }
    }

    /** The first observation for a key wins, even if it is missing. */
    private static final class Coverage {
        final Map<String,List<Subject>> rosters = new HashMap<>();
        final Map<Subject,Map<Span,Double>> samples = new LinkedHashMap<>();
        int duplicates;
        Coverage(Pin pin,Pin roster) throws IOException {
            if (roster != null) {
                try (var t = open(roster.path(),"contrast","sample")) {
                    for (var r : t)
                        check(samples.putIfAbsent(Subject.read(r),new HashMap<>()) == null,"Duplicate roster row");
                }
                check(!samples.isEmpty(),"Supply roster rows");
            }
            try (var t = open(pin.path(),"contrast","sample","axis","start","end","coverage")) {
                int n = 0;
                for (var r : t) {
                    n++;
                    Subject subject = Subject.read(r);
                    check(roster == null || samples.containsKey(subject),"Coverage sample absent from roster");
                    double x = optional(r,"coverage",Double.MAX_VALUE);
                    var map = samples.computeIfAbsent(subject,k -> new HashMap<>());
                    if (map.putIfAbsent(Span.read(r),x) != null) duplicates++;
                }
                check(n > 0,"Supply coverage rows");
            }
            for (Subject s : samples.keySet()) rosters.computeIfAbsent(s.contrast,k -> new ArrayList<>()).add(s);
        }
        double mean(String contrast,Span span) {
            var subjects = rosters.get(contrast);
            if (subjects == null) return Double.NaN;
            var values = new DoubleSummaryStatistics();
            for (Subject s : subjects) values.accept(samples.get(s).getOrDefault(span,Double.NaN));
            double value = values.getAverage();
            check(!Double.isInfinite(value),"Coverage mean overflow");
            return value;
        }
    }

    private static final class Filter {
        final int bsSites, minSites, maxSites, minLength, maxLength;
        final double bsDiff, minDiff, maxDiff, minCov, minQ, maxQ;
        final Set<String> tools = new LinkedHashSet<>();
        Filter(Map<String,String> o) {
            bsSites = FollowupSupport.integer(o,"bsseq-min-sites",5,1,Integer.MAX_VALUE);
            minSites = FollowupSupport.integer(o,"min-sites",5,1,Integer.MAX_VALUE);
            maxSites = FollowupSupport.integer(o,"max-sites",Integer.MAX_VALUE,minSites,Integer.MAX_VALUE);
            minLength = FollowupSupport.integer(o,"min-length",0,0,Integer.MAX_VALUE);
            maxLength = FollowupSupport.integer(o,"max-length",Integer.MAX_VALUE,minLength,Integer.MAX_VALUE);
            bsDiff = option(o,"bsseq-min-diff",.2,0);
            minDiff = option(o,"min-diff",.2,0);
            maxDiff = option(o,"max-diff",1,minDiff);
            minQ = option(o,"min-q",0,0);
            maxQ = option(o,"max-q",.05,minQ);
            minCov = FollowupSupport.number(o,"min-cov",5);
            check(minCov >= 0,"Use nonnegative min-cov");
            for (String key : o.getOrDefault("tools",String.join(",",CALLERS)).split(",",-1))
                check(CALLERS.contains(key) && tools.add(key),"Check --tools for unknown or duplicate callers");
        }
        private static double option(Map<String,String> o,String name,double fallback,double low) {
            double x = FollowupSupport.number(o,name,fallback);
            check(x >= low && x <= 1,"Check bounds for --" + name);
            return x;
        }
        boolean selected(Span s,int n,double diff,double cov,double q,String tool) {
            return n >= minSites && n <= maxSites && Math.abs(diff) >= minDiff && Math.abs(diff) <= maxDiff
                    && s.length() >= minLength && s.length() <= maxLength && cov >= minCov
                    && (Double.isNaN(q) || (q >= minQ && q <= maxQ)) && tools.contains(tool);
        }
    }

    private record Review(String status,String reasons) {}
    private static Review review(CSVRecord r,int n,double d,String tool,double q) throws IOException {
        var failed = new ArrayList<String>();
        var missing = new ArrayList<String>();
        if (n < 5) failed.add("num_cpgs");
        if (Math.abs(d) < .20) failed.add("effect");
        double minimum = optional(r,"min_site_cov",Double.MAX_VALUE);
        if (Double.isNaN(minimum)) missing.add("min_site_cov");
        else if (minimum < 5) failed.add("min_site_cov");
        for (String side : List.of("a","b")) {
            String c = "cohort_" + side, range = "range_" + side;
            double x = optional(r,range,1);
            boolean absent = !r.isMapped(c) || field(r,c).equals(NA);
            String group = absent ? NA : cohort(r,c);
            if (absent) missing.add(c);
            if (Double.isNaN(x)) missing.add(range);
            else if (!absent && x > ("CTR".equals(group) ? .30 : .15)) failed.add(range);
        }
        if (tool.equals("bsseq")) return new Review("out-of-scope","caller");
        if (tool.equals("metilene")) {
            if (Double.isNaN(q)) missing.add("qValue");
            else if (q >= .05) failed.add("qValue");
        } else {
            if (!r.isMapped("t_verified") || field(r,"t_verified").equals(NA)) missing.add("t_verified");
            else if (flag(r,"t_verified") == 0) failed.add("t_verified");
        }
        var notes = new StringJoiner("|");
        if (!failed.isEmpty()) notes.add("failed=" + String.join(",",failed));
        if (!missing.isEmpty()) notes.add("missing=" + String.join(",",missing));
        return new Review(!failed.isEmpty() ? "fail" : !missing.isEmpty() ? "unresolved" : "pass",
                notes.length() == 0 ? "-" : notes.toString());
    }

    private record Region(long row,Span span,int sites,double diff,double q,String tool,double coverage,
                          boolean selected,Review review) {}

    private static void combine(Map<String,Pin> files,Map<String,String> options,Path dir,
                                List<String> warnings,Map<String,Object> manifest) throws IOException {
        var order = axes(files.get("order"));
        var filter = new Filter(options);
        check(!files.containsKey("roster") || files.containsKey("coverage"),"--roster requires --coverage");
        var coverage = files.containsKey("coverage") ? new Coverage(files.get("coverage"),files.get("roster")) : null;
        if (coverage != null && !files.containsKey("roster"))
            warnings.add("Roster inferred from coverage rows. Supply --roster to detect absent samples.");
        if (coverage != null && coverage.duplicates > 0)
            warnings.add("Repeated coverage keys. Only the first exact match was used. Check duplicates.");
        var groups = new LinkedHashMap<String,List<Region>>();
        int removed = 0, unknown = 0, unavailable = 0, unresolved = 0, differences = 0;
        try (var t = open(files.get("input").path(),"contrast","axis","start","end","num_cpgs",
                "diff","qValue","tool","mean_cov")) {
            for (var r : t) {
                String contrast = id(r,"contrast"), tool = field(r,"tool");
                check(CALLERS.contains(tool),"Unknown caller at row " + r.getRecordNumber());
                Span span = Span.read(r);
                int n = positive(field(r,"num_cpgs"),"num_cpgs");
                double d = limited(field(r,"diff"),"diff",-1,1);
                double q = optional(r,"qValue",1);
                check(Double.isNaN(q) || tool.equals("metilene"),"Supply qValue NA for bsseq and camel");
                double cov = optional(r,"mean_cov",Double.MAX_VALUE);
                if (coverage != null) {
                    check(Double.isNaN(cov),"Use mean_cov NA when computing from --coverage");
                    cov = coverage.mean(contrast,span);
                }
                var regions = groups.computeIfAbsent(contrast,k -> new ArrayList<>());
                if (tool.equals("bsseq") && (n < filter.bsSites || Math.abs(d) < filter.bsDiff)) {
                    removed++;
                    continue;
                }
                if (Double.isNaN(cov)) unavailable++;
                if (!order.containsKey(span.axis)) unknown++;
                var result = review(r,n,d,tool,q);
                boolean selected = filter.selected(span,n,d,cov,q,tool);
                if (result.status.equals("unresolved")) unresolved++;
                if (selected && result.status.equals("fail") || !selected && result.status.equals("pass")) differences++;
                regions.add(new Region(r.getRecordNumber(),span,n,d,q,tool,cov,selected,result));
            }
        }
        check(!groups.isEmpty(),"Supply numerical region reports");
        if (coverage != null) check(groups.keySet().containsAll(coverage.rosters.keySet()),
                "Coverage or roster contains an unknown contrast");
        manifest.put("bsseq_prefilter_removed",removed);
        manifest.put("missing_mean_coverage",unavailable);
        manifest.put("unresolved_methods",unresolved);
        manifest.put("selection_disagreements",differences);
        if (unknown > 0) warnings.add("Unlisted axes sort together last. Check --order.");
        if (unavailable > 0) warnings.add("Missing mean coverage excludes rows from browser selection. Check exact keys and roster.");
        warnings.add("R031 Methods specify metilene q < 0.05. Results describe p at most 0.05. "
                + "The browser uses inclusive q bounds and allows missing q. Check the evidence before interpretation.");
        if (unresolved > 0) warnings.add("Incomplete Methods evidence. Mean coverage cannot establish a per-site minimum. "
                + "Review missing values in reasons. Do not assume selected rows pass the study criteria.");
        if (differences > 0) warnings.add("Browser selection and Methods decisions differ. Review thresholds and group ranges.");
        writeReports(dir,groups,order);
    }

    private static void writeReports(Path dir,Map<String,List<Region>> groups,Map<String,Integer> order)
            throws IOException {
        var byPosition = Comparator.comparingInt((Region a) -> order.getOrDefault(a.span.axis,Integer.MAX_VALUE))
                .thenComparingInt(a -> a.span.start).thenComparingInt(a -> a.span.end)
                .thenComparingInt(a -> CALLERS.indexOf(a.tool));
        try (var f = output(dir,"combined.tsv","row","contrast","axis","start","end","num_cpgs","diff","qValue",
                    "tool","length","width","mean_cov","selected","methods","reasons");
             var summary = output(dir,"contrasts.tsv","contrast","rows","selected","positive","negative","camel",
                    "metilene","bsseq","mean","mean_abs","median","variance","min","max","mean_width","mean_length")) {
            for (var e : groups.entrySet()) {
                String name = e.getKey();
                var list = e.getValue();
                list.sort(byPosition);
                int n = list.size(), selected = 0, pos = 0, neg = 0, camel = 0, met = 0;
                var lengths = new IntSummaryStatistics();
                for (var r : list) {
                    Span s = r.span;
                    f.printRecord(r.row,name,s.axis,s.start,s.end,r.sites,r.diff,display(r.q),r.tool,s.length(),
                            s.length()+1,display(r.coverage),r.selected,r.review.status,r.review.reasons);
                    lengths.accept(s.length());
                    if (r.selected) selected++;
                    if (r.diff > 0) pos++;
                    if (r.diff < 0) neg++;
                    if (r.tool.equals("camel")) camel++;
                    if (r.tool.equals("metilene")) met++;
                }
                if (n == 0) {
                    summary.printRecord(name,0,0,0,0,0,0,0,NA,NA,NA,NA,NA,NA,NA,NA);
                    continue;
                }
                double[] d = list.stream().mapToDouble(Region::diff).sorted().toArray();
                double mean = Arrays.stream(d).average().orElseThrow();
                double meanAbs = Arrays.stream(d).map(Math::abs).average().orElseThrow();
                double median = (d[(n-1)/2]+d[n/2])/2;
                double variance = Arrays.stream(d).map(v -> (v-mean)*(v-mean)).average().orElseThrow();
                summary.printRecord(name,n,selected,pos,neg,camel,met,n-camel-met,mean,meanAbs,median,
                        variance,d[0],d[n-1],lengths.getAverage()+1,lengths.getAverage());
            }
        }
    }
}

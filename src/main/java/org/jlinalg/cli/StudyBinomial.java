/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.stats.BinomialEnrichment;
import org.jlinalg.stats.BinomialEnrichment.Tail;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Aggregate exact tests with explicit alternatives, testing families and a published-results audit. */
final class StudyBinomial {
    private StudyBinomial() {}
    private static final String SHA = "c3796e777fab0808269617a0e32bf4c73d8bdc0477eeb32edf652a662c6a3779";
    private static final String COLUMNS = "family id successes trials probability alternative tests rule";
    private static final String[] ALL = (COLUMNS + " reported_p reported_q reported_or").split(" ");
    private static final String NA = "NA";
    private static final double LOG_THRESHOLD = Math.log(.05);

    private record Test(String[] values, int trials, double nullP, double logP, double odds, boolean roundedGate,
                        String state, Double reportedP, Double reportedQ, Double reportedOdds) {}
    private static final class Family {
        final int size;
        final Map<String,Test> rows = new LinkedHashMap<>();
        Family(int size) { this.size = size; }
    }
    private final Map<String,Family> families = new LinkedHashMap<>();

    static void run(Pin pin, Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        String source = opts.getOrDefault("source","");
        var study = new StudyBinomial();
        switch (source) {
            case "p144" -> {
                if (!SHA.equals(pin.sha256()))
                    throw new IOException("Restore the original P144 Supplementary Tables 1-5 workbook or use --source table");
                study.workbook(pin.path());
                warnings.add("P144 TABLE 2. The 138 selected rows imply 6,375 tests for BH. Confirm the complete "
                        + "roster with the authors. The extra data index shifts the published headings by one column.");
                warnings.add("P144 TABLE 4. The pooled fraction 91/2351 is inferred from disclosed odds ratios. "
                        + "Check the original population and correction family. The 26 published rows may be a subset.");
                meta.put("study","10.1038/s41588-025-02374-0, Supplementary Tables 2 and 4");
            }
            case "table" -> study.read(pin.path());
            default -> throw new IOException("Choose --source table or --source p144");
        }
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
        if (study.families.isEmpty()) throw new IOException("Provide at least one count row");
        meta.put("source",source);
        meta.put("adjustment","Benjamini-Hochberg per family, natural log tails, declared tests");
        study.write(dir, meta, warnings);
    }

    private void workbook(Path file) throws IOException {
        int index = 0;
        for (var r : CnaBurdenWorkbook.binomial(file,2)) {
            if (!r.get(0).equals(Integer.toString(++index))) throw new IOException("Unexpected P144 position index");
            add("P144_T2",r.get(2)+":"+r.get(1),r.get(3),r.get(4),r.get(5),"greater","6375",
                    "p144",r.get(6),r.get(7),NA);
        }
        for (var r : CnaBurdenWorkbook.binomial(file,4)) {
            // Mask the reported odds ratio as well as the count on suppressed rows.
            add("P144_T4",r.get(0),r.get(2),r.get(1),"91/2351","two.sided","26","none",
                    r.get(3),r.get(5),r.get(2).equals("<5") ? NA : r.get(4));
        }
    }

    private void read(Path file) throws IOException {
        try (var reader = FollowupSupport.textReader(file);
             var table = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                     .setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            var names = table.getHeaderNames();
            if (!names.equals(List.of(COLUMNS.split(" "))) && !names.equals(List.of(ALL)))
                throw new IOException("Use " + COLUMNS + " in order, optionally followed by reported_p reported_q reported_or");
            for (var row : table) {
                String[] values = new String[ALL.length];
                for (int i=0; i<values.length; i++) values[i] = i < names.size() ? field(row,ALL[i]) : NA;
                add(values);
            }
        } catch (UncheckedIOException e) {
            throw e.getCause();
        }
    }

    private static int count(String s, String name) throws IOException {
        if (s.matches("[0-9]{1,10}")) {
            long n = Long.parseLong(s);
            if (n <= Integer.MAX_VALUE) return (int)n;
        }
        throw new IOException("Require a nonnegative integer up to 2147483647 in " + name);
    }

    private static double decimal(String s, String name, boolean probability) throws IOException {
        if (s.length() <= 128 && s.matches("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]{1,3})?")) {
            BigDecimal exact = new BigDecimal(s);
            double value = exact.doubleValue();
            if (Double.isFinite(value) && (value != 0 || exact.signum() == 0)
                    && (!probability || value < 1 || exact.compareTo(BigDecimal.ONE) == 0)) return value;
        }
        throw new IOException("Check the decimal range and precision of " + name);
    }

    private static double nullProbability(String s) throws IOException {
        if (!s.contains("/")) return decimal(s,"probability",true);
        String[] parts = s.split("/",-1);
        if (parts.length == 2) {
            int x = count(parts[0],"reference successes"), n = count(parts[1],"reference total");
            if (n > 0 && x <= n) return (double)x / n;
        }
        throw new IOException("Use a probability in [0,1] or reference successes/total");
    }

    private static Double reported(String[] v, int i) throws IOException {
        return v[i].equals(NA) ? null : decimal(v[i],ALL[i],i != 10);
    }

    // Check equality against the supplied decimal or rational before binary rounding.
    private static boolean belowTwice(int x, int n, String probability) {
        String[] parts = probability.split("/");
        BigDecimal lhs = BigDecimal.valueOf(x);
        if (parts.length == 2) lhs = lhs.multiply(new BigDecimal(parts[1]));
        return lhs.compareTo(new BigDecimal(parts[0]).multiply(BigDecimal.valueOf(2L * n))) < 0;
    }

    private void add(String... v) throws IOException {
        for (int i=0; i<2; i++)
            if (v[i].isBlank() || !v[i].strip().equals(v[i]) || v[i].chars().anyMatch(Character::isISOControl))
                throw new IOException("Use nonempty family and id without padding or control characters");
        int n = count(v[3],"trials"), total = count(v[6],"tests");
        if (n == 0 || total == 0) throw new IOException("Require positive trials and tests");
        Family family = families.computeIfAbsent(v[0], key -> new Family(total));
        if (family.size != total) throw new IOException("Keep tests constant within a family");
        if (family.rows.containsKey(v[1])) throw new IOException("Duplicate id within a testing family");
        if (family.rows.size() >= total) throw new IOException("Declared tests is smaller than the family row count");
        double p = nullProbability(v[4]);
        Tail tail = switch (v[5]) {
            case "greater" -> Tail.GREATER;
            case "less" -> Tail.LESS;
            case "two.sided" -> Tail.TWO_SIDED;
            case "strict.greater" -> Tail.STRICT_GREATER;
            default -> throw new IOException("Choose greater, less, two.sided or strict.greater");
        };
        boolean gate = v[7].equals("p144");
        if (gate ? tail != Tail.GREATER : !v[7].equals("none"))
            throw new IOException("Use rule none or apply p144 only with greater");
        Double refP = reported(v,8), refQ = reported(v,9), refOR = reported(v,10);
        if (v[2].equals("<5")) {
            if (refP == null || refP == 0 || refOR != null || gate)
                throw new IOException("For a suppressed count provide a positive reported_p for BH, NA reported_or and rule none");
            family.rows.put(v[1],new Test(v,n,p,Math.log(refP),Double.NaN,false,"SUPPRESSED",refP,refQ,null));
            return;
        }
        int x = count(v[2],"successes");
        if (x > n) throw new IOException("Successes exceed trials");
        boolean filtered = gate && belowTwice(x,n,v[4]);
        boolean roundedGate = gate && filtered != (x < 2 * (n * p));
        double logP = filtered ? 0 : BinomialEnrichment.logProbability(x,n,p,tail);
        double odds = p == 0 || p == 1 ? Double.NaN : (x * (1-p)) / ((n-x) * p);
        family.rows.put(v[1],new Test(v,n,p,logP,odds,roundedGate,filtered ? "BELOW_TWICE_EXPECTED" : "TESTED",refP,refQ,refOR));
    }

    private static String compareTail(double log, Double expected) {
        if (expected != null && expected == 0 && Double.isFinite(log)) return "DIFFERENCE";
        return compare(Math.exp(log),expected);
    }

    private static String compare(double actual, Double expected) {
        if (expected == null) return NA;
        if (actual == expected || Double.isFinite(actual) && Math.abs(actual - expected) <= 1e-10 * Math.abs(expected))
            return "MATCH";
        return "DIFFERENCE";
    }

    private static Object value(double x) {
        return Double.isNaN(x) ? NA : Double.isInfinite(x) ? (x < 0 ? "-Inf" : "Inf") : x;
    }

    private void write(Path dir, Map<String,Object> meta, List<String> warnings) throws IOException {
        int boundaries = 0, rounding = 0;
        int rows = 0, suppressed = 0, filtered = 0, underflows = 0, mismatches = 0, incomplete = 0;
        try (var audit = output(dir,"input.tsv",ALL);
             var results = output(dir,"results.tsv","family","id","successes","trials","null_probability","expected",
                     "alternative","tests","state","odds_ratio","p","log_p","q","log_q","q_lt_0.05",
                     "reported_p","reported_q","reported_or","p_check","q_check","or_check");
             var groups = output(dir,"families.tsv","family","rows","tests","tested","gated","suppressed",
                     "passing","p_differences","q_differences","or_differences")) {
            for (var entry : families.entrySet()) {
                var f = entry.getValue();
                if (f.size > f.rows.size()) incomplete++;
                double[] logs = f.rows.values().stream().mapToDouble(Test::logP).toArray();
                double[] adjusted = BinomialEnrichment.adjustLogBH(logs, f.size);
                int i = 0, masked = 0, gated = 0, passing = 0, dp = 0, dq = 0, dor = 0;
                for (Test t : f.rows.values()) {
                    String[] v = t.values;
                    audit.printRecord((Object[]) v);
                    boolean hidden = t.state.equals("SUPPRESSED");
                    if (hidden) masked++;
                    if (t.state.equals("BELOW_TWICE_EXPECTED")) gated++;
                    double logQ = adjusted[i++], raw = Math.exp(t.logP), q = Math.exp(logQ);
                    if ((raw == 0 && Double.isFinite(t.logP)) || (q == 0 && Double.isFinite(logQ))) underflows++;
                    if (t.roundedGate) rounding++;
                    boolean near = Math.abs(logQ - LOG_THRESHOLD) <= 8 * Math.ulp(LOG_THRESHOLD);
                    if (near) boundaries++;
                    boolean pass = !near && logQ < LOG_THRESHOLD;
                    if (pass) passing++;
                    String pCheck = hidden ? "SUPPRESSED" : compareTail(t.logP,t.reportedP);
                    String qCheck = compareTail(logQ,t.reportedQ);
                    String orCheck = hidden ? "SUPPRESSED" : compare(t.odds,t.reportedOdds);
                    if (pCheck.equals("DIFFERENCE")) dp++;
                    if (qCheck.equals("DIFFERENCE")) dq++;
                    if (orCheck.equals("DIFFERENCE")) dor++;
                    results.printRecord(v[0],v[1],v[2],t.trials,t.nullP,t.trials*t.nullP,v[5],f.size,t.state,
                            value(t.odds), hidden ? NA : raw, hidden ? NA : value(t.logP), q, value(logQ),near ? "BOUNDARY" : pass,
                            v[8],v[9],v[10],pCheck,qCheck,orCheck);
                }
                groups.printRecord(entry.getKey(),i,f.size,i-masked-gated,gated,masked,passing,dp,dq,dor);
                rows += i;
                suppressed += masked;
                filtered += gated;
                mismatches += dp+dq+dor;
            }
        }
        meta.put("input_rows",rows);
        meta.put("families",families.size());
        meta.put("suppressed",suppressed);
        meta.put("gated",filtered);
        if (rounding > 0) warnings.add("ROUNDING. At " + rounding + " gates binary arithmetic would change "
                + "the decision. The comparison uses the supplied decimal or fraction exactly. Check with the source implementation.");
        if (boundaries > 0) warnings.add("BOUNDARY. " + boundaries + " adjusted values are within eight log-scale ULPs of "
                + "0.05. These are excluded from passing. Recheck at higher precision.");
        if (mismatches > 0) warnings.add("DIFFERENCE. " + mismatches + " published values differ. See families.tsv and "
                + "results.tsv. Check the reference probability, test direction and original BH family before interpretation.");
        if (suppressed > 0) warnings.add("SUPPRESSED. " + suppressed + " counts remain hidden. BH uses their published P "
                + "values only. Individual tests and odds ratios were skipped. Do not infer hidden counts.");
        if (filtered > 0) warnings.add("P144 RULE. " + filtered + " counts below twice their expectation received P = 1 "
                + "before adjustment. Check rule and expected in the exported tables.");
        if (incomplete > 0) warnings.add("PARTIAL FAMILY. Verify the declared test counts. Unlisted hypotheses contribute "
                + "as P = 1. Use the complete testing family when available.");
        if (underflows > 0) warnings.add("UNDERFLOW. Some positive tails rounded to zero. Use log_p and log_q. "
                + "BH was calculated on the log scale.");
        if (rows == suppressed + filtered) warnings.add("NO_RESULT. No observed count was tested. Check suppression and gating.");
    }
}

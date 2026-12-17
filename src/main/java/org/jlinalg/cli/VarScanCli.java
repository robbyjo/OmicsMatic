/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R006 review of existing anonymous human leukemia panel summaries. */
final class VarScanCli {
    private VarScanCli() {}

    private static final String HELP = """
            varscan panel --input counts.tsv[.gz] --out NEW
              Anonymous human panel counts, coverage and supplied review flags.
              Compare VarScan 2.4.6 statistics and separate R006 study exclusions.
            varscan cohort --input rates.tsv[.gz] --out NEW
              Check rounded R006 Table 1 rates against denominators of 100 and 323.
            No sequence data, new calls, population assignment or clinical interpretation.
            SKIP3 missing input. FAIL2 invalid or inconsistent records.
            See WARNINGS.md, analysis-status.json and docs/literature/varscan.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            require(op.equals("panel") || op.equals("cohort"),"Choose panel or cohort");
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out"));
            return VariantScoreAnalysis.execute("varscan",op,opt,out,err,(dir,m,warnings) -> {
                var pin = input(opt,"input");
                m.put("input_sha256",pin.sha256());
                m.put("study","R006");
                var summary = new LinkedHashMap<String,Integer>();
                if (op.equals("panel")) {
                    m.put("statistical_reference","VarScan 2.4.6");
                    m.put("reported_version","unspecified");
                    panel(pin.path(),dir,summary,warnings);
                } else {
                    cohort(pin.path(),dir,summary,warnings);
                }
                require(summary.get("rows") > 0,"Supply at least one record");
                try (var table = output(dir,"summary.tsv","metric","count")) {
                    for (var e : summary.entrySet()) table.printRecord(e.getKey(),e.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See varscan --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static String key(CSVRecord row, Set<String> seen) throws IOException {
        var id = field(row,"id");
        require(id.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}") && !id.equals("NA") && seen.add(id),
                "Expected a unique anonymous id at row " + row.getRecordNumber());
        return id;
    }

    private static int count(CSVRecord row, String column) throws IOException {
        var value = field(row,column);
        require(value.matches("[0-9]{1,9}"),"Check " + column + " at row " + row.getRecordNumber());
        return Integer.parseInt(value);
    }

    private static void record(Map<String,Integer> totals, String name, boolean yes) {
        totals.merge(name,yes ? 1 : 0,Math::addExact);
    }

    private record Test(double p, String tail) {}

    // Maintain the log factorials across rows. Preserve the published order of summation.
    private static final class Exact {
        private double[] logs = new double[1];

        Test test(int a, int b, int c, int d) {
            int n = a+b+c+d;
            if (n >= logs.length) {
                int start = logs.length;
                logs = Arrays.copyOf(logs, Math.max(n+1, start + start/2));
                for (int k = start; k < logs.length; k++) logs[k] = logs[k-1] + Math.log(k);
            }
            double fixed = logs[a+b] + logs[c+d] + logs[a+c] + logs[b+d];
            double p = tail(a,b,c,d,n,fixed,1,Math.min(b,c));
            return p >= 0.999 ? new Test(tail(a,b,c,d,n,fixed,-1,Math.min(a,d)),"left")
                    : new Test(p,"right");
        }

        private double tail(int a, int b, int c, int d, int n, double fixed, int sign, int end) {
            double sum = 0;
            for (int i = 0; i <= end; i++) {
                int h = i * sign;
                double denom = logs[a+h] + logs[b-h] + logs[c-h] + logs[d+h] + logs[n];
                sum += Math.exp(fixed - denom);
            }
            return sum;
        }
    }

    private static final String[] FLAGS = {"nonsynonymous","in_1000g","common_dbsnp142",
            "low_quality_region","universal_with_controls","noisy_sample"};

    private static void panel(Path source, Path dir, Map<String,Integer> totals,
                              List<String> warnings) throws IOException {
        var columns = new ArrayList<>(List.of("id","ref_plus","ref_minus","alt_plus","alt_minus",
                "other_plus","other_minus","amplicons","below15"));
        columns.addAll(List.of(FLAGS));
        var seen = new HashSet<String>();
        var exact = new Exact();
        try (var table = open(source,columns.toArray(String[]::new));
             var out = output(dir,"panel.tsv","id","depth","vaf","baseline_alt","evidence_p","evidence_tail",
                     "strand_p","strand_tail","strand_filter","gene_coverage","review","reasons","unresolved")) {
            require(table.getHeaderNames().size() == columns.size(),"Supply only the panel columns");
            for (var r : table) {
                String id = key(r,seen);
                int a = count(r,"ref_plus"), b = count(r,"ref_minus");
                int c = count(r,"alt_plus"), d = count(r,"alt_minus");
                int u = count(r,"other_plus"), v = count(r,"other_minus");
                long n = (long)a+b+c+d+u+v;
                require(n <= 2_000_000 && (long)a+b+c+d > 0,"Check panel depth at " + id);
                int ref = a+b, alt = c+d;
                int amps = count(r,"amplicons"), low = count(r,"below15");
                require(amps > 0 && low <= amps,"Check amplicon totals at " + id);
                int background = (int)((ref+alt)*0.001);
                Test evidence = exact.test(ref+alt-background,background,ref,alt);
                boolean directional = alt > 0 && (10*c < alt || 10*c > 9*alt);
                Test strand = new Test(1,"untested");
                if (directional) strand = ref > 1 ? exact.test(a,b,c,d)
                        : exact.test(alt/2,alt-alt/2,c,d);
                boolean balanced = ref <= 1 || (10*a >= ref && 10*a <= 9*ref);
                boolean bias = balanced && strand.p < 0.01;
                boolean unassessable = 100L*low >= 85L*amps;
                var reasons = new ArrayList<String>();
                var unknown = new ArrayList<String>();
                if (n < 15) reasons.add("depth");
                if (50L*alt < n) reasons.add("vaf");
                if (a+c+u > 0 && b+d+v > 0 && alt > 0 && (c == 0 || d == 0)) reasons.add("one_direction");
                for (String flag : FLAGS) {
                    String value = field(r,flag);
                    require(Set.of("0","1","NA").contains(value),"Check " + flag + " at " + id);
                    if (value.equals("NA")) unknown.add(flag);
                    else if (value.equals(flag.equals("nonsynonymous") ? "0" : "1"))
                        reasons.add(flag.equals("nonsynonymous") ? "synonymous" : flag);
                }
                String state = unassessable ? "gene_not_evaluable" :
                        !reasons.isEmpty() ? "excluded" : !unknown.isEmpty() ? "incomplete" : "retained_for_review";
                out.printRecord(id,n,(double)alt/n,background,evidence.p,evidence.tail,strand.p,strand.tail,
                        bias ? "Fail" : "Pass",unassessable ? "below_threshold" : "sufficient",state,
                        reasons.isEmpty() ? "." : String.join(",",reasons),
                        unknown.isEmpty() ? "." : String.join(",",unknown));
                record(totals,"unknown_flags",!unknown.isEmpty());
                record(totals,"numerical_limit",evidence.p == 0 || evidence.p > 1 || strand.p == 0 || strand.p > 1);
                record(totals,"strand_fail",bias);
                for (String s : List.of("gene_not_evaluable","excluded","incomplete","retained_for_review"))
                    record(totals,s,state.equals(s));
            }
        }
        totals.put("rows",seen.size());
        if (totals.getOrDefault("unknown_flags",0) > 0)
            warnings.add("Review unresolved flags in panel.tsv. Supply documented flags to complete the review.");
        if (totals.getOrDefault("numerical_limit",0) > 0)
            warnings.add("A calculated tail reached zero or exceeded one through rounding. Inspect the raw values before use.");
    }

    // The published percentages have two decimal places. Exact integer arithmetic
    // separates incompatible displays from an inferred count at the stated sample size.
    private static String compatible(CSVRecord row, String column, int size) throws IOException {
        int units;
        try {
            var value = field(row,column);
            require(value.matches("[01](?:[.][0-9]{1,4})?"),"Supply rates as fractions to four decimals");
            units = new BigDecimal(value).movePointRight(4).intValueExact();
            require(units <= 10000,"Rate above one at row " + row.getRecordNumber());
        } catch (ArithmeticException ex) {
            throw new IOException("Invalid fraction at row " + row.getRecordNumber());
        }
        int k = (units * size + 5000)/10000;
        return (2*k*10000 + size)/(2*size) == units ? Integer.toString(k) : "NA";
    }

    private static void cohort(Path source, Path dir, Map<String,Integer> totals,
                               List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        try (var table = open(source,"id","alliance","beataml");
             var out = output(dir,"cohort.tsv","id","alliance_compatible_count","beataml_compatible_count")) {
            require(table.getHeaderNames().size() == 3,"Supply only the three cohort columns");
            for (var row : table) {
                String id = key(row,seen);
                String x = compatible(row,"alliance",100), y = compatible(row,"beataml",323);
                out.printRecord(id,x,y);
                record(totals,"alliance_incompatible",x.equals("NA"));
                record(totals,"beataml_incompatible",y.equals("NA"));
            }
        }
        totals.put("rows",seen.size());
        if (totals.getOrDefault("alliance_incompatible",0) + totals.getOrDefault("beataml_incompatible",0) > 0)
            warnings.add("NA marks a rate incompatible with the stated cohort size at two percentage decimals. "
                    + "Check the effective denominator and rounding before interpreting any count.");
    }
}

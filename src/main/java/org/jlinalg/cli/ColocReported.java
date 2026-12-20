/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static java.math.BigDecimal.ONE;
import static java.math.BigDecimal.ZERO;

/** Descriptive analysis of published H3/H4 pairs without imputing the unreported hypotheses. */
final class ColocReported {
    private ColocReported() {}

    static final String HELP = """

        coloc-signals reported --format tsv|r035 --summary FILE --out NEW [--h4 P [--odds K]]
          tsv: ID GROUP PP3 PP4 with literal tabs, unique ID. Plain or gzip text.
          r035: original 41586_2025_8771_MOESM3_ESM.xlsx, Tables 3, 19 and 28.
          --h4 and --odds are optional user scenarios for reported pairs (plasma for R035).
          Require PP4 > P and, when requested, PP4 > K * PP3. No default threshold.
          The published tissue criterion is separate. Read WARNINGS.md and analysis-status.json.
          SKIP3 restore the missing input. FAIL2 check headers, values and version. Use a new output.
          See docs/literature/coloc-reported.md. No prior changes or inference from missing values.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && Set.of("-h","--help").contains(args[0])) {out.print(HELP); return 0;}
        try {
            var opts=FollowupSupport.options(args,Set.of("summary","format","out","h4","odds"));
            return VariantScoreAnalysis.execute("coloc-signals","reported",opts,out,err,
                    (dir,m,w)->analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". Check coloc-signals reported --help.");
            return 2;
        }
    }

    record Pair(String id,String group,String pp3,String pp4) {}
    record Scenario(BigDecimal h4, BigDecimal odds) {
        static Scenario read(Map<String,String> opts) throws IOException {
            BigDecimal h4=opts.containsKey("h4") ? decimal(opts.get("h4"),"--h4",true) : null;
            BigDecimal odds=opts.containsKey("odds") ? decimal(opts.get("odds"),"--odds",false) : null;
            if (odds!=null && (h4==null || odds.signum()==0))
                throw new IOException("Supply --h4 with a strictly positive --odds");
            return new Scenario(h4,odds);
        }

        String decision(BigDecimal a, BigDecimal b) {
            if (h4==null) return "UNSCORED";
            // Compare products exactly, even at zero PP3 and at ties in the displayed quotient.
            return b.compareTo(h4)>0 && (odds==null || b.compareTo(a.multiply(odds))>0) ? "PASS" : "FAIL";
        }
    }

    private static BigDecimal decimal(String s,String field,boolean probability) throws IOException {
        try {
            if (s.length()<=96 && s.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
                var value=new BigDecimal(s);
                if (value.signum()>=0 && Math.abs((long)value.scale())<=4096
                        && (!probability || value.compareTo(ONE)<=0)) return value;
            }
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid "+field+". Supply a finite decimal "+(probability?"in [0,1]":"above zero"));
    }

    private static final class Counts {
        int n, h4, h3, pass, fail;
        void add(int delta,String decision) {
            n++;
            if (delta>0) h4++;
            if (delta<0) h3++;
            if (decision.equals("PASS")) pass++;
            if (decision.equals("FAIL")) fail++;
        }
        String row(String id) {
            return id+"\t"+n+"\t"+h4+"\t"+h3+"\t"+(n-h3-h4)+"\t"+pass+"\t"+fail+"\t"+(n-pass-fail)+"\n";
        }
    }

    private static String ratio(BigDecimal a,BigDecimal b) {
        return b.signum()==0 ? (a.signum()==0?"NA":"Inf")
                : a.divide(b,MathContext.DECIMAL128).stripTrailingZeros().toString();
    }

    private static final class Summary {
        final BufferedWriter report;
        final Scenario rule;
        final Set<String> seen=new HashSet<>();
        final Map<String,Counts> groups=new LinkedHashMap<>();
        final List<String> excess=new ArrayList<>();
        int zero3, zeroBoth;

        Summary(BufferedWriter report,Scenario rule) throws IOException {
            this.report=report;
            this.rule=rule;
            report.write("ID\tGROUP\tPP3\tPP4\tSUM\tEXCESS\tH4_SHARE\tH4_OVER_H3\tDOMINANT\tDECISION\n");
        }

        void add(Pair row, boolean pinned) throws IOException {
            for (var key:List.of(row.id,row.group))
                if (key.isBlank() || !key.equals(key.strip()) || key.equals("NA") || key.length()>1024 ||
                        key.codePoints().anyMatch(Character::isISOControl))
                    throw new IOException("Supply nonempty ID and GROUP without control characters or edge whitespace");
            if (!seen.add(row.id)) throw new IOException("Duplicate comparison ID "+row.id);
            var a=decimal(row.pp3,"PP3 at "+row.id,true);
            var b=decimal(row.pp4,"PP4 at "+row.id,true);
            var sum=a.add(b);
            var over=sum.subtract(ONE).max(ZERO);
            if (over.signum()>0) {
                // Only the exact pinned workbook is admitted with reported excess mass.
                if (!pinned || over.compareTo(new BigDecimal("1e-7"))>0)
                    throw new IOException("PP3 + PP4 exceeds one at "+row.id+". Check unrounded sources");
                excess.add(row.id);
            }
            if (a.signum()==0) zero3++;
            if (sum.signum()==0) zeroBoth++;
            int order=b.compareTo(a);
            String decision=rule.decision(a,b);
            groups.computeIfAbsent(row.group,k->new Counts()).add(order,decision);
            report.write(String.join("\t",row.id,row.group,row.pp3,row.pp4,sum.toString(),over.toString(),
                    ratio(b,sum),ratio(b,a),order>0?"H4":order<0?"H3":"TIE",decision)+"\n");
        }

        void finish(Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
            if (seen.isEmpty()) throw new IOException("No reported comparisons. Provide at least one data row");
            try (var g=Files.newBufferedWriter(dir.resolve("groups.tsv"))) {
                g.write("GROUP\tN\tH4_DOMINANT\tH3_DOMINANT\tTIES\tPASS\tFAIL\tUNSCORED\n");
                for (var entry:groups.entrySet()) g.write(entry.getValue().row(entry.getKey()));
            }
            m.put("comparisons",seen.size());
            m.put("groups",groups.size());
            m.put("pp3_zero",zero3);
            m.put("zero_pair",zeroBoth);
            m.put("excess_ids",excess);
            if (!excess.isEmpty()) warnings.add("WARNING. Reported PP3 + PP4 exceeds one at "+
                    String.join(", ",excess)+". Inspect EXCESS, including small spreadsheet precision effects. "+
                    "Values are preserved. Obtain original estimates before inference.");
            if (zero3>0) warnings.add("WARNING. PP3 is zero for "+zero3+" pair(s). Inf denotes a positive PP4 "+
                    "over reported zero. Both zero gives NA for both ratios. Check rounding before interpretation.");
        }
    }

    private static void tsv(Path p,Summary summary) throws IOException {
        try (var in=FollowupSupport.textReader(p)) {
            if (!"ID\tGROUP\tPP3\tPP4".equals(in.readLine()))
                throw new IOException("Require ID GROUP PP3 PP4 in order with literal tabs");
            int line=1;
            for (String s;(s=in.readLine())!=null;) {
                line++;
                var f=s.split("\t",-1);
                if (f.length!=4 || s.indexOf('\uFFFD')>=0)
                    throw new IOException("Expected four UTF-8 fields at line "+line);
                summary.add(new Pair(f[0],f[1],f[2],f[3]),false);
            }
        }
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        String format=FollowupSupport.required(opts,"format");
        if (!Set.of("r035","tsv").contains(format)) throw new IOException("Choose --format r035 or tsv");
        Scenario rule=Scenario.read(opts);
        var file=AnalysisFileSupport.input(opts,"summary");
        m.put("summary_sha256",file.sha256());
        m.put("format",format);
        m.put("reported_rule",rule.h4==null?"UNSCORED":"PP4 > "+rule.h4+
                (rule.odds==null?"":" and PP4 > "+rule.odds+" * PP3"));
        w.add("WARNING. H4_SHARE is conditional on H3 or H4. Use PP4 for the reported probability. "+
                "H0, H1 and H2 are unavailable here. Obtain full posteriors and effective priors before sensitivity analysis.");
        if (rule.h4!=null) w.add("WARNING. PASS and FAIL reflect your scenario on reported pairs only. "+
                "Document the thresholds and check full precision before using a decision.");
        try (var report=Files.newBufferedWriter(dir.resolve("reported.tsv"))) {
            Summary summary=new Summary(report,rule);
            if (format.equals("r035")) {
                if (!file.sha256().equals(ColocOaPlasma.SHA256))
                    throw new IOException("Restore the original 41586_2025_8771_MOESM3_ESM.xlsx without re-saving it");
                w.add("WARNING. Table 28 supplies selected plasma results without a stated numerical cutoff. "+
                        "Analyze primary tissue Table 19 separately using tissues.tsv. Neither table represents all tests.");
                try (var book=new DeepRipeWorkbook(file.path())) {
                    for (Pair pair:ColocOaPlasma.write(book,dir,m)) summary.add(pair,true);
                    ColocOaSignals.write(book,dir,m,w);
                    ColocOaTissues.write(book,dir,m,w);
                }
            } else tsv(file.path(),summary);
            summary.finish(dir,m,w);
        }
        file.check();
    }
}

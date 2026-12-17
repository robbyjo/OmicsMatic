/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-replicate evidence calculations for retrospective P165 review. */
final class RePlowCli {
    private RePlowCli() {}

    private static final String HELP = """
            replow score --input pairs.tsv --background groups.tsv --individual component|standalone
                         [--prior 0.000003] --out NEW
            replow retain --input reported.tsv --out NEW
            replow fractions --input fractions.tsv --out NEW
              score uses published equations on anonymous aggregate measurements.
              component uses individual likelihood contributions. standalone fits each side alone.
              retain checks supplied joint and individual log ratios using strict positive signs.
              fractions compares BAF with BAF_ampseq in the P165 Table 5 format.
              Inspect WARNINGS.md for boundary cases. SKIP3 missing input. FAIL2 invalid data.
              No read analysis, reference lookup or clinical interpretation. See docs/literature/replow.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> allowed = switch (op) {
                case "score" -> Set.of("input","background","prior","individual","out");
                case "retain","fractions" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Choose score, retain or fractions");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("replow",op,options,out,err,(dir,m,warnings)->{
                Pin source = input(options,"input");
                m.put("input_sha256",source.sha256());
                m.put("study","P165");
                var stats = new LinkedHashMap<String,Object>();
                switch (op) {
                    case "score" -> {
                        var mode = FollowupSupport.required(options,"individual");
                        require(mode.equals("component") || mode.equals("standalone"),
                                "Choose --individual component or standalone explicitly");
                        double prior = number(options.getOrDefault("prior","0.000003"),"prior");
                        require(prior > 0 && prior < 1,"Supply a prior frequency strictly between zero and one");
                        Pin bg = input(options,"background");
                        var model = fit(bg.path(),dir);
                        bg.check();
                        m.put("background_sha256",bg.sha256());
                        m.put("individual",mode);
                        m.put("prior",prior);
                        m.put("log_base","natural");
                        score(source.path(),dir,stats,warnings,model,prior,mode);
                    }
                    case "retain" -> retain(source.path(),dir,stats);
                    case "fractions" -> fractions(source.path(),dir,stats,warnings);
                    default -> throw new AssertionError(op);
                }
                require(!Integer.valueOf(0).equals(stats.get("rows")),"Supply at least one data row");
                try (var f = output(dir,"summary.tsv","metric","value")) {
                    for (var entry : stats.entrySet()) f.printRecord(entry.getKey(),entry.getValue());
                }
                source.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See replow --help.");
            return 2;
        }
    }

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }

    private static String label(CSVRecord row, String column) throws IOException {
        String s = field(row,column);
        require(s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") && !s.equals("NA"),
                "Use a complete anonymous " + column + " at row " + row.getRecordNumber());
        return s;
    }

    private static String unique(CSVRecord row, Set<String> seen) throws IOException {
        String s = label(row,"id");
        require(seen.add(s),"Duplicate id at row " + row.getRecordNumber());
        return s;
    }

    private static double value(CSVRecord row, String key) throws IOException {
        return number(field(row,key),key);
    }

    private static double finite(double x) {
        require(Double.isFinite(x),"Nonfinite score. Check the magnitude of the input values");
        return x;
    }

    private record Key(String group, int replicate) {}
    private record Counts(int positive, int eligible) {
        double frequency() { return positive / (double) eligible; }
    }
    private record Model(Map<Key,Double> rates, double first, double second) {
        double rate(String group, int replicate) {
            Double x = rates.get(new Key(group,replicate));
            require(x != null,"Supply a matching background row for " + group + " and replicate " + replicate);
            return x;
        }
    }

    // Whole-background proportions are replicate-specific. Do not count them again for every group.
    private static Model fit(Path file, Path dir) throws IOException {
        var counts = new HashMap<Integer,Counts>();
        var rates = new LinkedHashMap<Key,Double>();
        try (var table = open(file,"group","replicate","eligible","positive","group_positive","sum_fraction");
             var f = output(dir,"background.tsv","group","replicate","frequency","rate")) {
            for (var row : table) {
                var group = label(row,"group");
                int j = positive(field(row,"replicate"),"replicate");
                require(j <= 2,"Use replicate 1 or 2");
                var c = new Counts(positive(field(row,"positive"),"positive"),
                        positive(field(row,"eligible"),"eligible"));
                int n = positive(field(row,"group_positive"),"group_positive");
                double sum = value(row,"sum_fraction");
                require(c.positive <= c.eligible && n <= c.positive && sum > 0 && sum <= n,
                        "Inconsistent background counts or sum at row " + row.getRecordNumber());
                counts.putIfAbsent(j,c);
                require(counts.get(j).equals(c),"Conflicting overall counts for replicate " + j);
                double rate = finite(n / sum);
                require(rates.putIfAbsent(new Key(group,j),rate) == null,"Duplicate group and replicate");
                f.printRecord(group,j,c.frequency(),rate);
            }
        }
        require(counts.size() == 2,"Supply positive background summaries for both replicates");
        for (Key key : rates.keySet())
            require(rates.containsKey(new Key(key.group,3-key.replicate)),"Incomplete group " + key.group);
        return new Model(rates,counts.get(1).frequency(),counts.get(2).frequency());
    }

    private record Sample(int n, double adjusted, double fraction) {
        static Sample read(CSVRecord r, int j) throws IOException {
            int n = positive(field(r,"total_"+j),"total_"+j);
            double observed = value(r,"observed_"+j);
            double expected = value(r,"expected_"+j);
            require(observed >= 0 && observed <= n && observed == Math.rint(observed)
                            && expected >= 0 && expected <= observed,
                    "Check total, observed and expected at row " + r.getRecordNumber());
            double adjusted = observed - expected;
            return new Sample(n,adjusted,adjusted/n);
        }

        double evidence(double mean, double rate) {
            // Equations 5 and 8–10 use densities on fractions, including the normalizing constants.
            double variance = mean*(1-mean)/n;
            double delta = fraction-mean;
            double normal = -0.5*(Math.log(2*Math.PI) + Math.log(variance) + delta*delta/variance);
            return finite(normal - (Math.log(rate) - rate*fraction));
        }

        double standalone(double rate, double prior, double frequency) {
            if (fraction == 0 || fraction == 1) return Double.NaN;
            return finite(evidence(fraction,rate) + logOdds(prior,frequency));
        }
    }

    private static double logOdds(double prior, double frequency) {
        return Math.log(prior)-Math.log(frequency);
    }

    private static Object display(double v) { return Double.isNaN(v) ? "NA" : v; }

    private static final class Outcomes {
        private int rows, jointPositive, bothPositive, retained, unavailable;

        String count(double joint, double a, double b) {
            rows++;
            if (joint > 0) jointPositive++;
            if (a > 0 && b > 0) bothPositive++;
            if (Double.isNaN(joint) || Double.isNaN(a) || Double.isNaN(b)) {
                unavailable++;
                return "NA";
            }
            if (joint > 0 && a > 0 && b > 0) {
                retained++;
                return "yes";
            }
            return "no";
        }

        void summarize(Map<String,Object> stats) {
            stats.put("rows",rows);
            stats.put("positive_joint",jointPositive);
            stats.put("positive_both",bothPositive);
            stats.put("retained",retained);
            stats.put("unavailable",unavailable);
        }
    }

    private static void score(Path input, Path dir, Map<String,Object> stats, List<String> warnings,
                              Model model, double prior, String mode) throws IOException {
        var ids = new HashSet<String>();
        var outcomes = new Outcomes();
        double background = (model.first+model.second)/2;
        double odds = logOdds(prior,background);
        stats.put("background_frequency",background);
        stats.put("log_prior_ratio",odds);
        warnings.add("P165 does not define the individual log ratio formula. Review the selected " + mode
                + " calculation. Use retain for original reported log ratios.");
        try (var rows = open(input,"id","group","total_1","observed_1","expected_1","total_2","observed_2","expected_2");
             var f = output(dir,"scores.tsv","id","group","adjusted_1","adjusted_2","fraction_1","fraction_2",
                     "mean_fraction","component_1","component_2","joint","individual_1","individual_2","retained")) {
            for (var row : rows) {
                String id = unique(row,ids);
                String group = label(row,"group");
                double r1 = model.rate(group,1), r2 = model.rate(group,2);
                var a = Sample.read(row,1);
                var b = Sample.read(row,2);
                double mean = (a.fraction + b.fraction)/2;
                double ca = Double.NaN, cb = Double.NaN, joint = Double.NaN;
                if (mean > 0 && mean < 1) {
                    ca = a.evidence(mean,r1);
                    cb = b.evidence(mean,r2);
                    joint = finite(odds + (ca+cb));
                }
                boolean standalone = mode.equals("standalone");
                double x = standalone ? a.standalone(r1,prior,model.first) : ca;
                double y = standalone ? b.standalone(r2,prior,model.second) : cb;
                f.printRecord(id,group,a.adjusted,b.adjusted,a.fraction,b.fraction,mean,display(ca),display(cb),
                        display(joint),display(x),display(y),outcomes.count(joint,x,y));
            }
        }
        outcomes.summarize(stats);
        if (outcomes.unavailable > 0)
            warnings.add(outcomes.unavailable + " rows have zero model variance. Review NA scores separately.");
    }

    private static void retain(Path input, Path dir, Map<String,Object> stats) throws IOException {
        var ids = new HashSet<String>();
        var outcomes = new Outcomes();
        try (var rows = open(input,"id","joint","individual_1","individual_2");
             var f = output(dir,"decisions.tsv","id","joint","individual_1","individual_2","retained")) {
            for (var row : rows) {
                String id = unique(row,ids);
                double joint = value(row,"joint");
                double a = value(row,"individual_1");
                double b = value(row,"individual_2");
                f.printRecord(id,joint,a,b,outcomes.count(joint,a,b));
            }
        }
        outcomes.summarize(stats);
    }

    private static void fractions(Path input, Path dir, Map<String,Object> stats, List<String> warnings)
            throws IOException {
        int n = 0, aboveA = 0, aboveB = 0, both = 0, higher = 0, equal = 0;
        double meanA = 0, meanB = 0, ssA = 0, ssB = 0, cross = 0, absolute = 0, difference = 0;
        try (var rows = open(input,"BAF","BAF_ampseq");
             var f = output(dir,"pairs.tsv","row","BAF","BAF_ampseq","difference","above_10pct","ampseq_above_10pct")) {
            for (var row : rows) {
                double a = value(row,"BAF"), b = value(row,"BAF_ampseq");
                require(0 <= a && a <= 1 && 0 <= b && b <= 1,"Use fractions in [0,1] at row " + row.getRecordNumber());
                n++;
                double da = a-meanA, db = b-meanB;
                meanA += da/n;
                meanB += db/n;
                ssA += da*(a-meanA);
                ssB += db*(b-meanB);
                cross += da*(b-meanB);
                difference += a-b;
                absolute += Math.abs(a-b);
                if (a > b) higher++;
                if (a == b) equal++;
                if (a > .1) aboveA++;
                if (b > .1) aboveB++;
                if (a > .1 && b > .1) both++;
                f.printRecord(n,a,b,a-b,a>.1,b>.1);
            }
        }
        require(n > 0,"Supply at least one pair");
        stats.put("rows",n);
        stats.put("above_10pct",aboveA);
        stats.put("ampseq_above_10pct",aboveB);
        stats.put("both_above_10pct",both);
        stats.put("higher",higher);
        stats.put("equal",equal);
        stats.put("lower",n-higher-equal);
        stats.put("mean_difference",difference/n);
        stats.put("mean_absolute_difference",absolute/n);
        if (ssA > 0 && ssB > 0) {
            double r = finite(cross/Math.sqrt(ssA)/Math.sqrt(ssB));
            stats.put("pearson",Math.max(-1,Math.min(1,r)));
        } else {
            stats.put("pearson","NA");
            warnings.add("Correlation unavailable. Check for constant columns or a single pair.");
        }
        warnings.add("Agreement of published fractions cannot verify replicate log ratios or the original exclusions.");
    }
}

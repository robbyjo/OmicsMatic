/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.enrichment.FumaGeneSetEnrichment;
import org.jlinalg.enrichment.FumaGeneSetEnrichment.Adjustment;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Independent score tests on grouped binomial counts, with optional within-test comparisons. */
final class RStatsProportion {
    private RStatsProportion() {}
    static final Set<String> OPTIONS = Set.of("input", "out", "alternative", "correct",
            "conf-level", "null", "pairwise", "adjust");
    static final String HELP = """
            r-stats prop-test --input COUNTS.tsv[.gz] --out NEW [--alternative two.sided|less|greater]
              [--correct true|false] [--conf-level 0.95] [--null P] [--pairwise true] [--adjust holm]
              Supply group, successes and trials with complete integer counts, optionally test and p.
              Each test is independent. Use one row per group in comparison order. Supply null
              probabilities p for every group in a test or leave all blank/NA. Defaults are 0.5
              for one group and pooled equality otherwise. --null replaces the one-group default
              only for tables without p. Probabilities and confidence levels must be in (0,1).
              results.tsv reports asymptotic tests, with continuity correction enabled by default.
              Intervals cover one proportion or the first minus second for two-group equality.
              estimates.tsv shows observed proportions and expected probabilities under the null.
              --pairwise true requires equality tests. In pairwise.tsv the later group comes first
              as in R's lower triangle. Adjust within each test using holm, hochberg, hommel,
              bonferroni, BH, fdr, BY or none. No adjustment is made across tests.
              Check WARNINGS.md for small expected counts or undefined statistics. On exit 3 restore
              the input. On exit 2 correct the table or options. Retry with a new output directory.
            """;

    private record Count(String group, int successes, int trials, double p) {
        double estimate() { return successes / (double) trials; }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        Alternative alternative = switch (opts.getOrDefault("alternative", "two.sided")) {
            case "two.sided" -> Alternative.TWO_SIDED;
            case "less" -> Alternative.LESS;
            case "greater" -> Alternative.GREATER;
            default -> throw new IOException("Use --alternative two.sided, less or greater");
        };
        boolean correct = PhmTables.flag(opts, "correct", true);
        boolean pairwise = PhmTables.flag(opts, "pairwise", false);
        if (!pairwise && opts.containsKey("adjust")) throw new IOException("--adjust requires --pairwise true");
        String method = opts.getOrDefault("adjust", "holm");
        Adjustment adjustment = adjustment(method);
        double level = probability(opts.getOrDefault("conf-level", "0.95"), "--conf-level");
        double single = opts.containsKey("null") ? probability(opts.get("null"), "--null") : Double.NaN;
        var pin = input(opts, "input");
        var tests = read(pin.path(), single);
        pin.check();
        try (var results = output(dir, "results.tsv", "test", "groups", "alternative", "corrected",
                     "statistic", "df", "p", "conf_low", "conf_high", "conf_level");
             var estimates = output(dir, "estimates.tsv", "test", "group", "successes", "trials",
                     "estimate", "null_p");
             var pairs = pairwise ? output(dir, "pairwise.tsv", "test", "group1", "group2",
                     "statistic", "p", "p_adjusted", "adjust") : null) {
            for (var entry : tests.entrySet()) {
                String test = entry.getKey();
                var rows = List.copyOf(entry.getValue().values());
                if (rows.size() != 1 && !Double.isNaN(single))
                    throw new IOException("--null requires a single group in every test. Check " + test);
                if (pairwise && (rows.size() < 2 || !Double.isNaN(rows.get(0).p())))
                    throw new IOException("Pairwise comparisons require at least two groups and no supplied "
                            + "null probabilities. Check " + test);
                analyze(test, rows, alternative, level, correct, results, estimates, warnings);
                if (pairwise) compare(test, rows, alternative, level, correct, method, adjustment, pairs, warnings);
            }
        }
        pin.check();
        manifest.put("input_sha256", pin.sha256());
        manifest.put("tests", tests.size());
        manifest.put("alternative", opts.getOrDefault("alternative", "two.sided"));
        manifest.put("correct", correct);
        manifest.put("conf_level", level);
        manifest.put("pairwise", pairwise);
        if (pairwise) manifest.put("adjust", method);
    }

    private static Map<String,Map<String,Count>> read(Path path, double single) throws IOException {
        Map<String,Map<String,Count>> tests = new LinkedHashMap<>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var table = open(path, format, "group", "successes", "trials")) {
            var columns = table.getHeaderNames();
            if (!Set.of("group", "successes", "trials", "p", "test").containsAll(columns))
                throw new IOException("Use group, successes, trials and optional p and test columns only");
            if (columns.contains("p") && !Double.isNaN(single))
                throw new IOException("Choose either --null or a p column");
            for (var row : table) {
                String test = columns.contains("test") ? label(row, "test") : "overall";
                String group = label(row, "group");
                int trials = positive(field(row, "trials"), "trials at row " + row.getRecordNumber());
                int successes;
                try {
                    successes = Integer.parseInt(field(row, "successes"));
                } catch (NumberFormatException ex) {
                    throw new IOException("Expected integer successes at row " + row.getRecordNumber());
                }
                if (successes < 0 || successes > trials)
                    throw new IOException("Use 0 <= successes <= trials at row " + row.getRecordNumber());
                double p = single;
                if (columns.contains("p") && !Set.of("", "NA").contains(row.get("p")))
                    p = probability(row.get("p"), "p at row " + row.getRecordNumber());
                var groups = tests.computeIfAbsent(test, key -> new LinkedHashMap<>());
                if (!groups.isEmpty() && Double.isNaN(groups.values().iterator().next().p()) != Double.isNaN(p))
                    throw new IOException("Supply p for every group or none within test " + test);
                if (groups.putIfAbsent(group, new Count(group, successes, trials, p)) != null)
                    throw new IOException("Repeated group " + group + " in test " + test);
            }
        }
        if (tests.isEmpty()) throw new IOException("Provide at least one group of counts");
        return tests;
    }

    private static String label(CSVRecord row, String name) throws IOException {
        String value = field(row, name);
        if (!value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Remove padding or control characters from " + name + " at row "
                    + row.getRecordNumber());
        return value;
    }

    private static double probability(String value, String name) throws IOException {
        double p = number(value, name);
        if (!(p > 0 && p < 1)) throw new IOException("Use " + name + " strictly between zero and one");
        return p;
    }

    private static void analyze(String test, List<Count> rows, Alternative alternative, double level,
                                boolean correct, TableWriter results, TableWriter estimates,
                                List<String> warnings) throws IOException {
        int k = rows.size();
        int[] x = rows.stream().mapToInt(Count::successes).toArray();
        int[] n = rows.stream().mapToInt(Count::trials).toArray();
        double[] p = Double.isNaN(rows.get(0).p()) ? null : rows.stream().mapToDouble(Count::p).toArray();
        double pooled = k == 1 ? 0.5 : Arrays.stream(x).asLongStream().sum()
                / (double) Arrays.stream(n).asLongStream().sum();
        boolean small = false;
        for (int i = 0; i < k; i++) {
            double expected = p == null ? pooled : p[i];
            small |= sparse(n[i], expected);
            estimates.printRecord(test, rows.get(i).group(), x[i], n[i], rows.get(i).estimate(), expected);
        }
        if (small) warnings.add(test + " has expected counts below 5. Chi-squared approximation may be "
                + "incorrect. Check denominators and consider an exact test.");
        var fit = StatisticalTests.proportion(x, n, p, alternative, level, correct);
        if (fit.alternative() != alternative)
            warnings.add(test + " uses a two.sided omnibus test as in R. A one-sided alternative only "
                    + "applies to a single proportion or a two-group equality comparison.");
        if (Double.isNaN(fit.pValue()))
            warnings.add(test + " has a zero expected cell. Statistic and P are NA. Check whether "
                    + "every observation has the same outcome.");
        var ci = fit.confidenceInterval().orElse(null);
        results.printRecord(test, k, fit.alternative().name().toLowerCase(Locale.ROOT).replace('_', '.'),
                fit.pValueMethod().endsWith("with continuity correction"), cell(fit.statistic()),
                fit.parameters().get("df").intValue(), cell(fit.pValue()), ci == null ? "NA" : ci.lower(),
                ci == null ? "NA" : ci.upper(), ci == null ? "NA" : ci.level());
    }

    private static boolean sparse(int n, double p) {
        return n * p < 5 || n * (1 - p) < 5;
    }

    private static Object cell(double value) { return Double.isNaN(value) ? "NA" : value; }

    private static void compare(String test, List<Count> rows, Alternative alternative, double level,
                                boolean correct, String method, Adjustment adjustment, TableWriter pairs,
                                List<String> warnings) throws IOException {
        int k = rows.size();
        long count = (long) k * (k - 1) / 2;
        if (count > Integer.MAX_VALUE)
            throw new IOException("Too many pairs in " + test + ". Omit --pairwise or reduce the group count");
        double[] stats = new double[(int) count], raw = new double[(int) count];
        int index = 0, small = 0;
        // R fills the lower triangle column-first. Reversing the groups changes a one-sided test.
        for (int j = 0; j < k; j++) for (int i = j + 1; i < k; i++) {
            Count a = rows.get(i), b = rows.get(j);
            double pooled = (a.successes() + (double) b.successes()) / (a.trials() + (double) b.trials());
            if (sparse(a.trials(), pooled) || sparse(b.trials(), pooled)) small++;
            var fit = StatisticalTests.proportion(new int[]{a.successes(), b.successes()},
                    new int[]{a.trials(), b.trials()}, null, alternative, level, correct);
            stats[index] = fit.statistic();
            raw[index++] = fit.pValue();
        }
        if (small > 0) warnings.add(test + " has " + small + " pairwise comparisons with expected counts "
                + "below 5. Chi-squared approximation may be incorrect. Review pairwise.tsv and the counts.");
        // R p.adjust removes missing values before evaluating its default family size.
        double[] logs = Arrays.stream(raw).filter(Double::isFinite).map(Math::log).toArray();
        if (logs.length < raw.length)
            warnings.add(test + " has " + (raw.length - logs.length) + " undefined comparisons. "
                    + "NA pairs are excluded from adjustment. Check for zero expected cells.");
        double[] adjusted = adjustment == null || logs.length < 2 ? null
                : FumaGeneSetEnrichment.adjustLog(logs, adjustment, Long.MAX_VALUE);
        int valid = 0;
        index = 0;
        for (int j = 0; j < k; j++) for (int i = j + 1; i < k; i++) {
            double p = raw[index];
            double q = adjusted == null || Double.isNaN(p) ? p : Math.exp(adjusted[valid++]);
            pairs.printRecord(test, rows.get(i).group(), rows.get(j).group(), cell(stats[index++]),
                    cell(p), cell(q), method);
        }
    }

    private static Adjustment adjustment(String method) throws IOException {
        return switch (method) {
            case "none" -> null;
            case "BH", "fdr" -> Adjustment.BH;
            case "BY" -> Adjustment.BY;
            case "bonferroni" -> Adjustment.BONFERRONI;
            case "holm" -> Adjustment.HOLM;
            case "hochberg" -> Adjustment.SIMES_HOCHBERG;
            case "hommel" -> Adjustment.HOMMEL;
            default -> throw new IOException("Unknown --adjust method " + method + ". See r-stats --help");
        };
    }
}

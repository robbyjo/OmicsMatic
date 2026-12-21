/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Compare observed-scale LDSC estimates with supplied independent GWAS lead counts. */
final class LdscLeads {
    private LdscLeads() {}

    static final Set<String> OPTIONS = Set.of("input", "out", "bars");
    static final String HELP = """
            ldsc-tools h2-leads --input TABLE.tsv[.gz] --bars se|ci95 --out NEW
              Supply study, trait, n_independent_leads, h2_obs, h2_obs_se and group for one study.
              Choose se for +/-1 SE or ci95 for normal 95% intervals. Read WARNINGS.md first.
              The unweighted trend describes the supplied traits. No GWAS clumping or LDSC fit is run.
            """;
    private static final List<String> REQUIRED = List.of(
            "study", "trait", "n_independent_leads", "h2_obs", "h2_obs_se", "group");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final double Z95 = 1.959963984540054;

    record Point(String trait, String group, int leads, double h2, double se) {
        double lower(String bars) { return h2 - (bars.equals("se") ? se : Z95 * se); }
        double upper(String bars) { return h2 + (bars.equals("se") ? se : Z95 * se); }
    }

    record Band(double leads, double fit, double lower, double upper) {}

    private static String field(CSVRecord row, String name) throws IOException {
        String s = PhmTables.field(row, name);
        if (s.equals(".") || s.equals("NA") || !s.equals(s.strip())
                || s.codePoints().anyMatch(c -> Character.isISOControl(c) || c == 0xfffe || c == 0xffff))
            throw new IOException("Missing, padded or invalid " + name + " at row " + row.getRecordNumber());
        return s;
    }

    private static String decimal(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (!DECIMAL.matcher(s).matches())
            throw new IOException("Expected a decimal " + name + " at row " + row.getRecordNumber());
        return s;
    }

    private static double number(CSVRecord row, String name) throws IOException {
        String s = decimal(row, name);
        double value = PhmTables.number(s, name + " at row " + row.getRecordNumber());
        if (value == 0 && new BigDecimal(s).signum() != 0)
            throw new IOException("Underflow in " + name + " at row " + row.getRecordNumber());
        return value;
    }

    private static int count(CSVRecord row) throws IOException {
        try {
            int n = new BigDecimal(decimal(row, "n_independent_leads")).intValueExact();
            if (n >= 0) return n;
        } catch (ArithmeticException | NumberFormatException ignored) {}
        throw new IOException("Expected nonnegative integer n_independent_leads at row " + row.getRecordNumber());
    }

    private static double sq(double x) { return x * x; }
    private static double checked(double x) throws IOException {
        if (!Double.isFinite(x)) throw new IOException("Numeric overflow. Check estimate and standard error scales");
        return x;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String bars = FollowupSupport.required(opts, "bars");
        if (!Set.of("se", "ci95").contains(bars)) throw new IOException("Choose --bars se or ci95");
        var input = PhmTables.input(opts, "input");
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        String study = null;
        var seen = new HashSet<String>();
        var groups = new LinkedHashMap<String,DoubleSummaryStatistics>();
        var points = new ArrayList<Point>();
        try (var reader = FollowupSupport.textReader(input.path()); var table = format.parse(reader)) {
            var header = table.getHeaderNames();
            if (!header.containsAll(REQUIRED) || new HashSet<>(header).size() != header.size()
                    || header.stream().anyMatch(String::isBlank))
                throw new IOException("Supply unique headers including " + REQUIRED);
            for (CSVRecord row : table) {
                String source = field(row, "study"), trait = field(row, "trait"), group = field(row, "group");
                if (study == null) study = source;
                if (!study.equals(source)) throw new IOException("Split the input into separate studies before fitting");
                if (!seen.add(trait)) throw new IOException("Duplicate trait " + trait + ". Supply one estimate per trait");
                var p = new Point(trait, group, count(row), number(row, "h2_obs"), number(row, "h2_obs_se"));
                if (p.se < 0) throw new IOException("Negative h2_obs_se for " + trait);
                checked(p.lower("ci95"));
                checked(p.upper("ci95"));
                points.add(p);
                groups.computeIfAbsent(group, k -> new DoubleSummaryStatistics()).accept(p.h2);
            }
        }
        input.check();
        int n = points.size();
        if (n < 3) throw new IOException("Supply at least three distinct traits for the fitted trend");
        var x = points.stream().mapToInt(Point::leads).summaryStatistics();
        var y = points.stream().mapToDouble(Point::h2).summaryStatistics();
        if (x.getMin() == x.getMax() || y.getMin() == y.getMax())
            throw new IOException("Both independent lead counts and h2_obs must vary across traits");
        double mx = x.getAverage(), my = y.getAverage();
        double xx = checked(points.stream().mapToDouble(p -> sq(p.leads - mx)).sum());
        double yy = checked(points.stream().mapToDouble(p -> sq(p.h2 - my)).sum());
        double xy = checked(points.stream().mapToDouble(p -> (p.leads - mx) * (p.h2 - my)).sum());
        if (yy == 0) throw new IOException("Insufficient numeric precision for the spread of h2_obs");
        double slope = checked(xy / xx), intercept = checked(my - slope * mx);
        double r = checked(xy / Math.sqrt(xx) / Math.sqrt(yy));
        if (Math.abs(r) > 1 && Math.abs(r) < 1 + 8 * Math.ulp(1.0)) r = Math.copySign(1, r);
        if (Math.abs(r) > 1) throw new IOException("Invalid correlation. Check numeric precision");
        double rss = checked(points.stream().mapToDouble(p -> sq((p.h2 - my) - slope * (p.leads - mx))).sum());
        double sigma = Math.sqrt(rss / (n - 2));
        double t = checked(jdistlib.T.quantile(0.975, n - 2, true, false));
        var curve = new ArrayList<Band>();
        for (int i = 0; i < 80; i++) {
            double count = x.getMin() + (x.getMax() - x.getMin()) * (i / 79.0);
            double fit = my + slope * (count - mx);
            double margin = t * sigma * Math.sqrt(1.0 / n + sq(count - mx) / xx);
            curve.add(new Band(count, fit, checked(fit - margin), checked(fit + margin)));
        }

        warnings.add("Traits can be correlated. The unweighted OLS line and its 95% mean band assume independent "
                + "residuals with constant variance for interval calculation. Use them descriptively. "
                + "Check population, lead definition and trait selection before comparing studies.");
        warnings.add("Point bars show " + (bars.equals("se") ? "one standard error" : "normal 95% intervals")
                + ". Both intervals are in points.tsv. Confirm the count source. R042 Table S3 and Supplementary "
                + "Figure 1 differ, and the figure title and caption disagree about the bars.");
        if (y.getMin() < 0 || y.getMax() > 1)
            warnings.add("Estimates outside [0,1] are retained. Check the input scale and LDSC diagnostics.");
        if (points.stream().anyMatch(p -> p.se == 0))
            warnings.add("Zero standard errors produce zero-width bars. Check the supplied precision.");

        try (var result = output(dir, "points.tsv", "study", "trait", "group", "n_independent_leads",
                "h2_obs", "h2_obs_se", "lower_se", "upper_se", "lower_95", "upper_95", "fitted", "residual");
             var summary = output(dir, "summary.tsv", "study", "traits", "groups", "intercept", "slope",
                "pearson_r", "r_squared", "residual_se", "slope_se", "intercept_se", "bars");
             var grid = output(dir, "curve.tsv", "n_independent_leads", "fitted", "lower_95", "upper_95");
             var means = output(dir, "groups.tsv", "group", "traits", "mean_h2")) {
            for (Point p : points) {
                double fit = my + slope * (p.leads - mx);
                result.printRecord(study, p.trait, p.group, p.leads, p.h2, p.se, p.lower("se"), p.upper("se"),
                        p.lower("ci95"), p.upper("ci95"), fit, p.h2 - fit);
            }
            for (Band b : curve) grid.printRecord(b.leads, b.fit, b.lower, b.upper);
            for (var e : groups.entrySet())
                means.printRecord(e.getKey(), e.getValue().getCount(), checked(e.getValue().getAverage()));
            summary.printRecord(study, n, groups.size(), intercept, slope, r, r*r, sigma, sigma / Math.sqrt(xx),
                    checked(sigma * Math.sqrt(1.0 / n + sq(mx) / xx)), bars);
        }
        LdscLeadPlot.write(dir.resolve("plot.svg"), study, bars, points, curve, r*r);
        manifest.put("input_sha256", input.sha256());
        manifest.put("study", study);
        manifest.put("traits", n);
        manifest.put("groups", groups.size());
        manifest.put("point_bars", bars);
        manifest.put("fit", "OLS of h2_obs on n_independent_leads with intercept, unweighted");
        manifest.put("band", "95% pointwise Student t confidence interval for the fitted mean");
        manifest.put("residual_df", n - 2);
    }
}

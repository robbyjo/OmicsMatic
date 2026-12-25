/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.RCorrelation;
import org.jlinalg.stats.RCorrelation.Inference;

/** Apply one predeclared correlation test to paired observations within each group. */
final class RStatsCorrelation {
    private RStatsCorrelation() {}
    static final Set<String> OPTIONS = Set.of("input","x","y","group","screen-id","method","exact",
            "alternative","confidence","out");
    static final String HELP = """
            r-stats cor --input TABLE.tsv[.gz] --x A --y B --method pearson|spearman [--group COLUMN] --out NEW
              Replace --y and --group with --screen-id SAMPLE to compare A with every value column,
              including A. Each row must have a unique sample ID.
              Native paired tests, dropping NA, NaN or blank pairs before ranking. Use --alternative
              two.sided|less|greater. Pearson accepts --confidence 0.95. Spearman accepts --exact
              auto|true|false. Use false for P087. Auto and true follow R's sample-size and tie rules.
              Inspect correlations.tsv and WARNINGS.md for omitted rows and undefined estimates.
            """;

    private static final class Pairs {
        int count, omitted;
        double[] x = new double[16], y = new double[16];
        void add(double a, double b) {
            if (Double.isNaN(a) || Double.isNaN(b)) { omitted++; return; }
            if (count == x.length) {
                x = Arrays.copyOf(x, count * 2);
                y = Arrays.copyOf(y, count * 2);
            }
            x[count] = a;
            y[count++] = b;
        }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String method = FollowupSupport.required(opts, "method");
        boolean rank = switch (method) {
            case "spearman" -> true;
            case "pearson" -> false;
            default -> throw new IOException("Choose pearson or spearman");
        };
        String alt = opts.getOrDefault("alternative", "two.sided");
        Alternative alternative = switch (alt) {
            case "two.sided" -> Alternative.TWO_SIDED;
            case "less" -> Alternative.LESS;
            case "greater" -> Alternative.GREATER;
            default -> throw new IOException("Choose two.sided, less or greater");
        };
        if (opts.containsKey(rank ? "confidence" : "exact"))
            throw new IOException("Use --exact only for Spearman and --confidence only for Pearson");
        String mode = opts.getOrDefault("exact", "auto");
        if (!Set.of("auto","true","false").contains(mode)) throw new IOException("Choose --exact auto, true or false");
        boolean exact = !mode.equals("false");
        double confidence = AnalysisFileSupport.number(opts.getOrDefault("confidence", "0.95"), "confidence");
        String x = FollowupSupport.required(opts, "x");
        boolean screen = opts.containsKey("screen-id");
        if (screen && (opts.containsKey("y") || opts.containsKey("group")))
            throw new IOException("For a matrix use --screen-id in place of --y and --group");
        String y = FollowupSupport.required(opts, screen ? "screen-id" : "y");
        if (screen && y.equals(x)) throw new IOException("Specify a distinct sample identifier column");
        String group = opts.containsKey("group") ? FollowupSupport.required(opts,"group") : null;
        if (x.equals(group) || y.equals(group)) throw new IOException("Use a separate grouping column");
        var input = AnalysisFileSupport.input(opts, "input");
        var groups = new LinkedHashMap<String,Pairs>();
        String[] columns = group == null ? new String[]{x,y} : new String[]{x,y,group};
        try (var table = AnalysisFileSupport.open(input.path(), columns)) {
            var samples = new HashSet<String>();
            if (screen) {
                for (String name : table.getHeaderNames()) {
                    if (name.isBlank()) throw new IOException("Supply nonblank column names");
                    if (!name.equals(y)) groups.put(name,new Pairs());
                }
            }
            int rows = 0;
            for (var row : table) {
                rows++;
                if (!row.isConsistent()) throw new IOException("Inconsistent column count at row " + row.getRecordNumber());
                double a = value(row.get(x),x);
                if (screen) {
                    if (!samples.add(AnalysisFileSupport.field(row,y)))
                        throw new IOException("Duplicate sample identifier at row " + row.getRecordNumber());
                    for (var column : groups.entrySet()) {
                        String name = column.getKey();
                        column.getValue().add(a, value(row.get(name),name));
                    }
                } else {
                    String key = group == null ? "all" : AnalysisFileSupport.field(row,group);
                    groups.computeIfAbsent(key, k -> new Pairs()).add(a, value(row.get(y),y));
                }
            }
            if (rows == 0) throw new IOException("Supply paired observations");
        }
        input.check();
        int omitted = 0, fallback = 0, undefined = 0;
        try (var writer = VariantScoreAnalysis.output(dir,"correlations.tsv","group","method","alternative",
                "n","omitted","estimate","statistic","p","lower","upper","inference","ties")) {
            for (var entry : groups.entrySet()) {
                Pairs pairs = entry.getValue();
                double[] a = Arrays.copyOf(pairs.x,pairs.count), b = Arrays.copyOf(pairs.y,pairs.count);
                RCorrelation.Result fit;
                try {
                    fit = rank ? RCorrelation.spearman(a,b,alternative,exact)
                               : RCorrelation.pearson(a,b,alternative,confidence);
                } catch (IllegalArgumentException e) {
                    throw new IOException("Group " + entry.getKey() + " requires attention. " + e.getMessage(), e);
                }
                if (fit.inference() == Inference.SPEARMAN_T && fit.ties() && exact) fallback++;
                if (Double.isNaN(fit.p())) undefined++;
                omitted += pairs.omitted;
                writer.printRecord(entry.getKey(),method,alt,fit.n(),pairs.omitted,show(fit.estimate()),
                        show(fit.statistic()),show(fit.p()),show(fit.lower()),show(fit.upper()),fit.inference(),
                        rank ? Boolean.toString(fit.ties()) : "NA");
            }
        }
        if (omitted > 0) warnings.add("Omitted " + omitted + " incomplete pairs. Check n and omitted for each group.");
        if (fallback > 0) warnings.add("Used the t approximation for " + fallback
                + " groups with ties. Review inference before interpreting Spearman P values.");
        if (undefined > 0) warnings.add("Undefined P values in " + undefined
                + " groups. Check CONSTANT for zero variation or NO_DF for two observations. Do not treat NA as zero.");
        manifest.put("input_sha256", input.sha256());
        manifest.put("groups", groups.size());
        manifest.put("method", method);
        manifest.put("alternative", alt);
        manifest.put("x", x);
        manifest.put(screen ? "screen_id" : "y", y);
        if (group != null) manifest.put("group", group);
        if (rank) manifest.put("exact", mode);
        else manifest.put("confidence", confidence);
        manifest.put("omitted_pairs", omitted);
        manifest.put("tie_fallbacks", fallback);
        manifest.put("undefined_p_values", undefined);
    }

    private static double value(String raw, String column) throws IOException {
        String s = raw.strip();
        if (s.isEmpty() || s.equals("NA") || s.equals("NaN")) return Double.NaN;
        return AnalysisFileSupport.number(s, column);
    }

    private static String show(double v) {
        if (Double.isNaN(v)) return "NA";
        if (Double.isInfinite(v)) return v > 0 ? "Inf" : "-Inf";
        return Double.toString(v);
    }
}

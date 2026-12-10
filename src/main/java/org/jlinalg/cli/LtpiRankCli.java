/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.Locale;
import java.util.Set;
import jdistlib.Normal;

/** The standalone rank_INT utility distributed with LTPI. */
final class LtpiRankCli {
    private static final String HELP = """
            ltpi rank-int --input phenotypes.tsv --column NAME --out NEW
              [--ties stochastic|average] [--constant 0.375]
            The first column is IID. Labels are unique. Empty, NA and NaN are missing.
            Writes scores.tsv in input row order. Stochastic ties use the original NumPy
            permutation with seed 123. Average ties receive the same score.
            """;

    private LtpiRankCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "column", "ties", "constant", "out"));
            return VariantScoreAnalysis.execute("ltpi", "rank-int", opts, out, err, (work, manifest, warnings) -> {
                Path path = Path.of(FollowupSupport.required(opts, "input"));
                String name = FollowupSupport.required(opts, "column");
                var table = DelimitedData.read(path);
                int col = table.column(name);
                if (!table.header().get(0).equals("IID") || col == 0)
                    throw new IOException("Use IID as the first column and select a numeric trait column");
                String tieMode = opts.getOrDefault("ties", "stochastic");
                if (!Set.of("average", "stochastic").contains(tieMode))
                    throw new IOException("Choose stochastic or average for --ties");
                double c = Double.parseDouble(opts.getOrDefault("constant", "0.375"));
                if (!Double.isFinite(c)) throw new IOException("--constant must be finite");
                var ids = new HashSet<String>();
                var values = new double[table.rows().size()];
                int observed = 0;
                for (int i = 0; i < values.length; i++) {
                    String[] row = table.rows().get(i);
                    if (row[0].isBlank() || !ids.add(row[0]))
                        throw new IOException("Empty or duplicate IID at row " + (i + 2));
                    values[i] = readNumber(row[col], i + 2);
                    if (!Double.isNaN(values[i])) observed++;
                }
                double[] scores = transform(values, c, tieMode.equals("stochastic"));
                int undefined = 0;
                try (var result = VariantScoreAnalysis.output(work, "scores.tsv", "IID", "value", "rank_INT")) {
                    for (int i = 0; i < values.length; i++) {
                        if (!Double.isNaN(values[i]) && !Double.isFinite(scores[i])) undefined++;
                        result.printRecord(table.rows().get(i)[0], values[i], scores[i]);
                    }
                }
                if (observed == 0) warnings.add("All trait values are missing. Provide observed values to obtain scores.");
                if (undefined > 0) warnings.add(undefined + " observed values yielded non-finite normal quantiles. Check --constant.");
                manifest.put("input_sha256", FollowupSupport.hash(path));
                manifest.put("column", name);
                manifest.put("observed_values", observed);
                manifest.put("missing_values", values.length - observed);
                manifest.put("ties", tieMode);
                manifest.put("constant", c);
                if (tieMode.equals("stochastic")) manifest.put("numpy_seed", 123);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ltpi rank-int --help.");
            return 2;
        }
    }

    private static double readNumber(String field, int row) throws IOException {
        String s = field.strip();
        return switch (s.toLowerCase(Locale.ROOT)) {
            case "", "nan", "na" -> Double.NaN;
            case "inf", "+inf", "+infinity", "infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> {
                try {
                    yield Double.parseDouble(s);
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid numeric trait value at row " + row);
                }
            }
        };
    }

    static double[] transform(double[] values, double constant, boolean stochastic) throws IOException {
        var order = new ArrayList<Integer>();
        for (int i = 0; i < values.length; i++) if (!Double.isNaN(values[i])) order.add(i);
        double[] scores = new double[values.length];
        Arrays.fill(scores, Double.NaN);
        if (order.isEmpty()) return scores;
        double denominator = order.size() - 2 * constant + 1;
        if (denominator == 0) throw new IOException("The chosen constant gives a zero plotting-position denominator");
        if (stochastic) {
            var random = new SpageRandomState(123);
            for (int i = order.size() - 1; i > 0; i--)
                Collections.swap(order, i, random.below(i + 1));
        }
        // The stable sort preserves the seeded order of tied observations, including signed zero.
        order.sort(Comparator.comparingDouble(i -> values[i] == 0 ? 0 : values[i]));
        for (int first = 0; first < order.size();) {
            int end = first + 1;
            while (end < order.size() && values[order.get(first)] == values[order.get(end)]) end++;
            for (int i = first; i < end; i++) {
                double rank = stochastic ? i + 1 : (first + 1.0 + end) / 2;
                scores[order.get(i)] = Normal.quantile((rank - constant) / denominator, 0, 1, true, false);
            }
            first = end;
        }
        return scores;
    }
}

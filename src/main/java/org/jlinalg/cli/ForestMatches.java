/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;
import jdistlib.Binomial;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** One-sided enrichment of matches among prepared counts, with one BH family per table. */
final class ForestMatches {
    private ForestMatches() {}

    private record Test(String id, int trials, int matches, double probability, double p, double logP) {}

    static void evaluate(Path input, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var tests = new ArrayList<Test>();
        var ids = new HashSet<String>();
        int underflows = 0;
        try (var table = open(input, "id", "trials", "matches", "probability")) {
            if (!table.getHeaderNames().equals(List.of("id", "trials", "matches", "probability")))
                throw new IOException("Use exactly id, trials, matches, probability in that order");
            for (var row : table) {
                String id = field(row, "id");
                if (!ids.add(id)) throw new IOException("Duplicate id at row " + row.getRecordNumber());
                int trials = positive(field(row, "trials"), "trials at row " + row.getRecordNumber());
                int matches;
                try {
                    matches = Integer.parseInt(field(row, "matches"));
                } catch (NumberFormatException ex) {
                    throw new IOException("Expected integer matches at row " + row.getRecordNumber(), ex);
                }
                if (matches < 0 || matches > trials)
                    throw new IOException("Expected matches between 0 and trials at row " + row.getRecordNumber());
                double probability = probability(field(row, "probability"), row.getRecordNumber());
                // The upper-tail API is exclusive. Subtract one to include the observed count.
                double p = matches == 0 || probability == 1 ? 1 : probability == 0 ? 0
                        : Binomial.cumulative(matches - 1, trials, probability, false, false);
                if (!(p >= 0 && p <= 1)) throw new IOException("Unresolved binomial tail at row " + row.getRecordNumber());
                double logP = Math.log(p);
                if (p < Double.MIN_NORMAL && probability > 0) {
                    logP = matches == trials ? trials * Math.log(probability)
                            : Binomial.cumulative(matches - 1, trials, probability, false, true);
                    if (!Double.isFinite(logP) || logP > 0)
                        throw new IOException("Unresolved log binomial tail at row " + row.getRecordNumber());
                    if (p == 0) underflows++;
                }
                tests.add(new Test(id, trials, matches, probability, p, logP));
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        }
        if (tests.isEmpty()) throw new IOException("Supply at least one row of match counts");
        double[] adjusted = adjust(tests);
        try (var out = output(dir, "matches.tsv", "id", "trials", "matches", "probability", "p", "adjusted")) {
            for (int i = 0; i < tests.size(); i++) {
                Test t = tests.get(i);
                out.printRecord(t.id(), t.trials(), t.matches(), t.probability(), t.p(), adjusted[i]);
            }
        }
        meta.put("input_rows", tests.size());
        meta.put("alternative", "greater");
        meta.put("adjustment", "Benjamini-Hochberg");
        meta.put("family_size", tests.size());
        if (underflows > 0)
            warnings.add(underflows + " positive binomial tails underflowed to zero. Use higher precision "
                    + "to interpret extremely small probabilities. Adjustment used log tails for these rows.");
    }

    private static double probability(String text, long row) throws IOException {
        try {
            BigDecimal exact = new BigDecimal(text);
            if (exact.signum() < 0 || exact.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("Expected probability in [0,1] at row " + row);
            double p = exact.doubleValue();
            if ((p == 0 && exact.signum() != 0) || (p == 1 && exact.compareTo(BigDecimal.ONE) != 0))
                throw new IOException("Probability rounds to an endpoint in double precision at row " + row);
            return p;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a decimal probability at row " + row, ex);
        }
    }

    private static double[] adjust(List<Test> tests) {
        int n = tests.size();
        Integer[] order = IntStream.range(0, n).boxed().toArray(Integer[]::new);
        Arrays.sort(order, Comparator.<Integer>comparingDouble(i -> tests.get(i).p())
                .thenComparingDouble(i -> tests.get(i).logP()));
        double[] adjusted = new double[n];
        double minimum = 1;
        // The reverse cumulative minimum includes the highest rank of each tie.
        for (int rank = n; rank > 0; rank--) {
            int i = order[rank - 1];
            Test t = tests.get(i);
            double factor = (double) n / rank;
            double scaled = t.p() < Double.MIN_NORMAL
                    ? Math.exp(t.logP() + Math.log(factor)) : t.p() * factor;
            minimum = Math.min(minimum, scaled);
            adjusted[i] = minimum;
        }
        return adjusted;
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Binomial;
import org.jlinalg.network.NetworkAnalysis;

/** Score one complete FitHiChIP family after regression expectations have been fitted. */
final class FitHiChIPExpected {
    static final String HELP = """
            fit-hichip score-expected --interactions FILE --out NEW [--trials N]
              Supply one complete modeled family with BEDPE anchors, observed count in column 7,
              and a named exp_cc_Bias column. Writes binomial probability, mass, inclusive P
              and BH Q in scored.tsv. --trials supplies the exact historical trial total.
              --stored-probability true with --trials uses published p_Bias values.
            """;

    private FitHiChIPExpected() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("interactions", "trials", "stored-probability", "out"));
            return VariantScoreAnalysis.execute("fit-hichip", "score-expected", options, out, err,
                    (products, manifest, warnings) -> {
                        Path input = Path.of(FollowupSupport.required(options, "interactions"));
                        String hash = FollowupSupport.hash(input);
                        score(input, products.resolve("scored.tsv"), options, manifest, warnings);
                        if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Input table changed while scoring");
                        manifest.put("input_sha256", hash);
                    });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See fit-hichip score-expected --help.");
            return 2;
        }
    }

    private static void score(Path input, Path output, Map<String,String> options,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        String[] columns;
        int expCol, storedCol;
        boolean useStored = FollowupSupport.bool(options, "stored-probability", false);
        if (useStored && !options.containsKey("trials"))
            throw new IOException("--stored-probability requires the original integer --trials");
        var summary = new DoubleSummaryStatistics();
        try (var reader = FollowupSupport.textReader(input)) {
            String head = reader.readLine();
            if (head == null) throw new IOException("Empty file; supply the complete fitted interaction table");
            columns = head.strip().split("\\s+");
            expCol = Arrays.asList(columns).indexOf("exp_cc_Bias");
            if (expCol < 7 || expCol != Arrays.asList(columns).lastIndexOf("exp_cc_Bias"))
                throw new IOException("Expected BEDPE, observed count in column 7, and one named exp_cc_Bias column");
            storedCol = Arrays.asList(columns).indexOf("p_Bias");
            if (useStored && (storedCol < 7 || storedCol != Arrays.asList(columns).lastIndexOf("p_Bias")))
                throw new IOException("Expected exactly one p_Bias column for stored probabilities");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = fields(line, columns.length);
                double expected = Double.parseDouble(row[expCol]);
                if (!Double.isFinite(expected) || expected < 0)
                    throw new IOException("Invalid exp_cc_Bias at row " + (summary.getCount() + 1));
                summary.accept(expected);
            }
        }
        int n = Math.toIntExact(summary.getCount());
        if (n == 0) throw new IOException("The modeled interaction family is empty");
        if (summary.getSum() >= (double) Integer.MAX_VALUE + 1 && !options.containsKey("trials"))
            warnings.add("The sum of fitted counts exceeds the R integer limit. Used 2147483647 trials as in the equal-occupancy regression.");
        int trials = options.containsKey("trials")
                ? FollowupSupport.integer(options, "trials", 1, 1, Integer.MAX_VALUE)
                : (int) Math.min(Integer.MAX_VALUE, summary.getSum());
        var probability = new double[n];
        var mass = new double[n];
        var p = new double[n];
        int valid = 0;
        try (var reader = FollowupSupport.textReader(input)) {
            reader.readLine();
            for (int i = 0; i < n; i++) {
                String[] row = fields(reader.readLine(), columns.length);
                long observed = Long.parseLong(row[6]);
                if (observed < 0) throw new IOException("Negative observed contact count at row " + (i + 1));
                double pr = useStored ? storedProbability(row[storedCol]) : Double.parseDouble(row[expCol]) / trials;
                probability[i] = pr;
                if (!Double.isFinite(pr) || pr < 0 || pr > 1) {
                    mass[i] = p[i] = Double.NaN;
                } else {
                    mass[i] = Binomial.density(observed, trials, pr, false);
                    p[i] = mass[i] + Binomial.cumulative(observed, trials, pr, false, false);
                    if (!Double.isFinite(p[i]) || p[i] < 0 || p[i] > 1 + 1e-12)
                        throw new IOException("Unexpected binomial tail at row " + (i + 1));
                    valid++;
                }
            }
            if (reader.readLine() != null) throw new IOException("Input row count changed");
        }
        // R p.adjust drops missing tests and caps adjusted values at one.
        double[] finite = new double[valid];
        int k = 0;
        for (double value : p) if (Double.isFinite(value)) finite[k++] = Math.min(1, value);
        double[] adjusted = valid == 0 ? new double[0] : NetworkAnalysis.bh(finite);
        k = 0;
        try (var reader = FollowupSupport.textReader(input); var writer = Files.newBufferedWriter(output)) {
            reader.readLine();
            writer.write(String.join("\t", Arrays.copyOf(columns, 7)));
            writer.write("\texp_cc_Bias\tp_Bias\tdbinom_Bias\tP-Value_Bias\tQ-Value_Bias\n");
            for (int i = 0; i < n; i++) {
                String[] row = fields(reader.readLine(), columns.length);
                writer.write(String.join("\t", Arrays.copyOf(row, 7)));
                writer.write("\t" + row[expCol] + "\t" + value(probability[i]) + "\t" + value(mass[i])
                        + "\t" + value(p[i]) + "\t" + (Double.isFinite(p[i]) ? value(adjusted[k++]) : "NA") + "\n");
            }
        }
        manifest.put("tested_rows", n);
        manifest.put("finite_tests", valid);
        manifest.put("sum_expected_contacts", summary.getSum());
        manifest.put("binomial_trials", trials);
        manifest.put("trials_override", options.containsKey("trials"));
        manifest.put("stored_p_Bias", useStored);
        if (useStored) warnings.add("Used the supplied p_Bias and original trial total. BH Q values apply to the rows in this input; a chromosome subset can differ from the original genome-wide adjustment.");
        if (valid < n) warnings.add((n - valid) + " rows have undefined binomial tails. Check expected counts and the complete trial total. These rows retain NA.");
    }

    private static double storedProbability(String token) throws IOException {
        if (token.equals("NA") || token.equals("NaN")) return Double.NaN;
        double value = Double.parseDouble(token);
        if (!Double.isFinite(value) || value < 0 || value > 1)
            throw new IOException("Stored p_Bias must be a probability or NA");
        return value;
    }

    private static String[] fields(String line, int n) throws IOException {
        if (line == null) throw new EOFException("Input missing modeled rows on reread");
        String[] fields = line.strip().split("\\s+");
        if (fields.length != n) throw new IOException("Row width differs from the input header");
        return fields;
    }

    private static String value(double x) {
        if (Double.isNaN(x)) return "NA";
        if (Double.isInfinite(x)) return "Inf";
        return Double.toString(x);
    }
}

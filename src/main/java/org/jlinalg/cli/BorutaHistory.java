/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;

/** P168's finite-only medians, with both the original and post-fix Boruta decisions. */
final class BorutaHistory {
    private BorutaHistory() {}

    private static final Set<String> STATES = Set.of("Confirmed", "Tentative", "Rejected");
    private record Decision(String original, String result) {}

    static void accept(Path temp, Path dir, List<String> features, int maxRuns, boolean rough,
                       List<String> warnings) throws IOException {
        int count = features.size();
        if (count == 0 || maxRuns < 1) throw new IOException("Supply predictors and a positive run limit");
        Decision[] decisions = decisions(temp.resolve("decisions.tsv"), count, rough);
        Path source = temp.resolve("history.tsv");
        List<double[]> runs = history(source, decisions, maxRuns);
        int tentative = 0, selected = 0;
        double[] column = new double[runs.size()];
        try (var out = VariantScoreAnalysis.output(dir, "features.tsv", "feature", "original", "final",
                "finite_runs", "median", "selected")) {
            for (int i = 0; i < count; i++) {
                Decision d = decisions[i];
                if (d.original().equals("Tentative")) tentative++;
                boolean keep = d.result().equals("Confirmed");
                if (keep) selected++;
                int n = 0;
                for (double[] row : runs) if (Double.isFinite(row[i])) column[n++] = row[i];
                out.printRecord(features.get(i), d.original(), d.result(), n, median(column, n), keep);
            }
        }
        Files.copy(source, dir.resolve("history.tsv"));
        if (tentative > 0) warnings.add(tentative + (rough
                ? " tentative decisions resolved by TentativeRoughFix. Check original and final in features.tsv."
                : " tentative decisions left unresolved. Review features.tsv before excluding those predictors."));
        if (selected == 0)
            warnings.add("No confirmed predictors. Inspect features.tsv and history.tsv before fitting another model.");
    }

    private static Decision[] decisions(Path file, int count, boolean rough) throws IOException {
        Decision[] decisions = new Decision[count];
        try (var reader = Files.newBufferedReader(file)) {
            if (!"feature\toriginal\tfinal".equals(reader.readLine()))
                throw new IOException("Expected feature, original and final in Boruta decisions");
            for (int i = 0; i < count; i++) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Missing Boruta decision for X" + (i + 1));
                String[] f = line.split("\t", -1);
                if (f.length != 3 || !f[0].equals("X" + (i + 1))
                        || !STATES.contains(f[1]) || !STATES.contains(f[2]))
                    throw new IOException("Invalid or out-of-order Boruta decision for X" + (i + 1));
                boolean fix = rough && f[1].equals("Tentative");
                if (fix ? f[2].equals("Tentative") : !f[1].equals(f[2]))
                    throw new IOException("Unexpected Boruta decision transition for " + f[0]);
                decisions[i] = new Decision(f[1], f[2]);
            }
            if (reader.readLine() != null) throw new IOException("Extra Boruta decision rows");
        }
        return decisions;
    }

    private static List<double[]> history(Path file, Decision[] decisions, int maxRuns) throws IOException {
        int p = decisions.length;
        var header = new StringBuilder("run");
        for (int i = 1; i <= p; i++) header.append("\tX").append(i);
        header.append("\tshadowMax\tshadowMean\tshadowMin");
        var runs = new ArrayList<double[]>();
        boolean[] inactive = new boolean[p];
        try (var reader = Files.newBufferedReader(file)) {
            if (!header.toString().equals(reader.readLine()))
                throw new IOException("Unexpected Boruta history header or feature order");
            String line;
            while ((line = reader.readLine()) != null) {
                int run = runs.size() + 1;
                String[] fields = line.split("\t", -1);
                if (run > maxRuns || fields.length != p + 4 || !fields[0].equals(Integer.toString(run)))
                    throw new IOException("Check Boruta history width, run order and run limit at row " + run);
                double[] values = new double[p];
                for (int i = 0; i < p; i++) {
                    if (fields[i + 1].equals("-Inf")) {
                        if (run == 1 || !decisions[i].original().equals("Rejected"))
                            throw new IOException("Unexpected inactive X" + (i + 1) + " at run " + run);
                        inactive[i] = true;
                        values[i] = Double.NEGATIVE_INFINITY;
                    } else {
                        if (inactive[i]) throw new IOException("Inactive X" + (i + 1) + " reappeared at run " + run);
                        values[i] = finite(fields[i + 1], run, i + 2);
                    }
                }
                if (Arrays.stream(values).noneMatch(Double::isFinite))
                    throw new IOException("No active predictor at run " + run);
                double max = finite(fields[p + 1], run, p + 2);
                double mean = finite(fields[p + 2], run, p + 3);
                double min = finite(fields[p + 3], run, p + 4);
                if (max < mean || mean < min) throw new IOException("Invalid shadow summary at run " + run);
                runs.add(values);
            }
        }
        if (runs.isEmpty()) throw new IOException("Empty Boruta importance history");
        return runs;
    }

    private static double finite(String token, int run, int column) throws IOException {
        try {
            double value = Double.parseDouble(token);
            BigDecimal decimal = new BigDecimal(token);
            if (Double.isFinite(value) && (value != 0 || decimal.signum() == 0)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected finite decimal importance at run " + run + ", column " + column);
    }

    private static double median(double[] values, int n) {
        Arrays.sort(values, 0, n);
        int mid = n / 2;
        if ((n & 1) == 1) return values[mid];
        double a = values[mid - 1], b = values[mid], sum = a + b;
        return Double.isFinite(sum) ? sum / 2 : a / 2 + b / 2;
    }
}

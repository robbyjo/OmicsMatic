/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.distribution.NormalDistribution;

/** Long twin records. Derive and transform outcomes once, then select each model's observations. */
final class TwinAceData {
    record Sample(double[][] y, double[][][] x, boolean[] mz, int inputPairs, int incompletePairs,
                  int omittedPairs, int rankedObservations) {}

    private static final Set<String> IDS = Set.of("pair", "twin", "zygosity");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private record Pair(boolean mz, double[][] twins) {}
    private record Derived(String trait, boolean ratio, List<String> inputs) {
        double value(Map<String,Double> raw, long row) throws IOException {
            double result = 0;
            if (ratio) {
                double denominator = raw.get(inputs.get(1));
                if (denominator <= 0)
                    throw new IOException("Nonpositive denominator for " + trait + " at row " + row);
                result = raw.get(inputs.get(0)) / denominator;
            } else {
                for (String input : inputs) {
                    double part = raw.get(input);
                    if (Double.isNaN(part)) return Double.NaN;
                    result += part;
                }
            }
            if (Double.isInfinite(result)) throw new IOException("Overflow in " + trait + " at row " + row);
            return result;
        }
    }

    private final List<String> traits, covariates;
    private final List<Pair> pairs;
    private final int[] ranked;

    private TwinAceData(List<String> traits, List<String> covariates, Collection<Pair> pairs, int[] ranked) {
        this.traits = List.copyOf(traits);
        this.covariates = List.copyOf(covariates);
        this.pairs = List.copyOf(pairs);
        this.ranked = ranked;
    }

    static TwinAceData read(Path input, Path derivedOrNull, List<String> traits, List<String> allCovariates,
                            boolean rank, double offset) throws IOException {
        if (traits.isEmpty()) throw new IOException("Select at least one trait");
        if (rank && !(offset >= 0 && offset < 1)) throw new IOException("Rank offset must be in [0, 1)");
        checkNames(traits, "traits");
        checkNames(allCovariates, "covariates");
        var pairs = new LinkedHashMap<String,Pair>();
        var observations = new ArrayList<double[]>();
        try (var table = AnalysisFileSupport.open(input, "pair", "twin", "zygosity")) {
            var original = new HashSet<>(table.getHeaderNames());
            original.removeAll(IDS);
            var definitions = definitions(derivedOrNull, original);
            var required = new LinkedHashSet<>(allCovariates);
            for (String trait : traits) {
                Derived d = definitions.get(trait);
                if (d == null) required.add(trait);
                else required.addAll(d.inputs());
            }
            for (String column : required)
                if (!original.contains(column)) throw new IOException("Missing original column " + column);
            for (CSVRecord row : table) {
                long n = row.getRecordNumber();
                String id = AnalysisFileSupport.field(row, "pair");
                if (id.equals("NA")) throw new IOException("Missing pair identifier at row " + n);
                int twin = switch (row.get("twin")) {
                    case "1" -> 0;
                    case "2" -> 1;
                    default -> throw new IOException("Expected twin 1 or 2 at row " + n);
                };
                boolean mz = switch (row.get("zygosity")) {
                    case "MZ" -> true;
                    case "DZ" -> false;
                    default -> throw new IOException("Expected zygosity MZ or DZ at row " + n);
                };
                Pair pair = pairs.computeIfAbsent(id, key -> new Pair(mz, new double[2][]));
                if (pair.mz() != mz) throw new IOException("Inconsistent pair zygosity at row " + n);
                if (pair.twins()[twin] != null) throw new IOException("Duplicate pair/twin at row " + n);
                var raw = new HashMap<String,Double>();
                for (String column : required) raw.put(column, measurement(row, column));
                double[] values = new double[traits.size() + allCovariates.size()];
                int i = 0;
                for (String trait : traits) {
                    Derived d = definitions.get(trait);
                    values[i++] = d == null ? raw.get(trait) : d.value(raw, n);
                }
                for (String column : allCovariates) values[i++] = raw.get(column);
                pair.twins()[twin] = values;
                observations.add(values);
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        } catch (IllegalArgumentException ex) {
            throw new IOException("Invalid twin or derived trait table. " + ex.getMessage(), ex);
        }
        if (pairs.isEmpty()) throw new IOException("No twin observations");
        int[] counts = new int[traits.size()];
        if (rank) {
            var normal = new NormalDistribution();
            for (int i = 0; i < traits.size(); i++) counts[i] = transform(observations, i, offset, normal);
        }
        return new TwinAceData(traits, allCovariates, pairs.values(), counts);
    }

    private static void checkNames(List<String> names, String kind) throws IOException {
        var seen = new HashSet<String>();
        for (String name : names)
            if (name.isBlank() || IDS.contains(name) || !seen.add(name))
                throw new IOException("Use distinct non-identifier columns for " + kind);
    }

    private static double measurement(CSVRecord row, String column) throws IOException {
        String text = row.get(column);
        if (text.isBlank() || text.equals("NA")) return Double.NaN;
        if (DECIMAL.matcher(text).matches()) {
            double x = Double.parseDouble(text);
            if (Double.isFinite(x)) return x;
        }
        throw new IOException("Expected finite " + column + ", NA or blank at row " + row.getRecordNumber());
    }

    private static Map<String,Derived> definitions(Path path, Set<String> original) throws IOException {
        if (path == null) return Map.of();
        var result = new HashMap<String,Derived>();
        try (var table = AnalysisFileSupport.open(path, "trait", "operation", "inputs")) {
            if (!table.getHeaderNames().equals(List.of("trait", "operation", "inputs")))
                throw new IOException("Use the derived table header trait, operation, inputs in that order");
            for (var row : table) {
                String trait = AnalysisFileSupport.field(row, "trait");
                if (IDS.contains(trait) || original.contains(trait) || result.containsKey(trait))
                    throw new IOException("Duplicate or reserved derived trait " + trait);
                boolean ratio = switch (row.get("operation")) {
                    case "sum" -> false;
                    case "ratio" -> true;
                    default -> throw new IOException("Choose sum or ratio for " + trait);
                };
                var inputs = Arrays.stream(row.get("inputs").split(",", -1)).map(String::strip).toList();
                if (inputs.size() < 2 || (ratio && inputs.size() != 2)
                        || new HashSet<>(inputs).size() != inputs.size() || !original.containsAll(inputs))
                    throw new IOException("Use distinct original columns for " + trait
                            + (ratio ? " (numerator,denominator)" : " (at least two)"));
                result.put(trait, new Derived(trait, ratio, inputs));
            }
        }
        return result;
    }

    private static int transform(List<double[]> rows, int column, double offset, NormalDistribution normal)
            throws IOException {
        var observed = new ArrayList<double[]>();
        for (double[] row : rows) if (!Double.isNaN(row[column])) observed.add(row);
        observed.sort(Comparator.comparingDouble(row -> row[column]));
        int n = observed.size();
        for (int i = 0, end; i < n; i = end) {
            end = i + 1;
            while (end < n && observed.get(end)[column] == observed.get(i)[column]) end++;
            double averageRank = (i + 1.0 + end) / 2;
            double p = (averageRank - offset) / (n + 1.0 - 2 * offset);
            if (!(p > 0 && p < 1)) throw new IOException("Rank probability outside (0,1). Check the offset");
            double value = normal.inverseCumulativeProbability(p);
            for (int j = i; j < end; j++) observed.get(j)[column] = value;
        }
        return n;
    }

    Sample sample(String trait, List<String> selected, boolean fiml) throws IOException {
        int outcome = traits.indexOf(trait);
        if (outcome < 0) throw new IOException("Unknown trait " + trait);
        checkNames(selected, "covariates");
        int[] columns = new int[selected.size()];
        for (int i = 0; i < columns.length; i++) {
            int j = covariates.indexOf(selected.get(i));
            if (j < 0) throw new IOException("Unknown covariate " + selected.get(i));
            columns[i] = traits.size() + j;
        }
        double[][] y = new double[pairs.size()][];
        double[][][] x = new double[pairs.size()][][];
        boolean[] mz = new boolean[pairs.size()];
        int kept = 0, incomplete = 0, completeMz = 0, completeDz = 0;
        for (Pair pair : pairs) {
            double[] outcomes = {Double.NaN, Double.NaN};
            double[][] design = new double[2][columns.length + 1];
            int available = 0;
            for (int t = 0; t < 2; t++) {
                design[t][0] = 1;
                double[] row = pair.twins()[t];
                if (row == null || Double.isNaN(row[outcome])) continue;
                boolean valid = true;
                for (int column : columns) if (Double.isNaN(row[column])) valid = false;
                if (!valid) continue;
                outcomes[t] = row[outcome];
                for (int j = 0; j < columns.length; j++) design[t][j + 1] = row[columns[j]];
                available++;
            }
            if (available < 2) {
                incomplete++;
                if (!fiml || available == 0) continue;
            } else if (pair.mz()) completeMz++;
            else completeDz++;
            y[kept] = outcomes;
            x[kept] = design;
            mz[kept++] = pair.mz();
        }
        if (completeMz == 0 || completeDz == 0)
            throw new IOException("Require at least one complete MZ and one complete DZ pair for " + trait);
        return new Sample(Arrays.copyOf(y, kept), Arrays.copyOf(x, kept), Arrays.copyOf(mz, kept),
                pairs.size(), incomplete, pairs.size() - kept, ranked[outcome]);
    }
}

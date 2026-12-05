/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Align sample identifiers, score columns, and set-specific conditioning designs. */
final class SeakData {
    private SeakData() {}

    record Cohort(Map<String,Integer> positions, double[] y, double[][] x) {}
    record Feature(String id, double weight) {}

    private static final class Table implements AutoCloseable {
        final Path path;
        final List<String> header;
        final BufferedReader reader;
        long number = 1;

        Table(Path path) throws IOException {
            this.path = path;
            reader = FollowupSupport.textReader(path);
            try {
                String line = reader.readLine();
                if (line == null) throw new IOException("Empty input: " + path);
                header = DelimitedData.parse(line, '\t', number, path);
                if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size() != header.size())
                    throw new IOException("Supply distinct, nonempty column names in " + path);
            } catch (IOException | RuntimeException e) {
                reader.close();
                throw e;
            }
        }
        List<String> next() throws IOException {
            for (String line; (line = reader.readLine()) != null;) {
                number++;
                if (line.isEmpty()) continue;
                List<String> row = DelimitedData.parse(line, '\t', number, path);
                if (row.size() != header.size()) throw new IOException("Wrong field count in " + path + " row " + number);
                return row;
            }
            return null;
        }
        int column(String name) throws IOException {
            int i = header.indexOf(name);
            if (i < 0) throw new IOException("Missing column " + name + " in " + path);
            return i;
        }
        void requireSampleAxis() throws IOException {
            if (!header.get(0).equals("sample_id")) throw new IOException("First column must be sample_id in " + path);
        }
        public void close() throws IOException { reader.close(); }
    }

    private static double finite(String text, String field) throws IOException {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Supply finite numeric data for " + field + ". Found '" + text + "'.");
    }

    static Cohort cohort(Path samples, String phenotype, List<String> covariates, boolean binary,
                         List<String> warnings) throws IOException {
        var positions = new LinkedHashMap<String,Integer>();
        var outcome = new ArrayList<Double>();
        var design = new ArrayList<double[]>();
        try (Table t = new Table(samples)) {
            t.requireSampleAxis();
            int response = t.column(phenotype);
            if (response == 0 || covariates.contains("sample_id") || covariates.contains(phenotype)
                    || new HashSet<>(covariates).size() != covariates.size())
                throw new IOException("Choose distinct phenotype, sample ID and covariate columns.");
            int[] indices = new int[covariates.size()];
            for (int i = 0; i < indices.length; i++) indices[i] = t.column(covariates.get(i));
            for (List<String> row; (row = t.next()) != null;) {
                String id = row.get(0), value = row.get(response);
                if (id.isBlank() || positions.containsKey(id)) throw new IOException("Empty or repeated sample_id in " + samples + " row " + t.number);
                if (value.equals("NA") || value.equalsIgnoreCase("NaN")) {
                    positions.put(id, -1);
                    continue;
                }
                double y = finite(value, phenotype);
                if (binary && y != 0 && y != 1) throw new IOException("The binary phenotype must use 0 and 1.");
                positions.put(id, outcome.size());
                outcome.add(y);
                double[] x = new double[indices.length];
                for (int i = 0; i < x.length; i++) x[i] = finite(row.get(indices[i]), covariates.get(i));
                design.add(x);
            }
        }
        if (outcome.isEmpty()) throw new IOException("Supply at least one observed phenotype.");
        if (binary && new HashSet<>(outcome).size() != 2) throw new IOException("The binary phenotype must include both cases and controls.");
        int missing = positions.size() - outcome.size();
        if (missing > 0) warnings.add("Excluded " + missing + " samples with missing phenotype. Check the analysis denominator.");
        return new Cohort(positions, outcome.stream().mapToDouble(Double::doubleValue).toArray(), design.toArray(double[][]::new));
    }

    @FunctionalInterface interface Column { double[] get(int column) throws IOException; }

    static final class Matrix {
        final List<String> features;
        final Map<String,Integer> index = new HashMap<>();
        private final Column load;
        private final int samples;

        Matrix(List<String> features, int samples, Column load) {
            this.features = List.copyOf(features); this.samples = samples; this.load = load;
            for (int i = 0; i < features.size(); i++) index.put(features.get(i), i);
        }

        double[][] select(List<Feature> terms, boolean burden) throws IOException {
            double[][] result = new double[samples][burden ? 1 : terms.size()];
            for (int j = 0; j < terms.size(); j++) {
                Feature term = terms.get(j);
                Integer col = index.get(term.id());
                if (col == null) throw new IOException("Missing score feature " + term.id());
                double[] values = load.get(col);
                for (int i = 0; i < samples; i++) {
                    double v = values[i] * term.weight();
                    if (!Double.isFinite(v)) throw new IOException("Nonfinite included score or weighted value in " + term.id());
                    if (burden) result[i][0] += v;
                    else result[i][j] = v;
                }
            }
            return result;
        }
    }

    static Matrix scores(Path file, Cohort cohort) throws IOException {
        try (Table t = new Table(file)) {
            t.requireSampleAxis();
            if (t.header.size() < 2) throw new IOException("Supply one or more feature columns in " + file);
            List<String> names = t.header.subList(1, t.header.size());
            double[][] cols = new double[names.size()][cohort.y().length];
            var seen = new HashSet<String>();
            for (List<String> row; (row = t.next()) != null;) {
                String id = row.get(0);
                Integer i = cohort.positions().get(id);
                if (i == null || !seen.add(id)) throw new IOException("Unknown or duplicate sample_id in " + file + ": " + id);
                if (i >= 0) for (int j = 0; j < names.size(); j++) cols[j][i] = finite(row.get(j + 1), names.get(j));
            }
            if (seen.size() != cohort.positions().size()) throw new IOException("Sample IDs do not match the phenotype table: " + file);
            return new Matrix(names, cohort.y().length, j -> cols[j]);
        }
    }

    static Matrix deepScores(Path dir, Cohort cohort) throws IOException {
        List<String> samples = axis(dir.resolve("samples.tsv"), "sample_id");
        List<String> genes = axis(dir.resolve("genes.tsv"), "gene_id");
        var npy = PopsWorkflowNpy.inspect(dir.resolve("mean-burden.npy"), 65536, Long.MAX_VALUE);
        if (!npy.isLittleEndianContiguousFloat32() || npy.dimensions() != 2 || npy.dimension(0) != samples.size()
                || npy.dimension(1) != genes.size()) throw new IOException("DeepRVAT mean-burden.npy and its sample or gene axis differ.");
        if (samples.size() != cohort.positions().size()) throw new IOException("DeepRVAT and phenotype sample counts differ.");
        int[] use = new int[samples.size()];
        for (int i = 0; i < use.length; i++) {
            Integer position = cohort.positions().get(samples.get(i));
            if (position == null) throw new IOException("Unknown DeepRVAT sample_id: " + samples.get(i));
            use[i] = position;
        }
        // Consecutive singleton gene tests reuse a bounded block of the row-major array.
        Column columns = new Column() {
            final int width = Math.max(1, Math.min(64, 1_000_000 / samples.size()));
            int first = -1;
            double[][] block;
            public double[] get(int column) throws IOException {
                int start = column / width * width;
                if (start != first) {
                    block = npy.columns(start, Math.min(width, genes.size() - start));
                    first = start;
                }
                double[] values = new double[cohort.y().length];
                for (int i = 0; i < use.length; i++) if (use[i] >= 0) values[use[i]] = block[i][column - first];
                return values;
            }
        };
        return new Matrix(genes, cohort.y().length, columns);
    }

    private static List<String> axis(Path file, String field) throws IOException {
        var names = new ArrayList<String>();
        var seen = new HashSet<String>();
        try (Table t = new Table(file)) {
            if (!t.header.equals(List.of(field))) throw new IOException("Expected one column named " + field + " in " + file);
            for (List<String> row; (row = t.next()) != null;) {
                String id = row.get(0);
                if (id.isBlank() || !seen.add(id)) throw new IOException("Empty or duplicate " + field + " in " + file);
                names.add(id);
            }
        }
        if (names.isEmpty()) throw new IOException("Empty " + field + " axis.");
        return names;
    }

    static Map<String,List<Feature>> sets(Path file, Matrix scores, boolean conditioning) throws IOException {
        var groups = new LinkedHashMap<String,List<Feature>>();
        if (file == null) {
            for (String id : scores.features) groups.put(id, List.of(new Feature(id, 1)));
            return groups;
        }
        try (Table t = new Table(file)) {
            boolean weighted = t.header.equals(List.of("set_id","feature_id","weight"));
            if ((!weighted || conditioning) && !t.header.equals(List.of("set_id","feature_id")))
                throw new IOException("Expected set_id and feature_id" + (conditioning ? "." : " with optional weight.") + " File: " + file);
            var membership = new HashMap<String,Set<String>>();
            for (List<String> row; (row = t.next()) != null;) {
                String set = row.get(0), id = row.get(1);
                if (set.isBlank() || !scores.index.containsKey(id)) throw new IOException("Unknown feature or empty set in " + file + " row " + t.number);
                if (!membership.computeIfAbsent(set, k -> new HashSet<>()).add(id)) throw new IOException("Duplicate set/feature pair: " + set + " / " + id);
                double weight = weighted ? finite(row.get(2), "weight") : 1;
                groups.computeIfAbsent(set, k -> new ArrayList<>()).add(new Feature(id, weight));
            }
        }
        if (groups.isEmpty() && !conditioning) throw new IOException("The set map contains no tests.");
        return groups;
    }

    static double[][] append(double[][] x, double[][] conditions) {
        if (conditions == null) return x;
        double[][] out = new double[x.length][];
        for (int i = 0; i < x.length; i++) {
            out[i] = Arrays.copyOf(x[i], x[i].length + conditions[i].length);
            System.arraycopy(conditions[i], 0, out[i], x[i].length, conditions[i].length);
        }
        return out;
    }
}

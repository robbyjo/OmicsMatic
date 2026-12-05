/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Canonical TSV inputs for isoTWAS. Keep only GWAS rows queried by this gene. */
final class IsoTwasInputs {
    record Weight(String snp, String a1, String a2, double weight, double r2) {}
    record Association(String a1, String a2, double z) {}
    record Data(Map<String,List<Weight>> features, Map<String,List<Association>> associations, boolean repeatedKeys) {}
    record Ld(Map<String,Integer> rows, Map<String,Integer> columns, double[][] values) {}

    private IsoTwasInputs() {}

    static Data load(Path model, Path gwas, boolean usePos, String modelA1, String modelA2,
                     String gwasA1, String gwasA2) throws IOException {
        var features = new LinkedHashMap<String,List<Weight>>();
        Set<String> wanted = new HashSet<>();
        try (Rows input = new Rows(model)) {
            int first = input.index(modelA1), second = input.index(modelA2);
            int weight = input.index("Weight"), r2 = input.index("R2"), feature = input.index("Feature");
            Key key = new Key(input, usePos);
            for (String[] row; (row = input.next()) != null;) {
                String snp = key.get(row);
                String id = identifier(row[feature], "Feature");
                features.computeIfAbsent(id, unused -> new ArrayList<>()).add(new Weight(snp, row[first], row[second],
                        numeric(row[weight]), numeric(row[r2])));
                wanted.add(snp);
            }
        }
        if (features.isEmpty()) throw new IOException("Model contains no transcript rows.");
        var associations = new HashMap<String,List<Association>>();
        try (Rows input = new Rows(gwas)) {
            int first = input.index(gwasA1), second = input.index(gwasA2);
            int z = input.names.indexOf("Z");
            int beta = z < 0 ? input.index("Beta") : -1, se = z < 0 ? input.index("SE") : -1;
            Key key = new Key(input, usePos);
            for (String[] row; (row = input.next()) != null;) {
                String snp = key.get(row);
                double score = z >= 0 ? numeric(row[z]) : numeric(row[beta]) / numeric(row[se]);
                if (!wanted.contains(snp)) continue;
                associations.computeIfAbsent(snp, unused -> new ArrayList<>())
                        .add(new Association(row[first], row[second], score));
            }
        }
        boolean repeated = associations.values().stream().anyMatch(list -> list.size() > 1);
        for (List<Weight> weights : features.values()) {
            Set<String> seen = new HashSet<>();
            for (Weight weight : weights) {
                if (associations.containsKey(weight.snp) && !seen.add(weight.snp)) repeated = true;
            }
        }
        return new Data(features, associations, repeated);
    }

    static Ld readLd(Path path) throws IOException {
        try (Rows input = new Rows(path)) {
            if (input.names.size() < 2 || !(input.names.get(0).isEmpty() || input.names.get(0).equals("SNP"))) {
                throw new IOException("LD requires a header beginning with an empty cell or SNP, followed by SNP names.");
            }
            int n = input.names.size() - 1;
            var cols = new HashMap<String,Integer>();
            for (int i = 0; i < n; i++) cols.put(identifier(input.names.get(i + 1), "LD column"), i);
            var labels = new HashMap<String,Integer>();
            double[][] values = new double[n][];
            for (String[] row; (row = input.next()) != null;) {
                int i = labels.size();
                if (i >= n || labels.put(identifier(row[0], "LD row"), i) != null) throw new IOException("Extra or duplicate LD row.");
                double[] valuesRow = new double[n];
                for (int j = 0; j < n; j++) valuesRow[j] = numeric(row[j + 1]);
                values[i] = valuesRow;
            }
            if (!labels.keySet().equals(cols.keySet())) throw new IOException("LD row and column SNP label sets differ.");
            return new Ld(labels, cols, values);
        }
    }

    static boolean missing(String value) { return value.isEmpty() || value.equals("NA"); }

    private static String identifier(String text, String field) throws IOException {
        if (missing(text)) throw new IOException("Missing " + field + ". Supply literal, nonempty identifiers.");
        return text;
    }

    private static double numeric(String s) {
        return switch (s) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(s);
        };
    }

    private record Key(int snp, int chr, int pos) {
        Key(Rows input, boolean position) throws IOException {
            this(position ? -1 : input.index("SNP"), position ? input.index("Chromosome") : -1,
                    position ? input.index("Position") : -1);
        }
        String get(String[] row) throws IOException {
            return snp >= 0 ? identifier(row[snp], "SNP") :
                    identifier(row[chr], "Chromosome") + ":" + identifier(row[pos], "Position");
        }
    }

    static final class Rows implements AutoCloseable {
        final BufferedReader stream;
        final List<String> names;
        final Path source;
        long line = 1;
        Rows(Path path) throws IOException {
            source = path;
            stream = FollowupSupport.textReader(path);
            try {
                String header = stream.readLine();
                if (header == null) throw new IOException("Empty input " + path);
                names = Arrays.asList(header.split("\t", -1));
                if (new HashSet<>(names).size() != names.size()) throw new IOException("Duplicate header in " + path);
            } catch (IOException | RuntimeException ex) {
                stream.close(); throw ex;
            }
        }
        int index(String name) throws IOException {
            int col = names.indexOf(name);
            if (col < 0) throw new IOException("Missing column " + name + " in " + source);
            return col;
        }
        String[] next() throws IOException {
            String text = stream.readLine();
            if (text == null) return null;
            line++;
            String[] row = text.split("\t", -1);
            if (row.length != names.size()) throw new IOException("Invalid column count in " + source + " at line " + line);
            return row;
        }
        public void close() throws IOException { stream.close(); }
    }
}

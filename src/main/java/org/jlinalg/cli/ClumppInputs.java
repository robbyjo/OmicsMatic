/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Matched individual-level membership tables for repeated runs at the same K. */
record ClumppInputs(double[][][] matrices, List<String> runs, List<String> samples, Map<String,String> inputHashes) {
    static ClumppInputs read(Path manifest) throws IOException {
        Path location = manifest.toAbsolutePath().normalize();
        var hashes = new LinkedHashMap<String,String>();
        requireFile(location, "run manifest");
        hashes.put("manifest", FollowupSupport.hash(location));
        var names = new ArrayList<String>();
        var unique = new HashSet<String>();
        var matrices = new ArrayList<double[][]>();
        List<String> reference = List.of();
        try (var reader = FollowupSupport.textReader(location)) {
            String header = reader.readLine();
            if (header != null) header = header.replaceFirst("^\uFEFF", "");
            boolean indexed = "run\tq\tsamples".equals(header);
            if (!indexed && !"run\tq".equals(header)) {
                throw new IOException("Use a tab-delimited manifest with header run, q and optionally samples");
            }
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] row = line.split("\t", -1);
                int index = names.size() + 1;
                if (row.length != (indexed ? 3 : 2) || row[0].isBlank() || !unique.add(row[0])) {
                    throw new IOException("Invalid or repeated run name or wrong number of fields at run " + index);
                }
                Path q = input(location, row[1], "Q matrix", "run_" + index + "_q", hashes);
                double[][] matrix = matrix(q);
                if (indexed) {
                    Path ids = input(location, row[2], "sample IDs", "run_" + index + "_samples", hashes);
                    var positions = samplePositions(ids, matrix.length);
                    if (reference.isEmpty()) reference = List.copyOf(positions.keySet());
                    matrix = matchRows(matrix, reference, positions, row[0]);
                }
                if (!matrices.isEmpty() && (matrix.length != matrices.get(0).length
                        || matrix[0].length != matrices.get(0)[0].length)) {
                    throw new IOException("Use the same individuals and the same number of ancestry components in every run");
                }
                names.add(row[0]);
                matrices.add(matrix);
            }
        }
        if (names.size() < 2) throw new IOException("Supply at least two replicate membership matrices");
        return new ClumppInputs(matrices.toArray(double[][][]::new), List.copyOf(names), reference, hashes);
    }

    private static void requireFile(Path file, String role) throws IOException {
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply the " + role + " at " + file);
    }

    private static Path input(Path manifest, String field, String role, String key, Map<String,String> hashes) throws IOException {
        if (field.isBlank()) throw new IOException("Provide a path for " + role);
        Path file = manifest.getParent().resolve(field).normalize();
        requireFile(file, role);
        hashes.put(key, FollowupSupport.hash(file));
        return file;
    }

    private static double[][] matrix(Path file) throws IOException {
        var rows = new ArrayList<double[]>();
        try (var reader = FollowupSupport.textReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) throw new IOException("Blank coefficient row in " + file.getFileName());
                String[] fields = line.strip().split("\\s+");
                if (!rows.isEmpty() && fields.length != rows.get(0).length) {
                    throw new IOException("Ragged coefficient table at row " + (rows.size() + 1) + " of " + file.getFileName());
                }
                double[] row = new double[fields.length];
                for (int k = 0; k < fields.length; k++) {
                    try {
                        row[k] = Double.parseDouble(fields[k]);
                    } catch (NumberFormatException ex) {
                        throw new IOException("Invalid coefficient at row " + (rows.size() + 1) + " of " + file.getFileName(), ex);
                    }
                    if (!Double.isFinite(row[k]) || row[k] < 0 || row[k] > 1) {
                        throw new IOException("Membership coefficients must be finite and in [0,1] at row " + (rows.size() + 1));
                    }
                }
                rows.add(row);
            }
        }
        if (rows.isEmpty()) throw new IOException("Empty Q matrix at " + file);
        return rows.toArray(double[][]::new);
    }

    private static Map<String,Integer> samplePositions(Path file, int rows) throws IOException {
        var positions = new LinkedHashMap<String,Integer>();
        try (var reader = FollowupSupport.textReader(file)) {
            String id;
            while ((id = reader.readLine()) != null) {
                if (id.isBlank() || id.contains("\t") || positions.putIfAbsent(id, positions.size()) != null) {
                    throw new IOException("Supply one distinct, nonblank sample identifier per line in " + file.getFileName());
                }
            }
        }
        if (positions.size() != rows) throw new IOException("Sample-ID count differs from Q row count in " + file.getFileName());
        return positions;
    }

    private static double[][] matchRows(double[][] matrix, List<String> reference, Map<String,Integer> positions, String name) throws IOException {
        if (reference.size() != matrix.length) throw new IOException("Sample sets differ in run " + name);
        double[][] matched = new double[reference.size()][];
        for (int i = 0; i < matched.length; i++) {
            Integer row = positions.get(reference.get(i));
            if (row == null) throw new IOException("Sample sets differ in run " + name + ". Check all sample-ID lists");
            matched[i] = matrix[row];
        }
        return matched;
    }
}

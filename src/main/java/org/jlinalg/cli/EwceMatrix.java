/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Prepared EWCE specificity data in CTD row order, with explicit gene identifiers. */
record EwceMatrix(String[] cells, Map<String,Integer> indices, double[][] rows) {
    static EwceMatrix read(Path path, Set<String> background) throws IOException {
        try (BufferedReader reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IllegalArgumentException("Empty specificity matrix");
            String[] fields = header.split("\t", -1);
            if (fields.length < 2 || !(fields[0].equals("gene") || fields[0].equals("hgnc_symbol")))
                throw new IllegalArgumentException("Specificity header must begin with gene or hgnc_symbol, followed by cell types");
            String[] cells = Arrays.copyOfRange(fields, 1, fields.length);
            Set<String> names = new HashSet<>();
            for (String cell : cells) {
                if (cell.isBlank() || !names.add(cell)) throw new IllegalArgumentException("Empty or duplicate cell type: " + cell);
            }
            List<double[]> values = new ArrayList<>();
            Map<String,Integer> indices = new LinkedHashMap<>();
            Set<String> allGenes = new HashSet<>();
            String line;
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                String[] row = line.split("\t", -1);
                if (row.length != fields.length || row[0].isBlank() || !allGenes.add(row[0]))
                    throw new IllegalArgumentException("Wrong width, empty gene or duplicate gene at specificity line " + number);
                double[] scores = new double[cells.length];
                for (int c = 0; c < scores.length; c++) {
                    scores[c] = Double.parseDouble(row[c + 1]);
                    if (!Double.isFinite(scores[c]) || scores[c] < 0)
                        throw new IllegalArgumentException("Expected finite nonnegative specificity at line " + number + " for " + cells[c]);
                }
                if (background == null || background.contains(row[0])) {
                    indices.put(row[0], values.size());
                    values.add(scores);
                }
            }
            if (values.isEmpty()) throw new IllegalArgumentException("Specificity matrix and background have no genes in common");
            return new EwceMatrix(cells, indices, values.toArray(double[][]::new));
        }
    }

    static Set<String> genes(Path path) throws IOException {
        Set<String> genes = new LinkedHashSet<>();
        try (BufferedReader reader = FollowupSupport.textReader(path)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.indexOf('\t') >= 0)
                    throw new IllegalArgumentException("Expected one nonempty gene identifier per line in " + path.getFileName());
                genes.add(line);
            }
        }
        if (genes.isEmpty()) throw new IllegalArgumentException("Empty gene list in " + path.getFileName());
        return genes;
    }

    /** EWCE sums the rows whose identifiers occur in the draw, in CTD order. */
    void sums(int[] selected, double[] totals, double[] rounding) {
        Arrays.sort(selected);
        Arrays.fill(totals, 0);
        Arrays.fill(rounding, 0);
        int previous = -1;
        for (int index : selected) {
            if (index == previous) continue;
            previous = index;
            double[] row = rows[index];
            for (int c = 0; c < cells.length; c++) {
                double prior = totals[c], value = row[c], next = prior + value;
                rounding[c] += prior >= value ? (prior - next) + value : (value - next) + prior;
                totals[c] = next;
            }
        }
        for (int c = 0; c < cells.length; c++) totals[c] += rounding[c];
    }
}

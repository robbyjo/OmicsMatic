/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** One human annotation level. Row labels are HGNC symbols and columns retain CTD order. */
record MagmaSpecificityMatrix(List<String> cells, Map<String,Integer> geneRows, double[][] data) {
    static MagmaSpecificityMatrix read(Path path, int maxBin) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty matrix " + path);
            String[] labels = header.split("\t",-1);
            if (labels.length < 2 || !labels[0].equals("hgnc_symbol")) throw new IOException("Expected hgnc_symbol and at least one cell type in " + path);
            List<String> cells = List.copyOf(Arrays.asList(labels).subList(1,labels.length));
            if (cells.stream().anyMatch(String::isBlank)) throw new IOException("Empty cell-type label in " + path);
            var rows = new ArrayList<double[]>();
            var ids = new LinkedHashMap<String,Integer>();
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != labels.length || fields[0].isBlank()) throw new IOException("Invalid gene row in " + path);
                if (ids.putIfAbsent(fields[0],rows.size()) != null) throw new IOException("Duplicate matrix row " + fields[0]);
                double[] row = new double[cells.size()];
                for (int j=0; j<row.length; j++) {
                    double value = Double.parseDouble(fields[j+1]);
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite value for " + fields[0] + " in " + path);
                    if (maxBin > 0 && (value < 0 || value > maxBin || value != Math.rint(value)))
                        throw new IOException("Invalid precomputed bin for " + fields[0] + " in " + path);
                    row[j] = value;
                }
                rows.add(row);
            }
            if (rows.isEmpty()) throw new IOException("Empty gene matrix in " + path);
            return new MagmaSpecificityMatrix(cells, ids, rows.toArray(double[][]::new));
        }
    }

    /** R's default type-7 quantiles, cut(right=TRUE, include.lowest=TRUE) on strictly positive entries. */
    MagmaSpecificityMatrix binned(int bins) {
        double[][] result = new double[data.length][cells.size()];
        for (int j=0; j<cells.size(); j++) {
            double[] positives = new double[data.length];
            int n = 0;
            for (double[] row : data) if (row[j] > 0) positives[n++] = row[j];
            if (n == 0) continue;
            Arrays.sort(positives,0,n);
            double[] breaks = new double[bins+1];
            int unique = 0;
            for (int k=0; k<=bins; k++) {
                // seq(0,1,by=1/bins) multiplies the step, and sets its final entry to one.
                double probability = k == bins ? 1.0 : k * (1.0/bins);
                double index = 1 + (n-1)*probability;
                int lo = (int)Math.floor(index)-1, hi = (int)Math.ceil(index)-1;
                double fraction = index - (lo+1);
                double cut = positives[lo];
                if (lo != hi && cut != positives[hi]) cut = (1-fraction)*cut + fraction*positives[hi];
                if (unique == 0 || breaks[unique-1] != cut) breaks[unique++] = cut;
            }
            for (int i=0; i<data.length; i++) {
                double value = data[i][j];
                if (value <= 0) continue;
                if (unique == 1) {
                    result[i][j] = bins/2;
                } else {
                    int position = Arrays.binarySearch(breaks,0,unique,value);
                    result[i][j] = Math.max(1,position >= 0 ? position : -position-1);
                }
            }
        }
        return new MagmaSpecificityMatrix(cells,geneRows,result);
    }

    void reportSparse(int bins, List<String> warnings) {
        var sparse = new ArrayList<String>();
        for (int j=0; j<cells.size(); j++) {
            var occupied = new HashSet<Integer>();
            for (double[] row : data) if (row[j] != 0) occupied.add((int)row[j]);
            if (occupied.size() < bins) sparse.add(cells.get(j) + " (" + occupied.size() + ")");
        }
        if (!sparse.isEmpty()) warnings.add("Fewer than " + bins + " occupied positive specificity bins in "
                + String.join(", ",sparse) + ". Inspect sparsity and ties in these cell types.");
    }
}

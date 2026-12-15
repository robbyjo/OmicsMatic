/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Sparse rows retain explicitly stored zero entries. Dense rows use null indices. */
interface Drug2CellMatrix extends AutoCloseable {
    interface Rows { void accept(String cell, int[] indices, double[] values) throws IOException; }

    String[] genes();
    boolean float32();
    boolean sparse();
    String location();
    void visit(Rows receiver) throws IOException;
    default double[] geneMeans() throws IOException {
        var sums = new Drug2CellNative.GeneMeans(genes().length, float32(), sparse());
        visit((cell, indices, values) -> {
            if (indices == null) sums.add(values);
            else sums.addSparse(indices, values);
        });
        return sums.finish();
    }
    @Override default void close() throws IOException {}

    final class Tsv implements Drug2CellMatrix {
        private final Path file;
        private final String[] genes;
        private final boolean float32;

        Tsv(Path file, String dtype) throws IOException {
            this.file = file;
            this.float32 = switch (dtype) {
                case "float32" -> true;
                case "float64" -> false;
                default -> throw new IOException("Use --dtype float32 or float64 for TSV expression");
            };
            try (var table = MilopyTable.open(file)) {
                if (table.header.size() < 2 || !table.header.get(0).equals("cell"))
                    throw new IOException("Expression TSV must start with cell and have one or more gene columns");
                genes = table.header.subList(1, table.header.size()).toArray(String[]::new);
            }
        }
        public String[] genes() { return genes; }
        public boolean float32() { return float32; }
        public boolean sparse() { return false; }
        public String location() { return "TSV"; }

        public void visit(Rows receiver) throws IOException {
            var seen = new HashSet<String>();
            try (var table = MilopyTable.open(file)) {
                if (!table.header.get(0).equals("cell") || !table.header.subList(1, table.header.size()).equals(Arrays.asList(genes)))
                    throw new IOException("The expression gene axis changed during scoring");
                for (CSVRecord row; (row = table.next()) != null;) {
                    String cell = MilopyTable.unique(seen, row.get(0), "cell ID");
                    double[] values = new double[genes.length];
                    for (int j = 0; j < values.length; j++) {
                        String s = row.get(j+1);
                        try {
                            double x = switch (s.toLowerCase(Locale.ROOT)) {
                                case "", "na", "nan" -> Double.NaN;
                                case "inf", "+inf" -> Double.POSITIVE_INFINITY;
                                case "-inf" -> Double.NEGATIVE_INFINITY;
                                default -> Double.parseDouble(s);
                            };
                            values[j] = float32 ? (float)x : x;
                        } catch (NumberFormatException ex) {
                            throw new IOException("Invalid expression at cell " + cell + ", gene " + genes[j] + ": " + s, ex);
                        }
                    }
                    receiver.accept(cell, null, values);
                }
            }
        }
    }
}

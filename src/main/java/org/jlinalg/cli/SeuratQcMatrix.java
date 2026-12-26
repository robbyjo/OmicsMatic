/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** One sample at a time. Store only the positive entries of each column, in input order. */
final class SeuratQcMatrix {
    record Gene(String id, String symbol, boolean mt, boolean spike) {}
    final List<Gene> genes = new ArrayList<>();
    final List<Column> cells = new ArrayList<>();
    final String prefix;
    private final Set<String> geneIds = new HashSet<>(), cellIds = new HashSet<>();
    int mtGenes, spikeGenes;

    SeuratQcMatrix(String prefix) {
        this.prefix = prefix;
    }

    static final class Column {
        final String name;
        private int[] rows = new int[16], values = new int[16];
        int size, spikes;
        long total, mitochondrial, spikeCount;

        Column(String name) { this.name = name; }

        // Flatten one retained column without exposing the mutable backing arrays.
        void copyTo(int[] indices, double[] counts, int offset) {
            System.arraycopy(rows, 0, indices, offset, size);
            for (int j = 0; j < size; j++) counts[offset+j] = values[j];
        }

        void append(int row, int count, Gene gene) throws IOException {
            if (size > 0 && row <= rows[size-1]) throw new IOException("Duplicate or unsorted count for " + name);
            if (size == rows.length) {
                rows = Arrays.copyOf(rows, Math.multiplyExact(size, 2));
                values = Arrays.copyOf(values, rows.length);
            }
            rows[size] = row;
            values[size++] = count;
            total += count;
            if (total > 9007199254740991L) throw new IOException("Total outside exact count range for " + name);
            if (gene.mt()) mitochondrial += count;
            if (gene.spike()) {
                spikes++;
                spikeCount += count;
            }
        }
    }

    private static void label(String id) throws IOException {
        if (id.isEmpty() || id.indexOf('\uFEFF') >= 0 || id.indexOf('\uFFFD') >= 0 || id.indexOf('"') >= 0 || id.chars().anyMatch(c -> Character.isWhitespace(c)
                || Character.isSpaceChar(c) || Character.isISOControl(c)))
            throw new IOException("Use nonempty feature and cell labels without spaces, quotes or control characters");
    }

    int addGene(String id, String symbol) throws IOException {
        label(id);
        label(symbol);
        if (!geneIds.add(id)) throw new IOException("Duplicate feature ID " + id);
        boolean mt = symbol.startsWith(prefix), spike = symbol.startsWith("ERCC-");
        if (mt && spike) throw new IOException("Mitochondrial prefix also matched a spike-in. Check --mito-prefix");
        if (mt) mtGenes++;
        if (spike) spikeGenes++;
        genes.add(new Gene(id, symbol, mt, spike));
        return genes.size()-1;
    }

    int addCell(String id) throws IOException {
        label(id);
        if (!cellIds.add(id)) throw new IOException("Duplicate cell " + id);
        cells.add(new Column(id));
        return cells.size()-1;
    }

    void add(int row, int column, int value) throws IOException {
        if (value < 0) throw new IOException("Negative RNA count");
        if (value > 0) cells.get(column).append(row, value, genes.get(row));
    }

    private static String unquote(String text) {
        if (text.length() >= 2 && text.startsWith("\"") && text.endsWith("\""))
            return text.substring(1, text.length()-1);
        return text;
    }

    // R write.table can omit the first column heading. Determine this from the first data row,
    // so a legitimate barcode named "gene" or "feature" is never silently dropped.
    void dense(Pin file) throws IOException {
        try (var reader = FollowupSupport.textReader(file.path())) {
            String header = reader.readLine(), line = reader.readLine();
            if (header == null || line == null) throw new IOException("Expected a header and feature rows");
            String[] fields = header.split("\t", -1);
            int width = (int)line.chars().filter(c -> c == '\t').count();
            int skip = fields.length - width;
            if (width < 1 || skip < 0 || skip > 1 || (skip == 1 &&
                    !Set.of("", "feature", "gene").contains(unquote(fields[0]))))
                throw new IOException("Expected feature or gene then one header per cell, or R column names only");
            for (int i = skip; i < fields.length; i++) addCell(unquote(fields[i]));
            do {
                int tab = line.indexOf('\t');
                if (tab < 1) throw new IOException("Missing feature or counts in row " + (genes.size()+2));
                String symbol = unquote(line.substring(0, tab));
                int row = addGene(symbol, symbol);
                // Parse counts in place. No temporary string or split array per observation.
                for (int col = 0; col < width; col++) {
                    int begin = tab + 1;
                    tab = line.indexOf('\t', begin);
                    if ((tab < 0) != (col == width-1))
                        throw new IOException("Unexpected number of cell counts for " + symbol);
                    int end = tab < 0 ? line.length() : tab;
                    if (end == begin) throw new IOException("Missing count for " + symbol);
                    int count = 0;
                    for (int i=begin; i<end; i++) {
                        int digit = line.charAt(i)-'0';
                        if (digit < 0 || digit > 9 || count > (Integer.MAX_VALUE-digit)/10)
                            throw new IOException("Expected a nonnegative integer count at " + symbol + ", " + cells.get(col).name);
                        count = count*10 + digit;
                    }
                    add(row, col, count);
                }
            } while ((line = reader.readLine()) != null);
        }
    }

    void write(Path path, List<Column> kept, boolean exclude) throws IOException {
        if (kept.isEmpty()) return;
        Files.createDirectory(path);
        int[] map = new int[genes.size()];
        long nnz = 0;
        int n = 0;
        try (var writer = Files.newBufferedWriter(path.resolve("genes.tsv"))) {
            for (int i=0; i<genes.size(); i++) {
                Gene gene = genes.get(i);
                if (exclude && gene.spike()) continue;
                map[i] = ++n;
                writer.write(gene.id() + "\t" + gene.symbol() + "\n");
            }
        }
        for (Column col : kept) nnz += col.size - (exclude ? col.spikes : 0);
        try (var ids = Files.newBufferedWriter(path.resolve("cells.tsv"));
             var writer = Files.newBufferedWriter(path.resolve("matrix.mtx"))) {
            writer.write("%%MatrixMarket matrix coordinate integer general\n% Retained RNA counts\n");
            writer.write(n + " " + kept.size() + " " + nnz + "\n");
            int index = 0;
            for (Column col : kept) {
                ids.write(col.name + "\n");
                index++;
                for (int j=0; j<col.size; j++) {
                    int row = map[col.rows[j]];
                    if (row != 0) writer.write(row + " " + index + " " + col.values[j] + "\n");
                }
            }
        }
    }
}

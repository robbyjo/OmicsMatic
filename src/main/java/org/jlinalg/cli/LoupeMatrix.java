/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** Checks RNA MEX files and writes plain integer counts into the caller's staging directory. */
final class LoupeMatrix {
    private static final String INTEGER = "%%MatrixMarket matrix coordinate integer general";
    private static final String REAL = "%%MatrixMarket matrix coordinate real general";

    private LoupeMatrix() {}

    static List<String> prepare(Path matrix, Path features, Path barcodes, Path dir,
                                Map<String, Object> meta, List<String> warnings) throws IOException {
        Files.createDirectories(dir);
        int genes = copyFeatures(features, dir.resolve("features.tsv"), warnings);
        List<String> cells = copyBarcodes(barcodes, dir.resolve("barcodes.tsv"));
        long[] totals = new long[cells.size()];
        int[] detected = new int[cells.size()];
        int entries = normalize(matrix, dir.resolve("matrix.mtx"), genes, totals, detected);
        int empty = 0;
        long counts = 0;
        try (var out = writer(dir.resolve("cell-totals.tsv"))) {
            out.write("barcode\tcounts\tdetected\n");
            for (int i = 0; i < totals.length; i++) {
                counts = add(counts, totals[i]);
                if (totals[i] == 0) empty++;
                out.write(cells.get(i) + "\t" + totals[i] + "\t" + detected[i] + "\n");
            }
        }
        if (empty > 0)
            warnings.add("Retained " + empty + " cells with zero counts. Review cell-totals.tsv before conversion.");
        meta.put("features", genes);
        meta.put("cells", cells.size());
        meta.put("entries", entries);
        meta.put("counts", counts);
        return cells;
    }

    private static BufferedWriter writer(Path path) throws IOException {
        return Files.newBufferedWriter(path, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
    }

    private static int copyFeatures(Path source, Path target, List<String> warnings) throws IOException {
        var ids = new HashSet<String>();
        var names = new HashSet<String>();
        int width = 0;
        try (var input = VisiumInputs.reader(source); var out = writer(target)) {
            for (String line; (line = input.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                int row = ids.size() + 1;
                if (width == 0) width = fields.length;
                if (fields.length != width || (width != 2 && width != 3))
                    throw new IOException("Use two columns for genes or three for features throughout the file. Check row " + row + ".");
                if (width == 3 && !fields[2].equals("Gene Expression"))
                    throw new IOException("Only Gene Expression features are supported. Check feature row " + row + ".");
                if (!valid(fields[0]) || !valid(fields[1]))
                    throw new IOException("Supply nonempty feature IDs and names without padding, controls or a lone '-' at row " + row + ".");
                if (!ids.add(fields[0])) throw new IOException("Duplicate feature ID at row " + row + ".");
                names.add(fields[1]);
                out.write(fields[0] + "\t" + fields[1] + "\n");
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply a nonempty feature file.");
        if (names.size() < ids.size())
            warnings.add("Preserved " + (ids.size() - names.size())
                    + " duplicate feature names. Use the unique feature IDs as matrix row names.");
        return ids.size();
    }

    private static List<String> copyBarcodes(Path source, Path target) throws IOException {
        var cells = new LinkedHashSet<String>();
        try (var input = VisiumInputs.reader(source); var out = writer(target)) {
            for (String id; (id = input.readLine()) != null;) {
                if (!valid(id))
                    throw new IOException("Supply one nonempty barcode without padding, controls or a lone '-' at row " + (cells.size() + 1) + ".");
                if (!cells.add(id)) throw new IOException("Duplicate barcode at row " + (cells.size() + 1) + ".");
                out.write(id);
                out.write('\n');
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply a nonempty barcode file.");
        return List.copyOf(cells);
    }

    private static boolean valid(String text) {
        if (text.isEmpty() || text.equals("-") || !text.equals(text.strip())
                || Character.isSpaceChar(text.charAt(0)) || Character.isSpaceChar(text.charAt(text.length() - 1)))
            return false;
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (Character.isISOControl(c) || c == '\u2028' || c == '\u2029' || c == '\uFEFF') return false;
        }
        return true;
    }

    private static long add(long current, long increment) throws IOException {
        try {
            return Math.addExact(current, increment);
        } catch (ArithmeticException overflow) {
            throw new IOException("Count total exceeds the signed 64-bit range.", overflow);
        }
    }

    private static int normalize(Path source, Path target, int genes, long[] totals,
                                 int[] detected) throws IOException {
        int cells = totals.length;
        int[] lastCell = new int[genes];
        int[] triple = new int[3];
        int entries, previous = -1, seen = 0;
        boolean interleaved = false;
        try (var input = VisiumInputs.reader(source); var out = writer(target)) {
            String banner = input.readLine();
            if (banner != null) banner = banner.strip().replaceAll("\\s+", " ");
            boolean real = REAL.equalsIgnoreCase(banner);
            if (!real && !INTEGER.equalsIgnoreCase(banner))
                throw new IOException("Expected a general Matrix Market coordinate matrix with integer or real values.");
            String line;
            do {
                line = input.readLine();
            } while (line != null && line.startsWith("%"));
            if (line == null) throw new IOException("Missing Matrix Market dimensions.");
            parse(line, false, triple, 0);
            if (triple[0] != genes || triple[1] != cells)
                throw new IOException("Matrix dimensions must match the feature rows and barcode columns.");
            entries = triple[2];
            if (entries > (long) genes * cells)
                throw new IOException("More entries than possible distinct matrix coordinates. Check for duplicate coordinates.");
            out.write(INTEGER + "\n" + genes + " " + cells + " " + entries + "\n");
            while ((line = input.readLine()) != null) {
                if (seen == entries) throw new IOException("Matrix contains more than the declared " + entries + " entries.");
                parse(line, real, triple, ++seen);
                int gene = triple[0] - 1, cell = triple[1] - 1, count = triple[2];
                if (gene >= genes || cell >= cells)
                    throw new IOException("Matrix coordinate outside the declared dimensions at entry " + seen + ".");
                if (previous != cell && detected[cell] != 0) interleaved = true;
                previous = cell;
                if (lastCell[gene] == cell + 1) throw duplicate(gene, cell);
                lastCell[gene] = cell + 1;
                if (++detected[cell] > genes)
                    throw new IOException("Duplicate matrix coordinates in column " + (cell + 1) + ".");
                totals[cell] = add(totals[cell], count);
                out.write(triple[0] + " " + triple[1] + " " + count + "\n");
            }
            if (seen != entries) throw new IOException("Matrix ended after " + seen + " of " + entries + " entries.");
        }
        if (interleaved) checkInterleaved(target, detected, lastCell);
        return entries;
    }

    // Legacy MEX can declare real values even when every count is integral. Parse decimal
    // tokens exactly so rounding to double cannot silently turn a fraction into an integer.
    private static void parse(String line, boolean real, int[] triple, int entry) throws IOException {
        int length = line.length(), pos = 0;
        try {
            for (int i = 0; i < 3; i++) {
                while (pos < length && Character.isWhitespace(line.charAt(pos))) pos++;
                int start = pos;
                boolean digits = true;
                while (pos < length && !Character.isWhitespace(line.charAt(pos))) {
                    char c = line.charAt(pos++);
                    if (c > 127) throw new NumberFormatException();
                    if (c < '0' || c > '9') digits = false;
                }
                if (start == pos) throw new NumberFormatException();
                if (digits) triple[i] = Integer.parseInt(line, start, pos, 10);
                else if (real && i == 2) triple[i] = new BigDecimal(line.substring(start, pos)).intValueExact();
                else throw new NumberFormatException();
                if (triple[i] <= 0) throw new NumberFormatException();
            }
            while (pos < length && Character.isWhitespace(line.charAt(pos))) pos++;
            if (pos != length) throw new NumberFormatException();
        } catch (NumberFormatException | ArithmeticException invalid) {
            if (entry == 0)
                throw new IOException("Supply positive rows, columns and entries within the dgCMatrix limit of 2147483647.");
            throw new IOException("Expected a row, a column and a positive integer count up to 2147483647 at entry " + entry + ".");
        }
    }

    // Grouped columns need only one stamp per gene, even when their row numbers are unsorted.
    // If a column recurs, re-read the canonical integer file and group row indices by column.
    // Limit the buffer to 16M indices (64 MiB), or one full column if it is larger.
    private static void checkInterleaved(Path matrix, int[] detected, int[] lastCell) throws IOException {
        Arrays.fill(lastCell, 0);
        for (int first = 0; first < detected.length;) {
            int end = first, size = 0;
            while (end < detected.length && (end == first || detected[end] <= (1 << 24) - size))
                size += detected[end++];
            int[] rows = new int[size];
            int[] offsets = new int[end - first];
            for (int i = 1; i < offsets.length; i++) offsets[i] = offsets[i - 1] + detected[first + i - 1];
            int from = first, to = end;
            VisiumInputs.scan(matrix, lastCell.length, detected.length, (gene, cell, count) -> {
                if (cell >= from && cell < to) rows[offsets[cell - from]++] = gene;
            });
            int index = 0;
            for (int cell = first; cell < end; cell++) {
                while (index < offsets[cell - first]) {
                    int gene = rows[index++];
                    if (lastCell[gene] == cell + 1) throw duplicate(gene, cell);
                    lastCell[gene] = cell + 1;
                }
            }
            first = end;
        }
    }

    private static IOException duplicate(int gene, int cell) {
        return new IOException("Duplicate matrix coordinate at row " + (gene + 1) + ", column " + (cell + 1) + ".");
    }
}

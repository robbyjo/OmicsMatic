/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Validate paired VarTrix records before the original Rust readers zip the two streams. */
final class SouporcellCountInputs {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final String HEADER = "%%MatrixMarket matrix coordinate integer general";
    private static final String REAL_HEADER = "%%MatrixMarket matrix coordinate real general";
    private static final long MAX_COUNT = 0xffff_ffffL;

    record Shape(int loci, int cells, long entries) {}
    record Prepared(Shape shape, List<String> barcodes, boolean positiveRef, boolean positiveAlt) {}

    private SouporcellCountInputs() {}

    /** Inspect original VarTrix outputs without creating second copies of the matrices. */
    static Prepared inspect(Path refs, Path alts, Path barcodes) throws IOException {
        return read(refs, alts, barcodes, null);
    }

    static Prepared prepare(Path refs, Path alts, Path barcodes, Path work) throws IOException {
        return read(refs, alts, barcodes, Objects.requireNonNull(work));
    }

    private static Prepared read(Path refs, Path alts, Path barcodes, Path work) throws IOException {
        Shape shape;
        boolean positiveRef = false, positiveAlt = false;
        try (var refReader = FollowupSupport.textReader(refs); var altReader = FollowupSupport.textReader(alts);
             var refWriter = work == null ? null : Files.newBufferedWriter(work.resolve("ref.mtx"));
             var altWriter = work == null ? null : Files.newBufferedWriter(work.resolve("alt.mtx"))) {
            shape = shape(refReader, work == null);
            if (!shape.equals(shape(altReader, work == null))) {
                throw new IOException("REF and ALT dimensions or entry counts differ. Supply paired VarTrix coverage matrices.");
            }
            if (refWriter != null) {
                String canonical = HEADER + "\n%\n" + shape.loci + " " + shape.cells + " " + shape.entries + "\n";
                refWriter.write(canonical);
                altWriter.write(canonical);
            }
            for (long record = 0; record < shape.entries; record++) {
                long[] ref = values(dataLine(refReader), "REF coordinate");
                long[] alt = values(dataLine(altReader), "ALT coordinate");
                if (ref[0] != alt[0] || ref[1] != alt[1]) {
                    throw new IOException("REF and ALT coordinates differ at record " + (record + 1)
                            + ". Include explicit zeros for unobserved alleles and use the same coordinate order.");
                }
                if (ref[0] < 1 || ref[0] > shape.loci || ref[1] < 1 || ref[1] > shape.cells
                        || ref[2] < 0 || ref[2] > MAX_COUNT || alt[2] < 0 || alt[2] > MAX_COUNT) {
                    throw new IOException("Invalid locus, cell or unsigned 32-bit allele count at record " + (record + 1));
                }
                if (refWriter != null) {
                    String coordinate = ref[0] + " " + ref[1] + " ";
                    refWriter.write(coordinate + ref[2] + "\n");
                    altWriter.write(coordinate + alt[2] + "\n");
                }
                positiveRef |= ref[2] > 0;
                positiveAlt |= alt[2] > 0;
            }
            if (dataLine(refReader) != null || dataLine(altReader) != null) {
                throw new IOException("Matrix contains more records than declared. Check the Matrix Market dimensions.");
            }
        }
        List<String> ordered = readBarcodes(barcodes);
        if (ordered.size() != shape.cells) throw new IOException("Barcode count differs from the matrix column count.");
        if (work != null) {
            try (var out = Files.newBufferedWriter(work.resolve("barcodes.tsv"))) {
                for (String cell : ordered) out.write(cell + "\n");
            }
        }
        return new Prepared(shape, ordered, positiveRef, positiveAlt);
    }

    static List<String> readBarcodes(Path barcodes) throws IOException {
        var ordered = new ArrayList<String>();
        var seen = new HashSet<String>();
        try (var in = FollowupSupport.textReader(barcodes)) {
            for (String cell; (cell = in.readLine()) != null;) {
                if (cell.isEmpty() || SPACE.matcher(cell).find() || !seen.add(cell)) {
                    throw new IOException("Supply one unique barcode per matrix column, in column order, without a header or whitespace.");
                }
                ordered.add(cell);
            }
        }
        if (ordered.isEmpty()) throw new IOException("Supply at least one barcode.");
        return ordered;
    }

    private static Shape shape(BufferedReader input, boolean allowEmpty) throws IOException {
        String header = input.readLine();
        String normalized = header == null ? "" : SPACE.matcher(header.strip()).replaceAll(" ");
        if (!HEADER.equalsIgnoreCase(normalized) && !REAL_HEADER.equalsIgnoreCase(normalized)) {
            throw new IOException("Expected a general integer or real coordinate Matrix Market with unsigned integer counts.");
        }
        long[] dimensions = values(dataLine(input), "matrix dimensions");
        if (dimensions[0] < 1 || dimensions[0] > Integer.MAX_VALUE || dimensions[1] < 1
                || dimensions[1] > Integer.MAX_VALUE || dimensions[2] < (allowEmpty ? 0 : 1)) {
            throw new IOException("Supply positive locus and cell dimensions and sufficient stored records for this operation.");
        }
        return new Shape((int) dimensions[0], (int) dimensions[1], dimensions[2]);
    }

    private static String dataLine(BufferedReader input) throws IOException {
        for (String line; (line = input.readLine()) != null;) {
            String stripped = line.strip();
            if (!stripped.isEmpty() && !stripped.startsWith("%")) return stripped;
        }
        return null;
    }

    private static long[] values(String row, String description) throws IOException {
        if (row == null) throw new IOException("Truncated " + description + ". Restore the complete input.");
        String[] fields = SPACE.split(row);
        if (fields.length != 3) throw new IOException("Expected three integers in each " + description + " record.");
        try {
            return new long[] {Long.parseLong(fields[0]), Long.parseLong(fields[1]), Long.parseLong(fields[2])};
        } catch (NumberFormatException failure) {
            throw new IOException("Invalid integer in " + description + ".", failure);
        }
    }
}

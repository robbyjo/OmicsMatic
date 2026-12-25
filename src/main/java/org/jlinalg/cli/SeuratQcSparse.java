/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.Locale;
import java.util.StringTokenizer;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Read a gene-by-cell coordinate matrix in strictly increasing (column, row) order.
 * Headerless gene and barcode tables define the axes, including entirely empty columns.
 * Explicit zeros count toward the declared length and participate in duplicate checks.
 */
final class SeuratQcSparse {
    private SeuratQcSparse() {}

    static void read(Pin matrix, Pin genes, Pin cells, SeuratQcMatrix target) throws IOException {
        int rows = features(genes, target);
        int columns = barcodes(cells, target);
        try (var reader = FollowupSupport.textReader(matrix.path())) {
            String header = reader.readLine();
            if (header == null || !header.strip().matches(
                    "(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+(integer|real)\\s+general"))
                throw new IOException("Use a Matrix Market coordinate integer or real general count matrix");
            boolean integer = header.toLowerCase(Locale.ROOT).contains("integer");
            long lineNo = 1, expected = -1, records = 0;
            int lastRow = 0, lastColumn = 0;
            for (String line; (line = reader.readLine()) != null;) {
                lineNo++;
                if (line.isBlank() || line.startsWith("%")) continue;
                var fields = new StringTokenizer(line);
                if (fields.countTokens() != 3)
                    throw new IOException("Expected three fields at Matrix Market line " + lineNo);
                try {
                    int r = Integer.parseInt(fields.nextToken());
                    int c = Integer.parseInt(fields.nextToken());
                    String value = fields.nextToken();
                    if (expected < 0) {
                        expected = Long.parseLong(value);
                        if (r != rows || c != columns || expected < 0 || expected > (long) rows * columns)
                            throw new IOException("Matrix dimensions must match " + rows + " genes and "
                                    + columns + " cells with at most one entry per coordinate");
                        continue;
                    }
                    if (++records > expected)
                        throw new IOException("More entries than declared at Matrix Market line " + lineNo);
                    if (r < 1 || r > rows || c < 1 || c > columns)
                        throw new IOException("Check one-based coordinates at Matrix Market line " + lineNo);
                    if (c == lastColumn && r == lastRow)
                        throw new IOException("Duplicate coordinate at Matrix Market line " + lineNo);
                    if (c < lastColumn || (c == lastColumn && r < lastRow))
                        throw new IOException("Sort by column then row. Check Matrix Market line " + lineNo);
                    lastRow = r;
                    lastColumn = c;
                    // A floating-point conversion could round a fractional value to an integer.
                    int count = integer ? Integer.parseInt(value) : new BigDecimal(value).intValueExact();
                    if (count < 0) throw new IOException("Negative count at Matrix Market line " + lineNo);
                    if (count > 0) target.add(r - 1, c - 1, count);
                } catch (NumberFormatException | ArithmeticException e) {
                    throw new IOException("Check integer indices and exact nonnegative 32-bit counts at "
                            + "Matrix Market line " + lineNo, e);
                }
            }
            if (expected < 0) throw new IOException("Missing Matrix Market dimensions");
            if (records != expected)
                throw new IOException("Expected " + expected + " Matrix Market entries but read " + records);
        }
        matrix.check();
        genes.check();
        cells.check();
    }

    private static int features(Pin genes, SeuratQcMatrix target) throws IOException {
        int rows = 0, width = 0;
        try (var reader = FollowupSupport.textReader(genes.path())) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (width == 0) width = fields.length;
                if (fields.length != width || width > 3)
                    throw new IOException("Use a consistent feature table with ID, optional symbol and "
                            + "optional type. Check row " + (rows + 1));
                if (width == 3 && !fields[2].equals("Gene Expression"))
                    throw new IOException("Separate Gene Expression rows and matching counts from other "
                            + "feature types before QC. Check feature row " + (rows + 1));
                String id = label(fields[0]);
                target.addGene(id, width == 1 ? id : label(fields[1]));
                rows++;
            }
        }
        if (rows == 0) throw new IOException("Supply a nonempty headerless gene table");
        return rows;
    }

    private static int barcodes(Pin cells, SeuratQcMatrix target) throws IOException {
        int columns = 0;
        try (var reader = FollowupSupport.textReader(cells.path())) {
            for (String line; (line = reader.readLine()) != null;) {
                target.addCell(label(line));
                columns++;
            }
        }
        if (columns == 0) throw new IOException("Supply one barcode per line without a header");
        return columns;
    }

    private static String label(String text) throws IOException {
        if (text.indexOf('\uFFFD') >= 0 || text.indexOf('\uFEFF') >= 0)
            throw new IOException("Supply UTF-8 identifiers without a byte order mark or replacement characters");
        return SeuratGrouping.label(text);
    }
}

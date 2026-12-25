/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratTransfer.Matrix;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.AnalysisFileSupport.positive;

/** Read the signed feature-by-cell residual export from sctransform_qc.R in cell order. */
final class SeuratSctMatrix {
    private SeuratSctMatrix() {}
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern REAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    static Matrix read(Path directory, String key, Map<String,Pin> pins) throws IOException {
        Path root = directory.toAbsolutePath().normalize();
        Pin matrix = pin(root.resolve("residuals.mtx"));
        Pin barcodes = pin(root.resolve("barcodes.tsv"));
        Pin features = pin(root.resolve("residual-features.tsv"));
        if (pins.containsKey(key + "_residuals") || pins.containsKey(key + "_barcodes")
                || pins.containsKey(key + "_residual_features"))
            throw new IOException("Duplicate SCT input key " + key);
        for (Pin other : pins.values()) if (Files.isSameFile(other.path(), matrix.path()))
            throw new IOException("Use a separate residual matrix for " + key);

        List<String> cells = names(barcodes);
        List<String> genes = names(features);
        if (genes.contains("cell")) throw new IOException("The SCT feature name cell conflicts with the ID column");
        var header = new ArrayList<String>();
        header.add("cell");
        header.addAll(genes);
        double[][] data = residuals(matrix.path(), genes.size(), cells.size());
        for (Pin file : List.of(matrix, barcodes, features)) file.check();
        pins.put(key + "_residuals", matrix);
        pins.put(key + "_barcodes", barcodes);
        pins.put(key + "_residual_features", features);
        return new Matrix(cells, List.copyOf(header), data);
    }

    private static Pin pin(Path file) throws IOException {
        if (Files.notExists(file)) throw new NoSuchFileException(file.toString());
        if (!Files.isRegularFile(file)) throw new IOException("Expected an SCT export file at " + file);
        return Pin.read(file);
    }

    private static List<String> names(Pin file) throws IOException {
        var ids = new LinkedHashSet<String>();
        try (var reader = Files.newBufferedReader(file.path())) {
            for (String id; (id = reader.readLine()) != null;) {
                if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Expected one unpadded ID per line in " + file.path()
                            + " at row " + (ids.size() + 1));
                if (!ids.add(id)) throw new IOException("Duplicate ID " + id + " in " + file.path());
            }
        }
        if (ids.isEmpty()) throw new IOException("No IDs in " + file.path());
        return List.copyOf(ids);
    }

    private static double[][] residuals(Path file, int genes, int cells) throws IOException {
        try (var reader = Files.newBufferedReader(file)) {
            String line = reader.readLine();
            if (line == null || !SPACE.matcher(line.strip()).replaceAll(" ")
                    .equalsIgnoreCase("%%MatrixMarket matrix coordinate real general"))
                throw new IOException("Expected a Matrix Market real general coordinate export in " + file);
            double[][] data = null;
            BitSet[] seen = new BitSet[cells];
            long expected = -1, count = 0;
            while ((line = reader.readLine()) != null) {
                line = line.strip();
                if (line.isEmpty() || line.startsWith("%")) continue;
                String[] fields = SPACE.split(line, 4);
                if (fields.length != 3) throw new IOException("Expected three fields per record in " + file);
                int row = positive(fields[0], "SCT feature index");
                int col = positive(fields[1], "SCT barcode index");
                if (data == null) {
                    if (row != genes || col != cells)
                        throw new IOException("Match residuals.mtx dimensions to residual-features.tsv and barcodes.tsv");
                    expected = Long.parseLong(fields[2]);
                    long size = (long) genes * cells;
                    if (expected < 0 || expected > size) throw new IOException("Invalid SCT coordinate count in " + file);
                    if (size > Runtime.getRuntime().maxMemory() / Double.BYTES)
                        throw new IOException("The dense SCT matrix exceeds the Java heap. Increase -Xmx or reduce the panel");
                    data = new double[cells][genes];
                    continue;
                }
                if (row > genes || col > cells || ++count > expected)
                    throw new IOException("SCT coordinate or entry count exceeds the declared dimensions in " + file);
                // Explicit zero entries still occupy a coordinate. Absent entries stay zero.
                if (seen[col-1] == null) seen[col-1] = new BitSet();
                if (seen[col-1].get(row-1))
                    throw new IOException("Duplicate SCT coordinate " + row + "," + col + " in " + file);
                seen[col-1].set(row-1);
                if (!REAL.matcher(fields[2]).matches())
                    throw new IOException("Expected a finite decimal SCT residual at entry " + count + " in " + file);
                data[col-1][row-1] = number(fields[2], "SCT residual");
            }
            if (data == null || count != expected)
                throw new IOException("Missing dimensions or incorrect SCT coordinate count in " + file);
            return data;
        } catch (NumberFormatException e) {
            throw new IOException("Expected an integer SCT coordinate count in " + file, e);
        }
    }
}

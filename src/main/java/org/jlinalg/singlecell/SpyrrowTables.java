/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/** File interface to Spyrrow cell-neighborhood communication with a caller-supplied reference. */
public final class SpyrrowTables {
    private SpyrrowTables() {}

    public record Input(SpyrrowCommunication.Counts counts, double[] x, double[] y,
                        SpyrrowCommunication.Database database) {
        public Input {
            x = x.clone();
            y = y.clone();
        }
        @Override public double[] x() { return x.clone(); }
        @Override public double[] y() { return y.clone(); }
    }

    public record Summary(int cells, int genes, int databaseRows, int mappedInteractions, long pairs,
                          int columns, long nonfiniteValues, List<String> warnings) {
        public Summary { warnings = List.copyOf(warnings); }
    }

    /** Expression is in cell-row order. Coordinates are joined by exact cell ID. */
    public static Input read(Path expression, Path coordinates, Path interactions) throws IOException {
        var cells = new ArrayList<String>();
        var positions = new HashMap<String, Integer>();
        var values = new ArrayList<double[]>();
        List<String> genes;
        try (var rows = reader(expression)) {
            String[] head = header(rows, expression);
            require(head.length > 1 && head[0].equals("cell"),
                    "Expression header must start with cell and contain at least one gene.");
            genes = List.copyOf(Arrays.asList(head).subList(1, head.length));
            genes.forEach(SpyrrowCommunication::gene);
            String line;
            while ((line = rows.readLine()) != null) {
                var fields = fields(line, head.length, expression, cells.size() + 2);
                String cell = fields[0];
                SpyrrowCommunication.label(cell);
                require(!cell.contains("|"), "Cell ID contains Spyrrow's pair delimiter: " + cell);
                require(positions.putIfAbsent(cell, cells.size()) == null, "Duplicate expression cell: " + cell);
                var row = new double[genes.size()];
                for (int j = 0; j < row.length; j++) row[j] = number(fields[j + 1], cell, genes.get(j));
                cells.add(cell);
                values.add(row);
            }
        }
        require(!cells.isEmpty(), "The expression matrix has no cells.");
        int n = cells.size();
        double[] x = new double[n], y = new double[n];
        var seen = new boolean[n];
        try (var rows = reader(coordinates)) {
            expectHeader(rows, coordinates, "cell", "x", "y");
            int at = 1;
            String line;
            while ((line = rows.readLine()) != null) {
                var f = fields(line, 3, coordinates, ++at);
                Integer i = positions.get(f[0]);
                require(i != null, "Coordinate cell is absent from expression: " + f[0]);
                require(!seen[i], "Duplicate coordinate cell: " + f[0]);
                x[i] = number(f[1], f[0], "x");
                y[i] = number(f[2], f[0], "y");
                require(Double.isFinite(x[i]) && Double.isFinite(y[i]), "Provide finite x and y for cell " + f[0]);
                seen[i] = true;
            }
        }
        for (int i = 0; i < n; i++) require(seen[i], "Missing coordinates for expression cell: " + cells.get(i));

        var ligands = new ArrayList<String>();
        var receptors = new ArrayList<String>();
        try (var rows = reader(interactions)) {
            expectHeader(rows, interactions, "ligand", "receptor");
            String line;
            while ((line = rows.readLine()) != null) {
                var f = fields(line, 2, interactions, ligands.size() + 2);
                SpyrrowCommunication.gene(f[0]);
                SpyrrowCommunication.gene(f[1]);
                ligands.add(f[0]);
                receptors.add(f[1]);
            }
        }
        return new Input(new SpyrrowCommunication.Counts(cells, genes, values.toArray(double[][]::new)),
                x, y, new SpyrrowCommunication.Database(ligands, receptors));
    }

    /** Writes one row per unordered pair. Publishes a complete new file only after every score succeeds. */
    public static Summary run(Path expression, Path coordinates, Path interactions, double distance, Path output)
            throws IOException {
        return run(expression, coordinates, interactions, distance, output, false);
    }

    /** The released P167 graph includes each cell itself and cells exactly on the radius. */
    public static Summary run(Path expression, Path coordinates, Path interactions, double distance, Path output,
                              boolean includeSelfAndBoundary) throws IOException {
        require(Double.isFinite(distance) && distance >= 0, "Provide a finite nonnegative distance in coordinate units.");
        require(!Files.exists(output), "Output already exists. Choose a new path: " + output);
        var input = read(expression, coordinates, interactions);
        var layout = new SpyrrowScoreLayout(input.counts.genes(), input.database, SpyrrowSourceSemantics.HashProfile.CPYTHON_310);
        var index = new CoordinateIndex(input.x, input.y);
        Path parent = output.toAbsolutePath().getParent();
        Path temporary = Files.createTempFile(parent, ".spyrrow-", ".part");
        long pairs = 0, nonfinite = 0;
        try {
            try (var writer = writer(temporary, gzip(output))) {
                writer.write("cell_pair");
                for (String column : layout.columns) {
                    writer.write('\t');
                    writer.write(column);
                }
                writer.write('\n');
                double[] scores = new double[layout.columns.size()];
                var cells = input.counts.cells();
                for (int i = 0; i < cells.size(); i++) {
                    if (Thread.currentThread().isInterrupted()) throw new IOException("Spyrrow analysis interrupted.");
                    for (int j : index.neighbors(i, distance, includeSelfAndBoundary)) {
                        String key = cells.get(i) + "|" + cells.get(j);
                        try {
                            input.counts.scorePair(layout, i, j, scores);
                        } catch (IllegalArgumentException failure) {
                            throw new IllegalArgumentException("Cell pair " + key + ". " + failure.getMessage(), failure);
                        }
                        writer.write(key);
                        for (double value : scores) {
                            writer.write('\t');
                            writer.write(Double.toString(value));
                            if (!Double.isFinite(value)) nonfinite++;
                        }
                        writer.write('\n');
                        pairs++;
                    }
                }
            }
            require(pairs > 0, "No cell pair has distance strictly below the threshold. Check coordinate units and distance. "
                    + "The original Spyrrow calculation also fails on an empty neighborhood.");
            // A hard link publishes the complete sibling atomically and refuses an existing destination.
            Files.createLink(output, temporary);
        } finally {
            Files.deleteIfExists(temporary);
        }

        var warnings = new ArrayList<String>();
        long skipped = layout.ledger.stream().filter(r -> r.disposition().equals("source-skips-unmapped-gene")).count();
        long duplicateRows = layout.ledger.size() - layout.interactions.size() - skipped;
        if (skipped > 0) warnings.add(skipped + " database rows lack an exact expression gene match and were skipped.");
        if (duplicateRows > 0) warnings.add(duplicateRows + " repeated ligand-receptor rows map to existing score columns.");
        if (!layout.duplicateGenes.isEmpty()) warnings.add(layout.duplicateGenes.size()
                + " repeated expression gene names use their first column, as in Spyrrow.");
        if (layout.interactions.isEmpty()) warnings.add("No database pair matched both genes. The output contains cell pair IDs only.");
        if (nonfinite > 0) warnings.add(nonfinite + " result values are NaN or infinite. Inspect source expression before downstream analysis.");
        return new Summary(input.counts.cells().size(), input.counts.genes().size(), layout.ledger.size(),
                layout.interactions.size(), pairs, layout.columns.size(), nonfinite, warnings);
    }

    /** Search the narrower of the two coordinate slabs, then restore source j order.
     * Bounds use subtractions in the same order as the norm, avoiding cancellation in center +/- radius. */
    private static final class CoordinateIndex {
        final double[] x, y;
        final int[] byX, byY;

        CoordinateIndex(double[] x, double[] y) {
            this.x = x;
            this.y = y;
            byX = order(x);
            byY = order(y);
        }

        private static int[] order(double[] coordinates) {
            Integer[] rows = new Integer[coordinates.length];
            Arrays.setAll(rows, i -> i);
            Arrays.sort(rows, Comparator.comparingDouble(i -> coordinates[i]));
            return Arrays.stream(rows).mapToInt(Integer::intValue).toArray();
        }

        /** First delta >= limit, or first delta > limit when retaining an inclusive upper boundary. */
        private static int bound(int[] rows, double[] axis, double center, double limit, boolean afterEqual) {
            int low = 0, high = rows.length;
            while (low < high) {
                int mid = low + ((high - low) >>> 1);
                double delta = axis[rows[mid]] - center;
                if (delta < limit || (afterEqual && delta == limit)) low = mid + 1;
                else high = mid;
            }
            return low;
        }

        int[] neighbors(int first, double distance, boolean inclusive) {
            int xl = bound(byX, x, x[first], -distance, false), xh = bound(byX, x, x[first], distance, inclusive);
            int yl = bound(byY, y, y[first], -distance, false), yh = bound(byY, y, y[first], distance, inclusive);
            boolean useX = xh - xl <= yh - yl;
            int[] axis = useX ? byX : byY;
            int low = useX ? xl : yl, high = useX ? xh : yh;
            int[] selected = new int[Math.min(high - low, 16)];
            int count = 0;
            for (int k = low; k < high; k++) {
                int j = axis[k];
                if (j < first || (!inclusive && j == first)) continue;
                double dx = Math.abs(x[first] - x[j]), dy = Math.abs(y[first] - y[j]);
                if (dx > distance || dy > distance) continue;
                double norm = SpyrrowSourceSemantics.distance(x[first], y[first], x[j], y[j]);
                if (norm < distance || (inclusive && norm == distance)) {
                    if (count == selected.length) selected = Arrays.copyOf(selected, count + Math.max(8, count / 2));
                    selected[count++] = j;
                }
            }
            Arrays.sort(selected, 0, count);
            return Arrays.copyOf(selected, count);
        }
    }

    private static boolean gzip(Path path) {
        return path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz");
    }

    private static BufferedReader reader(Path path) throws IOException {
        var input = Files.newInputStream(path);
        try {
            return new BufferedReader(new InputStreamReader(gzip(path) ? new GZIPInputStream(input) : input,
                    StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException | RuntimeException failure) {
            input.close();
            throw failure;
        }
    }

    private static BufferedWriter writer(Path path, boolean compressed) throws IOException {
        var output = Files.newOutputStream(path);
        try {
            return new BufferedWriter(new OutputStreamWriter(compressed ? new GZIPOutputStream(output) : output,
                    StandardCharsets.UTF_8));
        } catch (IOException | RuntimeException failure) {
            output.close();
            throw failure;
        }
    }

    private static String[] header(BufferedReader reader, Path path) throws IOException {
        String line = reader.readLine();
        require(line != null, "Missing TSV header in " + path);
        return line.split("\t", -1);
    }

    private static void expectHeader(BufferedReader reader, Path path, String... expected) throws IOException {
        require(Arrays.equals(expected, header(reader, path)), "Expected TSV header in " + path + ": " + String.join(", ", expected));
    }

    private static String[] fields(String line, int count, Path path, int row) {
        String[] fields = line.split("\t", -1);
        require(fields.length == count, "Expected " + count + " TSV fields in " + path + " at row " + row);
        return fields;
    }

    private static double number(String raw, String cell, String feature) {
        String value = raw.trim();
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "", "na", "nan", "+nan", "-nan" -> Double.NaN;
            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> {
                try {
                    yield Double.parseDouble(value);
                } catch (NumberFormatException ex) {
                    throw new IllegalArgumentException("Invalid numeric value at " + cell + ", " + feature + ": " + raw, ex);
                }
            }
        };
    }

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }
}

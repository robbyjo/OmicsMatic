/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class BbknnCliTest {
    @TempDir Path dir;

    private Path write(String name, String text) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) { out.write(text.getBytes(StandardCharsets.UTF_8)); }
        } else Files.writeString(path, text);
        return path;
    }

    private int run(String edition, String output, String... options) {
        var args = new ArrayList<>(List.of("bbknn", "exact", "--edition", edition,
                "--embedding", dir.resolve("coordinates.tsv.gz").toString(), "--metadata", dir.resolve("labels.tsv").toString(),
                "--out", dir.resolve(output).toString(), "--no-config", "--no-log"));
        args.addAll(List.of(options));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    private static Map<String, Double> graph(Path path, int rows) throws IOException {
        var lines = Files.readAllLines(path);
        assertEquals("%%MatrixMarket matrix coordinate real general", lines.get(0));
        String[] dims = lines.get(1).split(" ");
        assertEquals(List.of(String.valueOf(rows), String.valueOf(rows), String.valueOf(lines.size() - 2)), List.of(dims));
        Map<String, Double> weights = new HashMap<>();
        for (String line : lines.subList(2, lines.size())) {
            String[] entry = line.split(" ");
            assertNull(weights.put(entry[0] + "," + entry[1], Double.valueOf(entry[2])));
        }
        return weights;
    }

    @Test void directedDistancesAndSymmetricWeightsRetainInputCellOrderInBothEditions() throws IOException {
        write("coordinates.tsv.gz", "cell\tPC1\tPC2\n01\t0\t999\nB\t10\t-400\n03\t1\t10\nNA\t13\t0\n");
        write("labels.tsv", "\ufeffbarcode\tdonor\nNA\tY\nunused\tother\nB\tY\n03\tX\n01\tX\n");
        for (String edition : List.of("1.4.1", "1.5.1")) {
            assertEquals(0, run(edition, edition, "--cell-col", "barcode", "--batch-col", "donor",
                    "--n-pcs", "1", "--neighbors-within-batch", "1", "--trim", "0", "--write-neighbors", "true"));
            Path out = dir.resolve(edition);
            assertEquals(List.of("cell\tbatch", "01\tX", "B\tY", "03\tX", "NA\tY"), Files.readAllLines(out.resolve("cells.tsv")));
            assertEquals(Map.of("1,2", 10.0, "2,3", 9.0, "3,2", 9.0, "4,3", 12.0), graph(out.resolve("distances.mtx"), 4));
            assertEquals(Map.of("1,2", 1.0, "2,1", 1.0, "2,3", 1.0, "3,2", 1.0, "3,4", 1.0, "4,3", 1.0),
                    graph(out.resolve("connectivities.mtx"), 4));
            var rows = Files.readAllLines(out.resolve("neighbors.tsv"));
            assertEquals(9, rows.size());
            assertEquals("01\t1\t01\tX\t0.0", rows.get(1));
            assertEquals("01\t2\tB\tY\t10.0", rows.get(2));
        }
    }

    @Test void missingBatchOrInputEmitsActionAndNoPartialGraph() throws IOException {
        write("coordinates.tsv.gz", "cell\tPC1\nincluded\t1\nunmapped\t2\n");
        write("labels.tsv", "cell\tbatch\nincluded\ta\n");
        assertEquals(2, run("1.5.1", "bad"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("Missing batch label in batch for cell unmapped"));
        assertFalse(Files.exists(dir.resolve("bad/distances.mtx")));
        Files.delete(dir.resolve("coordinates.tsv.gz"));
        assertEquals(3, run("1.4.1", "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("embedding"));
        assertFalse(Files.exists(dir.resolve("missing/connectivities.mtx")));
    }

    @Test void rejectsDuplicateCellIdentifiersAndNonfiniteCoordinates() throws IOException {
        write("coordinates.tsv.gz", "cell\tD1\nz\t1\nz\t1\n");
        write("labels.tsv", "cell\tbatch\nz\ta\n");
        assertEquals(2, run("1.4.1", "duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("duplicate embedding cell"));
        write("coordinates.tsv.gz", "cell\tD1\nz\tNaN\n");
        assertEquals(2, run("1.5.1", "nonfinite"));
        assertTrue(Files.readString(dir.resolve("nonfinite/WARNINGS.md")).contains("Nonfinite coordinate"));
    }
}

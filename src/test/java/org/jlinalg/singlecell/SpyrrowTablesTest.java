/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.junit.jupiter.api.Assertions.*;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Random;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SpyrrowTablesTest {
    @TempDir Path dir;

    private Path table(String name, String data) throws Exception {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(data.getBytes(StandardCharsets.UTF_8));
            }
        } else {
            Files.writeString(path, data);
        }
        return path;
    }

    private static java.util.Map<String, Double> scores(List<String> lines, int row) {
        String[] header = lines.get(0).split("\t");
        String[] data = lines.get(row).split("\t");
        var values = new HashMap<String, Double>();
        for (int j = 1; j < header.length; j++) values.put(header[j], Double.valueOf(data[j]));
        return values;
    }

    @Test void gzippedSixBlockOutputUsesOriginalDirectionsAndPartnerSums() throws Exception {
        Path expression = table("x.tsv.gz", "cell\tL\tL2\tR\tR2\tL\nA\t4\t9\t16\t25\t111\nB\t36\t49\t64\t81\t222\n");
        Path coordinates = table("xy.tsv", "cell\tx\ty\nB\t0\t0\nA\t0\t0\n");
        Path database = table("db.tsv.gz", "ligand\treceptor\nL\tR\nL\tR2\nL2\tR\nL\tR\nZ\tR\n");
        Path output = dir.resolve("out.tsv.gz");
        var result = SpyrrowTables.run(expression, coordinates, database, 1, output);
        assertEquals(1, result.pairs());
        assertEquals(3, result.mappedInteractions());
        assertEquals(5, result.databaseRows());
        assertEquals(14, result.columns());
        assertEquals(3, result.warnings().size());
        List<String> lines;
        try (var reader = new BufferedReader(new InputStreamReader(new GZIPInputStream(
                Files.newInputStream(output)), StandardCharsets.UTF_8))) { lines = reader.lines().toList(); }
        assertEquals(2, lines.size());
        assertTrue(lines.get(1).startsWith("A|B\t"));
        var row = scores(lines, 1);
        assertEquals(16d, row.get("L:R_a2b"));
        assertEquals(18d, row.get("L:R2_a2b"));
        assertEquals(24d, row.get("L2:R_a2b"));
        assertEquals(24d, row.get("L:R_b2a"));
        assertEquals(30d, row.get("L:R2_b2a"));
        assertEquals(28d, row.get("L2:R_b2a"));
        assertEquals(34d, row.get("L_al"));
        assertEquals(24d, row.get("L2_al"));
        assertEquals(52d, row.get("R_ar"));
        assertEquals(30d, row.get("R2_ar"));
        assertEquals(54d, row.get("L_bl"));
        assertEquals(28d, row.get("L2_bl"));
        assertEquals(40d, row.get("R_br"));
        assertEquals(18d, row.get("R2_br"));
    }

    @Test void signedProductsAndNonfiniteStatesMatchPythonMath() throws Exception {
        Path x = table("x.tsv", "cell\tL\tR\tN\tI\nA\t-4\t-9\tNA\tInf\nB\t-16\t-25\t0\tInf\n");
        Path xy = table("xy.tsv", "cell\tx\ty\nA\t0\t0\nB\t0.25\t0\n");
        Path db = table("db.tsv", "ligand\treceptor\nL\tR\nN\tR\nI\tI\n");
        Path out = dir.resolve("out.tsv");
        var summary = SpyrrowTables.run(x, xy, db, 1, out);
        var row = scores(Files.readAllLines(out), 1);
        assertEquals(10d, row.get("L:R_a2b"));
        assertEquals(12d, row.get("L:R_b2a"));
        assertTrue(Double.isNaN(row.get("N:R_a2b")));
        assertEquals(Double.doubleToRawLongBits(-0.0), Double.doubleToRawLongBits(row.get("N:R_b2a")));
        assertEquals(Double.POSITIVE_INFINITY, row.get("I:I_a2b"));
        assertEquals(row.values().stream().filter(v -> !Double.isFinite(v)).count(), summary.nonfiniteValues());
        assertTrue(summary.warnings().stream().anyMatch(v -> v.contains("NaN or infinite")));
    }

    @Test void negativeProductAfterValidRowsDiscardsOutput() throws Exception {
        Path x = table("x.tsv", "cell\tL\tR\nA\t1\t1\nB\t1\t1\nC\t-1\t1\n");
        Path xy = table("xy.tsv", "cell\tx\ty\nC\t0\t0\nA\t0\t0\nB\t0\t0\n");
        Path db = table("db.tsv", "ligand\treceptor\nL\tR\n");
        Path out = dir.resolve("out.tsv");
        var error = assertThrows(IllegalArgumentException.class, () -> SpyrrowTables.run(x, xy, db, 1, out));
        assertTrue(error.getMessage().contains("A|C"));
        assertTrue(error.getMessage().contains("L:R"));
        assertFalse(Files.exists(out));
        try (var files = Files.list(dir)) { assertEquals(3, files.count()); }
        Files.writeString(out, "existing");
        assertThrows(IllegalArgumentException.class, () -> SpyrrowTables.run(x, xy, db, 1, out));
        assertEquals("existing", Files.readString(out));
    }

    @Test void strictDistanceNestedOrderAndInputIdJoinMatchExhaustiveSourceSearch() throws Exception {
        var points = new double[160][2];
        var random = new Random(105);
        for (int i = 5; i < points.length; i++) {
            points[i][0] = random.nextGaussian();
            points[i][1] = random.nextGaussian();
        }
        points[1][0] = 1;
        points[2][0] = Math.nextDown(1d);
        points[3][0] = Math.nextUp(1d);
        points[4] = points[0].clone();
        var expression = new StringBuilder("cell\tL\n");
        var coordinates = new StringBuilder("cell\tx\ty\n");
        var expected = new ArrayList<String>();
        for (int i = 0; i < points.length; i++) {
            expression.append("c").append(i).append("\t1\n");
            int target = points.length - 1 - i;
            coordinates.append("c").append(target).append('\t').append(points[target][0]).append('\t')
                    .append(points[target][1]).append('\n');
            for (int j = i + 1; j < points.length; j++) {
                if (Math.hypot(points[i][0] - points[j][0], points[i][1] - points[j][1]) < 1) {
                    expected.add("c" + i + "|c" + j);
                }
            }
        }
        Path out = dir.resolve("out.tsv");
        var summary = SpyrrowTables.run(table("x.tsv", expression.toString()), table("xy.tsv", coordinates.toString()),
                table("db.tsv", "ligand\treceptor\nL\tMissing\n"), 1, out);
        var lines = Files.readAllLines(out);
        assertEquals("cell_pair", lines.get(0));
        assertEquals(expected, lines.subList(1, lines.size()));
        assertEquals(expected.size(), summary.pairs());
        assertEquals(0, summary.columns());
        assertTrue(summary.warnings().stream().anyMatch(v -> v.contains("cell pair IDs only")));
    }

    @Test void distanceSupportsExtremeAndCoincidentCoordinates() throws Exception {
        var x = table("x.tsv", "cell\tL\na\t1\nb\t1\nc\t1\nd\t1\ne\t1\n");
        var xy = table("xy.tsv", "cell\tx\ty\na\t1e308\t1e308\nb\t1e308\t1e308\nc\t-1e308\t0\nd\t0\t0\ne\t4.9e-324\t0\n");
        var db = table("db.tsv", "ligand\treceptor\n");
        var out = dir.resolve("out.tsv");
        SpyrrowTables.run(x, xy, db, Double.MIN_VALUE, out);
        assertEquals(List.of("cell_pair", "a|b"), Files.readAllLines(out));
        assertThrows(IllegalArgumentException.class, () -> SpyrrowTables.run(x, xy, db, 0, dir.resolve("zero.tsv")));
        assertFalse(Files.exists(dir.resolve("zero.tsv")));
    }

    @Test void depositedGraphIncludesBothSelfAndBoundaryWithNoDuplicateCellPairs() throws Exception {
        Path x = table("x.tsv", "cell\tL\tR\nA\t4\t9\nB\t16\t25\nC\t36\t49\n");
        Path xy = table("xy.tsv", "cell\tx\ty\nC\t3\t4\nB\t0\t0\nA\t0\t0\n");
        Path db = table("db.tsv", "ligand\treceptor\nL\tR\n");
        Path out = dir.resolve("historical.tsv");
        var inclusive = SpyrrowTables.run(x, xy, db, 5, out, true);
        var lines = Files.readAllLines(out);
        assertEquals(6, inclusive.pairs());
        assertEquals(List.of("A|A", "A|B", "A|C", "B|B", "B|C", "C|C"),
                lines.stream().skip(1).map(s -> s.split("\t", 2)[0]).toList());
        assertEquals(6d, scores(lines, 1).get("L:R_a2b"));
        assertEquals(6d, scores(lines, 1).get("L:R_b2a"));
        assertEquals(14d, scores(lines, 3).get("L:R_a2b"));
        assertEquals(18d, scores(lines, 3).get("L:R_b2a"));
        assertEquals(1, SpyrrowTables.run(x, xy, db, 5, dir.resolve("source.tsv")).pairs());
        assertEquals(4, SpyrrowTables.run(x, xy, db, 0, dir.resolve("zero.tsv"), true).pairs());
    }

    @Test void depositedGraphScoresASingletonEvenAtZeroRadius() throws Exception {
        var x = table("x.tsv", "cell\tL\tR\nA\t4\t9\n");
        var xy = table("xy.tsv", "cell\tx\ty\nA\t12\t9\n");
        var db = table("db.tsv", "ligand\treceptor\nL\tR\n");
        var out = dir.resolve("out.tsv");
        assertEquals(1, SpyrrowTables.run(x, xy, db, 0, out, true).pairs());
        assertTrue(Files.readAllLines(out).get(1).startsWith("A|A\t6.0\t6.0"));
        assertThrows(IllegalArgumentException.class,
                () -> SpyrrowTables.run(x, xy, db, 100, dir.resolve("source.tsv")));
    }

    @Test void coordinateAndExpressionAxesCannotSilentlyShift() throws Exception {
        var x = table("x.tsv", "cell\tL\na\t4\nb\t1\n");
        var db = table("db.tsv", "ligand\treceptor\nL\tL\n");
        for (String rows : List.of("a\t0\t0\n", "a\t0\t0\na\t1\t1\n",
                "a\t0\t0\nc\t1\t1\n", "a\t0\t0\nb\tNaN\t1\n")) {
            var xy = table("xy.tsv", "cell\tx\ty\n" + rows);
            assertThrows(IllegalArgumentException.class, () -> SpyrrowTables.read(x, xy, db));
        }
        var xy = table("xy.tsv", "cell\tx\ty\nb\t1\t2\na\t3\t4\n");
        var input = SpyrrowTables.read(x, xy, db);
        assertArrayEquals(new double[]{3, 1}, input.x());
        input.x()[0] = 77;
        assertArrayEquals(new double[]{3, 1}, input.x());
        for (String data : List.of("cell\tL\na\tbad\nb\t1\n", "cell\tL\na\t1\na\t1\n",
                "cell\tL:R\na\t1\nb\t1\n", "cell\tL\na|b\t1\nb\t1\n", "cell\tL\na\t1\t2\nb\t1\n")) {
            var bad = table("bad.tsv", data);
            assertThrows(IllegalArgumentException.class, () -> SpyrrowTables.read(bad, xy, db));
        }
    }

    @Test void matchesOriginalCpython3105SipHash24UnicodeAndSetResize() throws Exception {
        var profile = SpyrrowSourceSemantics.HashProfile.CPYTHON_310;
        var names = List.of("", "PDCD1", "CD274", "L", "R", "\u00c5", "\u03b2", "\ud83e\uddec",
                "G0000042", "eight888", "abcdefghijklmnopqrstu");
        long[] reference = {0L, -4526443980219870998L, 4876744714338623650L, -8573507330825570492L,
                -4250291364490343838L, -8201695101761576377L, 2090144656922708683L, -2199175947135137131L,
                7813351904856257711L, 2145254235241066567L, -5829095106114728719L};
        for (int i = 0; i < names.size(); i++) {
            assertEquals(reference[i], SpyrrowSourceSemantics.stringHash(names.get(i), profile), names.get(i));
        }
        assertEquals(List.of("", "CD274", "R", "L", "\u00c5", "eight888", "PDCD1", "\u03b2", "G0000042",
                "abcdefghijklmnopqrstu", "\ud83e\uddec"), SpyrrowSourceSemantics.setOrder(names, profile));
        var genes = new ArrayList<String>();
        for (int i = 0; i < 2048; i++) genes.add(String.format(java.util.Locale.ROOT, "G%07d", i));
        var ordered = String.join("\0", SpyrrowSourceSemantics.setOrder(genes, profile));
        var digest = java.security.MessageDigest.getInstance("SHA-256").digest(ordered.getBytes(StandardCharsets.UTF_8));
        assertEquals("47f0d94bb0d6fb1c4f00265718f6f9902f089b7154967c2d5c6cea261fafc282",
                java.util.HexFormat.of().formatHex(digest));
        assertEquals(SpyrrowSourceSemantics.setOrder(genes, SpyrrowSourceSemantics.HashProfile.CPYTHON_311),
                SpyrrowSourceSemantics.setOrder(genes));
    }
}

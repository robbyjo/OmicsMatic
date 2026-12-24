/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/** Exercise projection through the user-facing command, keeping the reference map fixed. */
class UmapProjectTest {
    @TempDir Path dir;

    private static final String HEADER = "obs_id\tPC1\tPC2\n";
    private static final String REF = HEADER + "01\t0\t0\n1\t2\t0\nz\t6\t0\nm\t11\t0\na\t20\t0\n";
    private static final String QUERY = HEADER + "q9\t0\t0\nq1\t9\t0\nq7\t16\t0\n";
    private static final String EMB = "obs_id\tUMAP1\tUMAP2\n"
            + "01\t13\t-4\n1\t7\t5\nz\t-2\t-6\nm\t-19\t21\na\t9\t3\n";
    private static final String AXIS = "obs_id\t01\t1\tz\tm\ta\n";
    private static final String SQUARE = AXIS + "01\t0\t2\t6\t11\t20\n1\t2\t0\t4\t9\t18\n"
            + "z\t6\t4\t0\t5\t14\nm\t11\t9\t5\t0\t9\na\t20\t18\t14\t9\t0\n";
    private static final String RECT = AXIS + "q9\t0\t2\t6\t11\t20\nq1\t9\t7\t3\t2\t11\nq7\t16\t14\t10\t5\t4\n";
    private static final List<String> OUTPUTS = List.of("neighbors.tsv", "bandwidths.tsv", "initial.tsv", "results.tsv");

    private String input(String name, String content) throws IOException {
        Path file = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
                stream.write(content.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(file, content);
        return file.toString();
    }

    private Path invoke(int exit, String name, String ref, String query, String map, String... extra) throws IOException {
        Path out = dir.resolve(name);
        boolean existing = Files.exists(out);
        var args = new ArrayList<>(List.of("--method", "umap", "--engine", "java", "--no-config", "--no-log",
                "--neighbors", "3", "--epochs", "12", "--out", out.toString()));
        if (ref != null) args.addAll(List.of("--matrix", ref));
        if (query != null) args.addAll(List.of("--query", query));
        if (map != null) args.addAll(List.of("--reference-embedding", map));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(exit, CellEmbeddingCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (exit != 0) {
            String code = exit == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(code), log::toString);
            if (!existing) {
                for (String file : OUTPUTS) assertFalse(Files.exists(out.resolve(file)), file);
                if (exit == 3) {
                    String notices = Files.readString(out.resolve("WARNINGS.md"));
                    assertTrue(notices.contains(code) && notices.contains("Restore"), notices);
                }
            }
        }
        return out;
    }

    private static void sameProjection(Path first, Path other) throws IOException {
        for (String file : OUTPUTS)
            assertEquals(-1L, Files.mismatch(first.resolve(file), other.resolve(file)), file);
    }

    private static void checkPositions(Path out, int dims, String... ids) throws IOException {
        for (String file : List.of("initial.tsv", "results.tsv")) {
            var lines = Files.readAllLines(out.resolve(file));
            assertEquals(ids.length + 1, lines.size());
            assertEquals("obs_id\tUMAP1\tUMAP2" + (dims == 3 ? "\tUMAP3" : ""), lines.get(0));
            for (int i = 0; i < ids.length; i++) {
                String[] row = lines.get(i + 1).split("\t", -1);
                assertEquals(dims + 1, row.length);
                assertEquals(ids[i], row[0]);
                for (int j = 1; j <= dims; j++) assertTrue(Double.isFinite(Double.parseDouble(row[j])));
            }
        }
    }

    @Test void queryUsesAllThreeReferenceSlotsAndDoesNotSuppressTheDiagonal() throws IOException {
        Path out = invoke(0, "project", input("ref.tsv", REF), input("query.tsv", QUERY), input("map.tsv", EMB));
        checkPositions(out, 2, "q9", "q1", "q7");
        var rows = Files.readAllLines(out.resolve("neighbors.tsv"));
        assertEquals("obs_id\trank\tneighbor\tdistance\tweight\tretained", rows.get(0));
        assertEquals(10, rows.size());
        String[] ids = {"q9", "q1", "q7"};
        String[] nearest = {"01", "1", "z", "m", "z", "1", "a", "m", "z"};
        int[] expected = {0, 2, 6, 2, 3, 7, 4, 5, 10};
        for (int i = 0; i < ids.length; i++) {
            double[] weights = new double[3];
            for (int r = 0; r < 3; r++) {
                int index = 3*i + r;
                String[] row = rows.get(index + 1).split("\t", -1);
                assertEquals(6, row.length);
                assertEquals(ids[i], row[0]);
                assertEquals(r + 1, Integer.parseInt(row[1]));
                assertEquals(nearest[index], row[2]);
                assertEquals(expected[index], Double.parseDouble(row[3]));
                weights[r] = Double.parseDouble(row[4]);
                assertTrue(weights[r] > 0 && weights[r] <= 1);
            }
            // Rank one contributes a membership, but only the other two set the bandwidth.
            assertEquals(Math.log(3) / Math.log(2), weights[1] + weights[2], 3e-5);
            if (i == 0) assertEquals(1, weights[0]);
        }
        String[] exact = Files.readAllLines(out.resolve("initial.tsv")).get(1).split("\t");
        assertEquals(13, Double.parseDouble(exact[1]));
        assertEquals(-4, Double.parseDouble(exact[2]));
    }

    @Test void rectangularDistancesAndFeaturesGiveTheSameProjection() throws IOException {
        String ref = input("r.tsv", REF);
        String query = input("q.tsv", QUERY);
        String map = input("map.tsv", EMB);
        Path first = invoke(0, "features", ref, query, map);
        Path again = invoke(0, "repeat", ref, query, map, "--transform-seed", "42");
        Path distances = invoke(0, "distances", input("d.tsv", SQUARE), input("qd.tsv", RECT), map,
                "--metric", "precomputed", "--transform-seed", "42");
        sameProjection(first, again);
        sameProjection(first, distances);
        assertEquals(REF, Files.readString(Path.of(ref)));
        assertEquals(QUERY, Files.readString(Path.of(query)));
        assertEquals(EMB, Files.readString(Path.of(map)));
    }

    @Test void singleGzippedQueryUsesNativeThreeDimensionalFitWithoutChangingIt() throws IOException {
        String ref = input("ref.tsv.gz", HEADER + "a\t1\t1\nb\t2\t1\nc\t1\t4\nd\t3\t4\ne\t4\t2.5\n");
        String query = input("new.tsv.gz", HEADER + "only\t5\t2\n");
        Path fit = invoke(0, "fit", ref, null, null, "--components", "3", "--metric", "cosine",
                "--seed", "42", "--init", "random");
        Path map = fit.resolve("results.tsv");
        byte[] before = Files.readAllBytes(map);
        Path projected = invoke(0, "one", ref, query, map.toString(), "--components", "3",
                "--metric", "cosine", "--transform-seed", "7");
        checkPositions(projected, 3, "only");
        assertEquals(4, Files.readAllLines(projected.resolve("neighbors.tsv")).size());
        assertArrayEquals(before, Files.readAllBytes(map));
    }

    @Test void queryColumnsAndRowsMustMatchTheDeclaredRepresentation() throws IOException {
        String ref = input("ref.tsv", REF);
        String map = input("map.tsv", EMB);
        int i = 0;
        for (String bad : List.of(HEADER, QUERY.replace("PC1\tPC2", "PC2\tPC1"), QUERY.replace("PC1", "PC3"),
                QUERY.replace("q9", "q7"), QUERY.replace("16\t0", "16"), QUERY.replace("16\t0", "NaN\t0"),
                "obs_id\tPC1\nq9\t0\n")) {
            invoke(2, "features-" + i++, ref, input("q.tsv", bad), map);
        }
        String square = input("d.tsv", SQUARE);
        for (String bad : List.of(RECT.replace("01\t1", "1\t01"), RECT.replace("\tz\t", "\tother\t"),
                RECT.replace("9\t7\t3", "9\t-7\t3"), RECT.replace("14\t10", "14"),
                RECT.replace("14\t10", "NaN\t10"))) {
            invoke(2, "distances-" + i++, square, input("q.tsv", bad), map, "--metric", "precomputed");
        }
        invoke(2, "reference-axis", input("bad.tsv", SQUARE.replace("01\t1\tz", "1\t01\tz")),
                input("q.tsv", RECT), map, "--metric", "precomputed");
    }

    @Test void embeddingMustMatchReferenceIdsAndDimensions() throws IOException {
        String ref = input("ref.tsv", REF);
        String query = input("q.tsv", QUERY);
        int i = 0;
        for (String bad : List.of(EMB.replace("01\t13", "unknown\t13"), EMB.replace("01\t13", "1\t13"),
                EMB.replace("01\t13\t-4\n1\t7\t5", "1\t7\t5\n01\t13\t-4"),
                EMB.replace("UMAP1\tUMAP2", "UMAP2\tUMAP1"), EMB.replace("m\t-19\t21\n", ""),
                EMB.replace("13\t-4", "13\tNaN"), EMB + "extra\t1\t2\n")) {
            invoke(2, "mismatch-" + i++, ref, query, input("map.tsv", bad));
        }
        invoke(2, "dimensions", ref, query, input("map.tsv", EMB), "--components", "3");
    }

    @Test void incompleteAndMixedProjectionOptionsFailClosed() throws IOException {
        String ref = input("ref.tsv", REF);
        String query = input("q.tsv", QUERY);
        String map = input("map.tsv", EMB);
        invoke(2, "no-map", ref, query, null);
        invoke(2, "no-query", ref, null, map);
        invoke(2, "no-matrix", null, query, map);
        invoke(2, "init", ref, query, map, "--init", "random");
        invoke(2, "seed", ref, query, map, "--seed", "42");
        invoke(2, "mix", ref, query, map, "--set-op-mix-ratio", "0.5");
        invoke(2, "knn", ref, query, map, "--knn", query, "--knn-mode", "umap-learn");
        invoke(2, "graph", ref, query, map, "--nodes", ref, "--graph", query);
        invoke(2, "bad-seed", ref, query, map, "--transform-seed", "-1");
        invoke(2, "large-seed", ref, query, map, "--transform-seed", "4294967296");
    }

    @ParameterizedTest
    @ValueSource(strings = {"ref.tsv", "query.tsv", "map.tsv"})
    void missingInputsRequireRestorationAndNoCoordinates(String absent) throws IOException {
        String ref = input("ref.tsv", REF);
        String query = input("query.tsv", QUERY);
        String map = input("map.tsv", EMB);
        Files.delete(dir.resolve(absent));
        invoke(3, "missing", ref, query, map);
    }

    @Test void retryCannotReplaceExistingProjection() throws IOException {
        String ref = input("ref.tsv", REF);
        String query = input("query.tsv", QUERY);
        String map = input("map.tsv", EMB);
        Path out = invoke(0, "run", ref, query, map);
        byte[] original = Files.readAllBytes(out.resolve("results.tsv"));
        invoke(2, "run", ref, query, map, "--transform-seed", "73");
        assertArrayEquals(original, Files.readAllBytes(out.resolve("results.tsv")));
    }
}

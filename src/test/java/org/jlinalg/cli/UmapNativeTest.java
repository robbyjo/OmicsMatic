/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class UmapNativeTest {
    @TempDir Path directory;
    private static final String MATRIX = "obs_id\tPC1\tPC2\n"
            + "a\t1\t2\nb\t2\t1\nc\t2\t3\nd\t4\t3\ne\t5\t5\nf\t6\t4\ng\t8\t4\nh\t9\t2\n";
    private static final String NODES = "obs_id\na\nb\nc\nd\ne\nf\ng\nh\n";
    private static final String EDGES = "source\ttarget\tweight\n";

    private String file(String name, String text) throws IOException {
        return Files.writeString(directory.resolve(name), text).toString();
    }

    private Path run(int expected, String name, String... options) {
        Path out = directory.resolve(name);
        var args = new ArrayList<>(List.of("--no-config", "--no-log", "--method", "umap", "--engine", "java", "--seed", "42",
                "--epochs", "50", "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(expected, CellEmbeddingCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertFalse(bytes.toString().isBlank());
        }
        return out;
    }

    private static void checkResults(Path out, int dimensions, boolean isolate) throws IOException {
        List<String> rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(9, rows.size());
        assertEquals("obs_id\tUMAP1\tUMAP2" + (dimensions == 3 ? "\tUMAP3" : ""), rows.get(0));
        for (int i = 1; i <= 8; i++) {
            String[] fields = rows.get(i).split("\t", -1);
            assertEquals(dimensions + 1, fields.length);
            assertEquals(String.valueOf((char)('a' + i - 1)), fields[0]);
            for (int j = 1; j <= dimensions; j++) {
                if (isolate && i == 8) assertEquals("NA", fields[j]);
                else assertTrue(Double.isFinite(Double.parseDouble(fields[j])));
            }
        }
    }

    @Test void defaultSpectralIsSeededAndWritesReusableGraph() throws IOException {
        String matrix = file("x.tsv", MATRIX);
        Path first = run(0, "first", "--matrix", matrix, "--neighbors", "4");
        Path second = run(0, "second", "--matrix", matrix, "--neighbors", "4", "--metric", "euclidean",
                "--init", "spectral");
        checkResults(first, 2, false);
        for (String name : List.of("results.tsv", "graph.tsv", "initial.tsv", "bandwidths.tsv"))
            assertEquals(-1L, Files.mismatch(first.resolve(name), second.resolve(name)), name);
        assertEquals(9, Files.readAllLines(first.resolve("bandwidths.tsv")).size());
        String nodes = file("bbknn.tsv", "cell\tbatch\na\tX\nb\tX\nc\tX\nd\tX\ne\tY\nf\tY\ng\tY\nh\tY\n");
        Path graph = run(0, "again", "--nodes", nodes, "--graph", first.resolve("graph.tsv").toString(),
                "--init", "random");
        checkResults(graph, 2, false);
        assertFalse(Files.exists(graph.resolve("bandwidths.tsv")));
        assertEquals(Files.readAllLines(first.resolve("graph.tsv")), Files.readAllLines(graph.resolve("graph.tsv")));
    }

    @Test void precomputedAndFeatureRunsAgreeOnBandwidthsGraphAndLayout() throws IOException {
        int[] x = {1,1,4,7,12,15,19,27};
        var features = new StringBuilder("obs_id\tx\n");
        var distances = new StringBuilder("obs_id\ta\tb\tc\td\te\tf\tg\th\n");
        for (int i = 0; i < x.length; i++) {
            char name = (char)('a' + i);
            features.append(name).append('\t').append(x[i]).append('\n');
            distances.append(name);
            for (int value : x) distances.append('\t').append(Math.abs(x[i] - value));
            distances.append('\n');
        }
        Path first = run(0, "features", "--matrix", file("features.tsv", features.toString()),
                "--neighbors", "4", "--init", "random");
        Path second = run(0, "distances", "--matrix", file("distances.tsv", distances.toString()),
                "--neighbors", "4", "--init", "random", "--metric", "precomputed");
        checkResults(second, 2, false);
        for (String name : List.of("results.tsv", "nodes.tsv", "graph.tsv", "initial.tsv", "bandwidths.tsv"))
            assertEquals(-1L, Files.mismatch(first.resolve(name), second.resolve(name)), name);
        String manifest = Files.readString(second.resolve("manifest.yaml"));
        assertTrue(manifest.contains("metric: precomputed"));
        assertTrue(manifest.contains("distance_cells: 64"));
    }

    @Test void precomputedNeedsSquareInputAndMatchingOrderedAxes() throws IOException {
        String header = "obs_id\ta\tb\tc\n";
        String rows = "a\t0\t1\t2\nb\t1\t0\t3\nc\t2\t3\t0\n";
        int i = 0;
        for (String malformed : List.of("obs_id\tb\ta\tc\n" + rows, "obs_id\ta\tb\tb\n" + rows,
                header + rows.replace("b\t", "a\t"), header + rows.replace("c\t", "other\t"),
                header + rows.substring(0, rows.indexOf('c')), header + rows + "d\t1\t2\t3\n",
                header + rows.replace("c\t2\t3", "c\t2"), header + rows.replace("a\t0", "a\t0.1"),
                header + rows.replace("b\t1", "b\t9"), header + rows.replace("c\t2", "c\tNaN"),
                header + rows.replace("\t1", "\t-1"))) {
            String name = "invalid-distance-" + i++;
            Path out = run(2, name, "--matrix", file(name + ".tsv", malformed), "--metric", "precomputed");
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(out.resolve("graph.tsv")));
        }
    }

    @Test void precomputedLimitIsCheckedBeforeReadingRows() throws IOException {
        StringBuilder header = new StringBuilder("obs_id");
        for (int i = 0; i <= 4000; i++) header.append('\t').append(i);
        Path out = run(2, "too-big", "--matrix", file("too-big.tsv", header + "\n"),
                "--metric", "precomputed");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("16 million cells"));
    }

    @Test void precomputedWorkCountsDistanceCellsRatherThanFeaturesPerPair() throws IOException {
        // 740^2 distance values, but 202 million feature comparisons if treated as coordinates.
        int n = 740;
        Path path = directory.resolve("pairwise.tsv");
        try (var writer = Files.newBufferedWriter(path)) {
            writer.write("cell");
            for (int j = 0; j < n; j++) writer.write("\t" + j);
            writer.write("\n");
            for (int i = 0; i < n; i++) {
                var row = new StringBuilder().append(i);
                for (int j = 0; j < n; j++) row.append('\t').append(Math.abs(i-j));
                writer.write(row.append('\n').toString());
            }
        }
        Path out = run(0, "pairwise", "--matrix", path.toString(), "--metric", "precomputed",
                "--neighbors", "3", "--init", "random");
        assertEquals(n+1, Files.readAllLines(out.resolve("results.tsv")).size());
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("distance_cells: 547600"));
    }

    @Test void precomputedIsAnExplicitJavaMatrixOptionOnly() throws IOException {
        assertTrue(CellEmbeddingCli.help().contains("--metric precomputed"));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            assertEquals(2, CellEmbeddingCli.run(new String[]{"--method","umap","--metric","precomputed",
                    "--matrix",file("features.tsv", MATRIX),"--out",directory.resolve("python").toString()},
                    stream,stream));
        }
        assertTrue(messages.toString().contains("native UMAP"));
        assertFalse(Files.exists(directory.resolve("python")));
        run(2, "graph-distance", "--nodes", file("nodes.tsv", NODES), "--graph",
                file("edges.tsv", EDGES + "a\tb\t1\n"), "--metric", "precomputed");
    }

    @Test void cosineAndCustomCurveWithThreeComponents() throws IOException {
        String matrix = file("x.tsv", MATRIX);
        Path out = run(0, "cosine", "--matrix", matrix, "--neighbors", "4", "--metric", "cosine",
                "--init", "random", "--components", "3", "--min-dist", "0.25", "--spread", "1.2",
                "--negative-sample-rate", "3", "--repulsion-strength", "1.1", "--learning-rate", "0.8",
                "--local-connectivity", "0.75", "--set-op-mix-ratio", "0.6");
        checkResults(out, 3, false);
    }

    @Test void suppliedCoordinatesAreMatchedById() throws IOException {
        String matrix = file("x.tsv", MATRIX);
        String header = "obs_id\tUMAP1\tUMAP2\n";
        List<String> points = new ArrayList<>(List.of("a\t1\t1", "b\t1\t3", "c\t3\t4", "d\t5\t2",
                "e\t8\t9", "f\t9\t6", "g\t8\t5", "h\t7\t2"));
        Path first = run(0, "ordered", "--matrix", matrix, "--neighbors", "4", "--init", "supplied",
                "--initial", file("ordered.tsv", header + String.join("\n", points) + "\n"));
        java.util.Collections.reverse(points);
        Path second = run(0, "reversed", "--matrix", matrix, "--neighbors", "4", "--init", "supplied",
                "--initial", file("reversed.tsv", header + String.join("\n", points) + "\n"));
        checkResults(second, 2, false);
        for (String name : List.of("initial.tsv", "results.tsv"))
            assertEquals(-1L, Files.mismatch(first.resolve(name), second.resolve(name)), name);
        points.set(0, points.get(1));
        run(2, "duplicate-init", "--matrix", matrix, "--neighbors", "4", "--init", "supplied",
                "--initial", file("bad-init.tsv", header + String.join("\n", points) + "\n"));
    }

    @Test void matrixMarketSymmetricAndGeneralPreserveIsolate() throws IOException {
        String nodes = file("nodes.tsv", NODES);
        String header = "%%MatrixMarket matrix coordinate real ";
        String lower = "2 1 1\n3 2 1\n4 3 1\n5 4 1\n6 5 1\n7 6 1\n";
        String upper = "1 2 1\n2 3 1\n3 4 1\n4 5 1\n5 6 1\n6 7 1\n";
        Path symmetric = run(0, "symmetric", "--nodes", nodes, "--init", "random", "--graph",
                file("sym.mtx", header + "symmetric\n8 8 6\n" + lower));
        Path general = run(0, "general", "--nodes", nodes, "--init", "random", "--graph",
                file("general.mtx", header + "general\n8 8 12\n" + lower + upper));
        checkResults(symmetric, 2, true);
        checkResults(general, 2, true);
        assertEquals(-1L, Files.mismatch(symmetric.resolve("graph.tsv"), general.resolve("graph.tsv")));
        assertFalse(Files.readString(symmetric.resolve("WARNINGS.md")).isBlank());
        run(2, "asymmetric", "--nodes", nodes, "--init", "random", "--graph",
                file("bad.mtx", header + "general\n8 8 6\n" + lower));
    }

    @Test void malformedGraphsAndIncompatibleOptionsFailWithoutResults() throws IOException {
        String nodes = file("nodes.tsv", NODES);
        String matrix = file("x.tsv", MATRIX);
        int count = 0;
        for (String bad : List.of("b\ta\t0.7", "a\tz\t1", "a\ta\t1", "a\tc\tNaN", "b\tc\t-1")) {
            String name = "bad" + ++count;
            run(2, name, "--nodes", nodes, "--init", "random", "--graph",
                    file(name + ".tsv", EDGES + "a\tb\t0.7\n" + bad + "\n"));
        }
        String graph = file("edges.tsv", EDGES + "a\tb\t1\nb\tc\t1\n");
        run(2, "duplicate", "--nodes", file("duplicate.tsv", NODES.replace("h\n", "g\n")), "--graph", graph);
        run(2, "conflict", "--nodes", nodes, "--graph", graph, "--matrix", matrix);
        run(2, "curve", "--matrix", matrix, "--neighbors", "4", "--min-dist", "2", "--spread", "1");
        run(2, "init", "--matrix", matrix, "--neighbors", "4", "--init", "supplied");
        run(2, "invalid-matrix", "--matrix", file("bad.tsv", MATRIX.replace("h\t", "a\t")), "--neighbors", "4");
    }

    @Test void unavailableFileSkipsWithProminentAction() throws IOException {
        Path out = run(3, "missing", "--matrix", directory.resolve("missing.tsv").toString(), "--neighbors", "4");
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIPPED"));
        assertTrue(warning.contains("Required action"));
    }

    private static final String KNN = "cell\trank\tneighbor\tdistance\n"
            + "01\t1\t1\t0.2\n01\t2\tb\t0.5\n01\t3\tz\t0.7\n"
            + "1\t1\tb\t0.2\n1\t2\tz\t0.5\n1\t3\tq\t0.7\n"
            + "b\t1\tz\t0.2\nb\t2\tq\t0.5\nb\t3\t01\t0.7\n"
            + "z\t1\tq\t0.2\nz\t2\t01\t0.5\nz\t3\t1\t0.7\n"
            + "q\t1\t01\t0.2\nq\t2\t1\t0.5\nq\t3\tb\t0.7\n";

    @Test void uwotRetainsRankOneButSkipsItWhenFindingTheBandwidth() throws IOException {
        String table = file("ranks.tsv",KNN);
        Path out = run(0,"uwot","--knn",table,"--knn-mode","uwot");
        assertEquals(List.of("obs_id","01","1","b","z","q"),Files.readAllLines(out.resolve("nodes.tsv")));
        List<String> edges = Files.readAllLines(out.resolve("graph.tsv"));
        assertEquals(11, edges.size());
        assertTrue(edges.contains("01\t1\t1.0"));
        assertEquals(0.9590862,Double.parseDouble(edges.get(2).split("\t")[2]),2e-7);
        List<String> bands = Files.readAllLines(out.resolve("bandwidths.tsv"));
        for (String line : bands.subList(1,bands.size())) {
            String[] fields = line.split("\t");
            assertEquals(0.2,Double.parseDouble(fields[2]));
            assertEquals(1.70721435546875,Double.parseDouble(fields[1]));
        }
        Path replay = run(0,"replay","--nodes",out.resolve("nodes.tsv").toString(),
                "--graph",out.resolve("graph.tsv").toString());
        assertEquals(-1,Files.mismatch(out.resolve("results.tsv"),replay.resolve("results.tsv")));
        Path learn = run(0,"learn","--knn",table,"--knn-mode","umap-learn");
        assertNotEquals(-1,Files.mismatch(out.resolve("graph.tsv"),learn.resolve("graph.tsv")));
        assertEquals("source\ttarget\tweight",edges.get(0));
    }

    @Test void implicitSelfMatchesExactSearchIncludingZeroDistanceAndTies() throws IOException {
        int[] x = {1,1,4,7,12,15,19,27};
        StringBuilder matrix = new StringBuilder("obs_id\tx\n");
        StringBuilder knn = new StringBuilder("cell\trank\tneighbor\tdistance\n");
        for (int i = 0; i < x.length; i++) {
            char id = (char)('a'+i);
            matrix.append(id).append('\t').append(x[i]).append('\n');
            List<Integer> others = new ArrayList<>();
            for (int j = 0; j < x.length; j++) if (i != j) others.add(j);
            int query = x[i];
            others.sort(java.util.Comparator.comparingInt(j -> Math.abs(query-x[j])));
            for (int rank = 1; rank <= 3; rank++) {
                int j = others.get(rank-1);
                knn.append(id).append('\t').append(rank).append('\t').append((char)('a'+j))
                        .append('\t').append(Math.abs(query-x[j])).append('\n');
            }
        }
        Path a = run(0,"exact","--matrix",file("points.tsv",matrix.toString()),"--neighbors","4",
                "--local-connectivity","0.6","--set-op-mix-ratio","0.35","--components","3");
        Path b = run(0,"import","--knn",file("near.tsv",knn.toString()),"--knn-mode","umap-learn",
                "--local-connectivity","0.6","--set-op-mix-ratio","0.35","--components","3");
        checkResults(b,3,false);
        for (String name : List.of("bandwidths.tsv","graph.tsv","nodes.tsv","initial.tsv","results.tsv"))
            assertEquals(-1,Files.mismatch(a.resolve(name),b.resolve(name)),name);
    }

    @Test void degenerateBandwidthIsReported() throws IOException {
        String zero = KNN.replace("0.2","0").replace("0.5","0").replace("0.7","0");
        Path out = run(0,"ties","--knn",file("zero.tsv",zero),"--knn-mode","uwot","--init","random");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("did not converge for 5 cells"));
        assertTrue(Files.readAllLines(out.resolve("bandwidths.tsv")).contains("01\t1.0\t0.0"));
    }

    @Test void rejectInvalidRanksDistancesAndIdentifiersBeforeLayout() throws IOException {
        int i = 0;
        for (String bad : List.of(KNN.replace("distance","weight"), KNN.replace("01\t2","01\t3"),
                KNN.replace("1\t1\t0.2","1\t01\t0.2"), KNN.replace("2\tb\t0.5","2\t1\t0.5"),
                KNN.replace("01\t2\tb","01\t2\tmissing"), KNN.replace("0.2","-1e-80"),
                KNN.replace("0.5","NaN"), KNN.replace("0.7","1e90"), KNN.replace("0.5","0.1"),
                KNN.replace("q\t3\tb\t0.7\n",""), KNN.replace("1\t3\tq\t0.7\n",""),
                KNN + KNN.substring(KNN.indexOf('\n')+1))) {
            String name = "reject" + i++;
            run(2,name,"--knn",file(name+".tsv",bad),"--knn-mode","uwot");
        }
    }

    @Test void requireExplicitConventionAndNoConflictingInput() throws IOException {
        String table = file("ranked.tsv",KNN);
        run(2,"absent","--knn",table);
        run(2,"unknown","--knn",table,"--knn-mode","default");
        run(2,"matrix","--matrix",file("features.tsv",MATRIX),"--knn-mode","uwot");
        for (String key : List.of("matrix","nodes","graph","neighbors","metric"))
            run(2,key+"-extra","--knn",table,"--knn-mode","uwot","--"+key,"4");
        Path skip = run(3,"missing","--knn",directory.resolve("absent.tsv").toString(),"--knn-mode","uwot");
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("Required action"));
    }
}

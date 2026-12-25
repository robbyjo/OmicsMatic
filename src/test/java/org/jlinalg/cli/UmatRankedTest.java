/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class UmatRankedTest {
    @TempDir Path root;
    private Path nodes, stages, order, matrix, manifest, first, second;
    private static final String NODES = "obs_id\na\nb\nc\nd\ne\nf\ng\nh\ni\n";
    // The node order interleaves all three stages. The stage order is deliberately nonlexical.
    private static final String STAGES = "obs_id\tstage_id\n"
            + "a\tE\nb\tM\nc\tL\nd\tE\ne\tM\nf\tL\ng\tE\nh\tM\ni\tL\n";
    private static final String MATRIX = "obs_id\tPC1\tPC2\n"
            + "a\t0\t0\nb\t2\t0\nc\t5\t0\nd\t8\t0\ne\t17\t0\n"
            + "f\t24\t0\ng\t31\t0\nh\t52\t0\ni\t65\t0\n";
    private static final String HEADER = "left_stage\tright_stage\tpath\n";
    private static final String EM = "E\tM\tranks/em.tsv\n";
    private static final String ML = "M\tL\tranks/ml.tsv\n";
    private static final String KNN = "cell\trank\tneighbor\tdistance\n";
    // Distances computed in each two-stage subset, independently of the Java neighbor search.
    // In particular b has neighbors (a,d) on the left and (c,e) on the right.
    private static final String LEFT = KNN
            + "a\t1\tb\t2\na\t2\td\t8\n"
            + "b\t1\ta\t2\nb\t2\td\t6\n"
            + "d\t1\tb\t6\nd\t2\ta\t8\n"
            + "e\t1\td\t9\ne\t2\tg\t14\n"
            + "g\t1\te\t14\ng\t2\th\t21\n"
            + "h\t1\tg\t21\nh\t2\te\t35\n";
    private static final String RIGHT = KNN
            + "b\t1\tc\t3\nb\t2\te\t15\n"
            + "c\t1\tb\t3\nc\t2\te\t12\n"
            + "e\t1\tf\t7\ne\t2\tc\t12\n"
            + "f\t1\te\t7\nf\t2\tc\t19\n"
            + "h\t1\ti\t13\nh\t2\tf\t28\n"
            + "i\t1\th\t13\ni\t2\tf\t41\n";

    @BeforeEach void inputs() throws IOException {
        nodes = Files.writeString(root.resolve("nodes.tsv"), NODES);
        stages = Files.writeString(root.resolve("stages.tsv"), STAGES);
        order = Files.writeString(root.resolve("order.txt"), "E\nM\nL\n");
        matrix = Files.writeString(root.resolve("matrix.tsv"), MATRIX);
        Path folder = Files.createDirectory(root.resolve("pair data"));
        Path ranks = Files.createDirectory(folder.resolve("ranks"));
        first = Files.writeString(ranks.resolve("em.tsv"), LEFT);
        second = Files.writeString(ranks.resolve("ml.tsv"), RIGHT);
        manifest = Files.writeString(folder.resolve("pairs.tsv"), HEADER + EM + ML);
    }

    private Path run(String name, int expected, boolean exact, boolean graphOnly, String... options) throws IOException {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("--method", "umat", "--engine", "java", "--neighbors", "3",
                "--stages", stages.toString(), "--stage-order", order.toString(), "--out", out.toString()));
        if (exact) args.addAll(List.of("--matrix", matrix.toString()));
        else args.addAll(List.of("--nodes", nodes.toString(), "--pair-knn", manifest.toString()));
        if (graphOnly) args.addAll(List.of("--graph-only", "true"));
        else args.addAll(List.of("--init", "random", "--epochs", "30", "--seed", "42"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, CellEmbeddingCli.run(args.toArray(String[]::new), stream, stream),
                    () -> name + "\n" + log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), () -> name + "\n" + log.toString(UTF_8));
            for (String product : List.of("work", "graph.tsv", "nodes.tsv", "distances.tsv", "pairs.tsv", "results.tsv"))
                assertFalse(Files.exists(out.resolve(product)), name + " " + product);
            if (Files.exists(out)) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code), name);
        }
        return out;
    }

    private void invalid(String name) throws IOException {
        run(name, 2, false, true);
    }

    @Test void relativePairRanksReproduceMatrixGraphDistancesAndSeededLayout() throws IOException {
        Path exact = run("exact", 0, true, false);
        Path ranked = run("ranked", 0, false, false);
        for (String file : List.of("nodes.tsv", "distances.tsv", "graph.tsv", "results.tsv")) {
            assertTrue(Files.readAllLines(exact.resolve(file)).size() > 1, file);
            assertEquals(-1L, Files.mismatch(exact.resolve(file), ranked.resolve(file)), file);
        }
        assertEquals(NODES.lines().toList(), Files.readAllLines(ranked.resolve("nodes.tsv")));
        var layout = Files.readAllLines(ranked.resolve("results.tsv"));
        assertEquals(10, layout.size());
        for (int i = 1; i < layout.size(); i++) {
            String[] fields = layout.get(i).split("\t", -1);
            assertEquals(String.valueOf((char) ('a' + i - 1)), fields[0]);
            assertTrue(Double.isFinite(Double.parseDouble(fields[1])));
            assertTrue(Double.isFinite(Double.parseDouble(fields[2])));
        }
    }

    @Test void graphOnlyPreservesBothPairsWithoutLayout() throws IOException {
        Path full = run("full", 0, false, false);
        Path graph = run("graph", 0, false, true);
        for (String file : List.of("nodes.tsv", "distances.tsv", "graph.tsv"))
            assertEquals(-1L, Files.mismatch(full.resolve(file), graph.resolve(file)), file);
        var pairs = Files.readAllLines(graph.resolve("pairs.tsv"));
        assertEquals(3, pairs.size());
        assertTrue(List.of(pairs.get(1).split("\t")).containsAll(List.of("E", "M")), pairs.get(1));
        assertTrue(List.of(pairs.get(2).split("\t")).containsAll(List.of("M", "L")), pairs.get(2));
        assertFalse(Files.exists(graph.resolve("results.tsv")));
    }

    @Test void manifestMustNameEveryConsecutivePairOnceInTheDeclaredOrder() throws IOException {
        Files.writeString(manifest, HEADER + ML + EM);
        invalid("reversed");
        Files.writeString(manifest, HEADER + EM);
        invalid("incomplete");
        Files.writeString(manifest, HEADER + EM + EM);
        invalid("repeated");
        Files.writeString(manifest, HEADER + EM + ML + EM);
        invalid("extra");
        Files.writeString(manifest, HEADER + EM.replace("E\tM", "E\tL") + ML);
        invalid("nonadjacent");
        Files.writeString(manifest, HEADER + EM + ML.replace("ml.tsv", "em.tsv"));
        invalid("wrong-reference");
    }

    @Test void queriesMustBeExactlyThePairSubsetInNodeOrder() throws IOException {
        String b = "b\t1\tc\t3\nb\t2\te\t15\n";
        String c = "c\t1\tb\t3\nc\t2\te\t12\n";
        Files.writeString(second, RIGHT.replace(b + c, c + b));
        invalid("query-order");
        Files.writeString(second, RIGHT.replace(b, ""));
        invalid("missing-query");
        Files.writeString(second, RIGHT.replace("i\t", "a\t"));
        invalid("outside-stage");
        Files.writeString(second, RIGHT.replace("i\t", "unknown\t"));
        invalid("unknown-query");
    }

    @Test void rejectBadLinksRanksAndDistancesIncludingErrorsInTheLastPair() throws IOException {
        String row = "i\t2\tf\t41";
        for (String[] bad : List.of(
                new String[]{"self", "i\t2\ti\t41"},
                new String[]{"duplicate", "i\t2\th\t41"},
                new String[]{"outside", "i\t2\ta\t41"},
                new String[]{"unknown", "i\t2\tx\t41"},
                new String[]{"rank-gap", "i\t3\tf\t41"},
                new String[]{"unsorted", "i\t2\tf\t12"},
                new String[]{"nonfinite", "i\t2\tf\tNaN"},
                new String[]{"negative", "i\t2\tf\t-1"})) {
            Files.writeString(second, RIGHT.replace(row, bad[1]));
            invalid(bad[0]);
        }
    }

    @Test void rankWidthMustBeKMinusOneForEveryQuery() throws IOException {
        Files.writeString(first, LEFT.replace("h\t2\te\t35\n", ""));
        invalid("short-last-row");
        String[] third = {"e\t17", "e\t15", "e\t9", "b\t15", "d\t23", "d\t44"};
        var wider = new StringBuilder(KNN);
        int i = 0;
        for (String row : LEFT.lines().skip(1).toList()) {
            wider.append(row).append('\n');
            if (row.contains("\t2\t")) wider.append(row.charAt(0)).append("\t3\t").append(third[i++]).append('\n');
        }
        assertEquals(6, i);
        Files.writeString(first, wider);
        invalid("uniform-too-wide");
    }

    @Test void rejectAmbiguousInputsAndInvalidStageMembership() throws IOException {
        run("mixed", 2, false, true, "--matrix", matrix.toString());
        Files.writeString(stages, STAGES + "a\tM\n");
        invalid("duplicate-membership");
        Files.writeString(stages, STAGES.replace("i\tL\n", ""));
        invalid("unassigned");
        Files.writeString(stages, STAGES.replace("i\tL", "i\tother"));
        invalid("unknown-stage");
        Files.writeString(stages, STAGES);
        Files.writeString(nodes, NODES + "a\n");
        invalid("duplicate-node");
    }

    @Test void missingSecondFileSkipsTheEntireAnalysis() throws IOException {
        Files.writeString(manifest, HEADER + EM + ML.replace("ml.tsv", "missing.tsv"));
        run("missing-file", 3, false, false);
    }
}

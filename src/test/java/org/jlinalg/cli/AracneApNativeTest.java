/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AracneApNativeTest {
    @TempDir Path directory;

    private Path file(String name, String contents) throws IOException {
        return Files.writeString(directory.resolve(name), contents);
    }

    private int run(String op, String dest, String... flags) {
        var args = new ArrayList<>(List.of(op, "--out", directory.resolve(dest).toString()));
        args.addAll(List.of(flags));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return AracneApCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void nestedBalancedAndDependentQuadrantsHaveExactInformation() {
        for (int n : List.of(8, 16, 32)) {
            int[] x = IntStream.rangeClosed(1, n).toArray();
            int[] reverse = IntStream.range(0, n).map(i -> n - i).toArray();
            var ap = new AracneApInformation(n);
            assertEquals(Math.log(n / 4.0), ap.mutualInformation(x, x), 1e-14);
            assertEquals(Math.log(n / 4.0), ap.mutualInformation(x, reverse), 1e-14);
        }
        int[] x = IntStream.rangeClosed(1, 16).toArray();
        int[] y = IntStream.range(0, 16).map(i -> (i + 4) % 16 + 1).toArray();
        assertEquals(0, new AracneApInformation(16).mutualInformation(x, y), 1e-14);
    }

    @Test void reusedPairBuffersAreIndependentOfTargetOrderAndRecursionDepth() {
        int[] x = IntStream.range(0, 64).map(i -> 1 + (i * 17) % 64).toArray();
        int[] mixed = java.util.Arrays.stream(x).map(i -> i <= 32 ? 1 + (i - 1) * 11 % 32 : i).toArray();
        int[] swapped = IntStream.range(0, 64).map(i -> 1 + (i + 19) % 64).toArray();
        int[] unstructured = IntStream.range(0, 64).map(i -> 1 + (i * 13) % 64).toArray();
        var estimator = new AracneApInformation(x.length);
        for (int[] target : List.of(mixed, x, swapped, unstructured, x, unstructured, swapped, mixed)) {
            double expected = new AracneApInformation(x.length).mutualInformation(x, target);
            assertEquals(expected, estimator.mutualInformation(x, target), 1e-14);
        }
    }

    @Test void compulsoryFirstSplitForUnequalQuadrantsUsesFullMarginalCounts() {
        int[] x = {1, 2, 3, 4, 5, 6, 7, 8};
        int[] y = {1, 2, 3, 5, 4, 6, 7, 8};
        double expected = 0.75 * Math.log(1.5) + 0.25 * Math.log(0.5);
        assertEquals(expected, new AracneApInformation(8).mutualInformation(x, y), 1e-14);
    }

    @Test void regulatorRestrictionCutoffAndReciprocalScores() throws Exception {
        Path expr = file("expr", "gene\ta\tb\tc\td\te\tf\tg\th\nX\t1\t2\t3\t4\t5\t6\t7\t8\n"
                + "Y\t8\t7\t6\t5\t4\t3\t2\t1\nZ\t1\t2\t3\t4\t5\t6\t7\t8\n");
        Path tfs = file("tfs", "Y\nX\n");
        assertEquals(0, run("infer", "out", "--expression", expr.toString(), "--regulators", tfs.toString(),
                "--mi-threshold", "0.1", "--no-dpi"));
        List<String> edges = Files.readAllLines(directory.resolve("out/network.tsv"));
        assertEquals(5, edges.size());
        assertTrue(Files.readString(directory.resolve("out/WARNINGS.md")).contains("differ materially"));
        assertEquals("Regulator\tTarget\tMI", edges.get(0));
        for (String expected : List.of("X\tY\t", "Y\tX\t", "X\tZ\t", "Y\tZ\t")) {
            assertTrue(edges.contains(expected + Math.log(2)));
        }
        assertEquals(0, run("infer", "empty", "--expression", expr.toString(), "--regulators", tfs.toString(),
                "--mi-threshold", Double.toString(Math.log(2))));
        assertEquals(List.of(AracneApNetwork.HEADER), Files.readAllLines(directory.resolve("empty/network.tsv")));
        assertTrue(Files.readString(directory.resolve("empty/WARNINGS.md")).contains("No edges remain"));
    }

    @Test void dpiNeedsConnectedRegulatorsAndPreservesTiedMinimum() throws Exception {
        Path edges = file("edges", AracneApNetwork.HEADER + "\nA\tB\t0.8\nB\tA\t0.8\nA\tx\t0.6\nB\tx\t0.7\n"
                + "A\ty\t0.5\nB\ty\t0.5\nA\tz\t0.75\nC\tz\t0.1\nA\tw\t0.95\nB\tw\t0.9\n");
        assertEquals(0, run("dpi", "out", "--edges", edges.toString()));
        var kept = Files.readAllLines(directory.resolve("out/network.tsv"));
        assertEquals(10, kept.size());
        assertFalse(kept.contains("A\tx\t0.6"));
        assertTrue(kept.containsAll(List.of("A\ty\t0.5", "B\ty\t0.5", "C\tz\t0.1", "A\tB\t0.8", "B\tw\t0.9")));
    }

    @Test void reciprocalRoundoffRetainsOriginalDirectionalScores() throws Exception {
        double lower = 0.7707146838552288, upper = 0.7707146838552292;
        Path edges = file("rounding", AracneApNetwork.HEADER + "\nA\tB\t" + lower + "\nB\tA\t" + upper
                + "\nA\tx\t0.65\nB\tx\t0.7\n");
        assertEquals(0, run("dpi", "round-out", "--edges", edges.toString()));
        assertEquals(List.of(AracneApNetwork.HEADER, "A\tB\t" + lower, "B\tA\t" + upper, "B\tx\t0.7"),
                Files.readAllLines(directory.resolve("round-out/network.tsv")));
        Path small = file("round-small", AracneApNetwork.HEADER + "\nCEBPD\tTSHZ1\t0.04765949513898882"
                + "\nTSHZ1\tCEBPD\t0.04765949513898704\n");
        assertEquals(0, run("dpi", "small-out", "--edges", small.toString()));
        assertEquals(Files.readAllLines(small), Files.readAllLines(directory.resolve("small-out/network.tsv")));
    }

    @Test void allTrianglesUseCandidatesBeforeAnyEdgeIsRemoved() throws Exception {
        Path edges = file("edges", AracneApNetwork.HEADER + "\nA\tB\t0.8\nB\tC\t0.9\nA\tC\t0.95\nC\tA\t0.95\nC\tB\t0.9\n"
                + "A\tx\t0.6\nB\tx\t0.7\n");
        assertEquals(0, run("dpi", "out", "--edges", edges.toString()));
        var kept = Files.readAllLines(directory.resolve("out/network.tsv"));
        assertFalse(kept.contains("A\tx\t0.6"));
        assertFalse(kept.contains("A\tB\t0.8"));
    }

    @Test void ambiguousInputAndMissingPrerequisitesProduceActionableOutputs() throws Exception {
        Path expr = file("expr", "gene\ta\tb\tc\nX\t1\t1\t3\nY\t1\t2\t3\n");
        Path tfs = file("tfs", "Y\n");
        assertEquals(2, run("infer", "tied", "--expression", expr.toString(), "--regulators", tfs.toString(), "--mi-threshold", "0"));
        assertTrue(Files.readString(directory.resolve("tied/WARNINGS.md")).contains("Tied expression in gene X"));
        assertFalse(Files.exists(directory.resolve("tied/network.tsv")));
        assertEquals(3, run("dpi", "skip", "--edges", directory.resolve("absent").toString()));
        assertTrue(Files.readString(directory.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        Path invalid = file("bad", AracneApNetwork.HEADER + "\nA\tB\t1\nB\tA\t2\n");
        assertEquals(2, run("dpi", "bad-out", "--edges", invalid.toString()));
        assertTrue(Files.readString(directory.resolve("bad-out/WARNINGS.md")).contains("disagree"));
    }

    @Test void rejectsMissingExpressionAndDuplicates() {
        assertThrows(IOException.class, () -> AracneApInformation.ranks("X", new double[]{2, Double.NaN}));
        assertThrows(IOException.class, () -> AracneApInformation.ranks("X", new double[]{-0.0, 0.0}));
    }
}

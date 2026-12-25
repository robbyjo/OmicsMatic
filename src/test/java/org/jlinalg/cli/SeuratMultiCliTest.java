/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SeuratMultiCliTest {
    @TempDir Path dir;
    private Path inputs, manifest, features, anchors, tree;
    private int trial;
    private static final String HEADER = "cell\tg3\tg1\tg2\tg4\textra";
    private static final String MANIFEST = "dataset\tfile\nZ\ta.tsv\nA\tb.tsv\nM\tc.tsv\n";
    private static final String PAIRS = "cell1\tcell2\tscore";
    private static final List<String> OUTPUTS = List.of("integrated.tsv", "anchors.tsv", "tree.tsv",
            "steps.tsv", "pair-counts.tsv", "weights.tsv");
    private static final int[] SIZES = {24, 28, 26};
    private static final int[][] SHIFT = {{0, 0, 0, 0, 0}, {2, -1, 4, 1, -2}, {-3, 1, 3, -1, 4}};
    private final int[][] base = new int[28][5];

    @BeforeEach void inputs() throws IOException {
        inputs = Files.createDirectory(dir.resolve("input files"));
        manifest = Files.writeString(inputs.resolve("list.tsv"), MANIFEST);
        features = Files.writeString(inputs.resolve("genes.tsv"), "feature\ng1\ng2\ng3\ng4\n");
        tree = Files.writeString(inputs.resolve("tree.tsv"), "left\tright\n-1\t-2\n1\t-3\n");
        var rng = new Random(91873);
        for (int[] row : base) for (int j = 0; j < row.length; j++) row[j] = 5 + rng.nextInt(100);
        var pairs = new StringBuilder(PAIRS).append('\n');
        for (int b = 0; b < 3; b++) {
            writeMatrix(b, SIZES[b]);
            for (int a = 0; a < b; a++) {
                for (int i = 0; i < Math.min(SIZES[a], SIZES[b]); i++)
                    pairs.append(cell(a, i)).append('\t').append(cell(b, i)).append("\t1\n");
            }
        }
        anchors = Files.writeString(inputs.resolve("pairs.tsv"), pairs);
    }

    private static String cell(int batch, int i) {
        return "abc".charAt(batch) + Integer.toString(i);
    }

    private void writeMatrix(int batch, int size) throws IOException {
        var text = new StringBuilder(HEADER).append('\n');
        for (int i = 0; i < size; i++) {
            text.append(cell(batch, i));
            for (int j = 0; j < base[i].length; j++) text.append('\t').append(base[i][j] + SHIFT[batch][j]);
            text.append('\n');
        }
        Files.writeString(inputs.resolve("abc".charAt(batch) + ".tsv"), text);
    }

    private List<String> common() {
        return new ArrayList<>(List.of("seurat-groups", "integrate-many", "--datasets", manifest.toString(),
                "--features", features.toString(), "--dims", "3", "--k-weight", "5", "--no-config", "--no-log"));
    }

    private List<String> supplied() {
        var args = common();
        args.addAll(List.of("--anchors", anchors.toString(), "--tree", tree.toString()));
        return args;
    }

    private Path run(int code, List<String> options, String... extras) throws IOException {
        return invoke(dir.resolve("output " + ++trial), code, options, extras);
    }

    private Path invoke(Path out, int code, List<String> options, String... extras) throws IOException {
        boolean existed = Files.exists(out);
        var args = new ArrayList<>(options);
        args.addAll(List.of(extras));
        args.addAll(List.of("--out", out.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (code == 0) {
            for (String name : OUTPUTS) assertTrue(Files.size(out.resolve(name)) > 0, name);
        } else {
            String status = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(status), log::toString);
            if (existed) return out;
            for (String name : OUTPUTS) assertFalse(Files.exists(out.resolve(name)), name);
            String warning = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warning.contains(status), warning);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return out;
    }

    private void checkShift(Path out, int reference) throws IOException {
        var lines = Files.readAllLines(out.resolve("integrated.tsv"));
        assertEquals(HEADER, lines.get(0));
        int pos = 1;
        // Each matched pair differs by a fixed vector. Every convex combination has
        // the same correction, even for unmatched cells and the gene excluded from PCA.
        for (int b = 0; b < 3; b++) {
            for (int i = 0; i < SIZES[b]; i++) {
                String[] row = lines.get(pos++).split("\t", -1);
                assertEquals(cell(b, i), row[0]);
                assertEquals(6, row.length);
                for (int j = 0; j < 5; j++)
                    assertEquals(base[i][j] + SHIFT[reference][j], Double.parseDouble(row[j + 1]), 1e-10, row[0]);
            }
        }
        assertEquals(pos, lines.size());
        assertEquals(3, Files.readAllLines(out.resolve("steps.tsv")).size());
        assertEquals(4, Files.readAllLines(out.resolve("pair-counts.tsv")).size());
        var pairs = Files.readAllLines(out.resolve("anchors.tsv"));
        assertEquals(PAIRS, pairs.get(0));
        assertEquals(1 + 24 + 24 + 26, pairs.size());
        for (String pair : pairs.subList(1, pairs.size())) {
            String[] fields = pair.split("\t");
            assertTrue(fields[0].charAt(0) < fields[1].charAt(0), pair);
            assertEquals(1.0, Double.parseDouble(fields[2]));
        }
    }

    @Test void suppliedTreeControlsReferenceAndRetainsManifestCellOrder() throws IOException {
        Path fixed = run(0, supplied(), "--preserve-order", "true", "--sd-weight", "2");
        assertEquals(Files.readAllLines(tree), Files.readAllLines(fixed.resolve("tree.tsv")));
        checkShift(fixed, 0);
        Path rotated = run(0, supplied(), "--preserve-order", "false");
        assertEquals(List.of("left\tright", "-2\t-1", "1\t-3"), Files.readAllLines(rotated.resolve("tree.tsv")));
        checkShift(rotated, 1);
    }

    @Test void discoverAllPairsInferTreeAndReplaySavedForwardRows() throws IOException {
        for (int b = 0; b < 3; b++) writeMatrix(b, 24);
        Path fit = run(0, common(), "--k-anchor", "4", "--k-score", "7", "--l2", "false");
        assertEquals(73, Files.readAllLines(fit.resolve("integrated.tsv")).size());
        Path replay = run(0, common(), "--anchors", fit.resolve("anchors.tsv").toString(),
                "--tree", fit.resolve("tree.tsv").toString(), "--preserve-order", "true");
        for (String name : List.of("integrated.tsv", "anchors.tsv", "tree.tsv", "weights.tsv"))
            assertEquals(-1L, Files.mismatch(fit.resolve(name), replay.resolve(name)), name);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--k-anchor", "--k-score", "--l2"})
    void suppliedPairsRejectDiscoveryOptions(String key) throws IOException {
        run(2, supplied(), key, key.equals("--l2") ? "true" : "4");
    }

    @Test void invalidPairsCannotBeSilentlyReversedOrDeduplicated() throws IOException {
        String original = Files.readString(anchors);
        for (String bad : List.of("b0\ta0\t1", "a0\ta1\t1", "absent\tb0\t1", "a0\tb0\t1.1", "a0\tb0\tNaN")) {
            Files.writeString(anchors, original.replace("a0\tb0\t1", bad));
            run(2, supplied());
        }
        Files.writeString(anchors, original + "a0\tb0\t1\n");
        run(2, supplied());
    }

    @Test void rejectInvalidMergeReferences() throws IOException {
        for (String rows : List.of("1\t-2\n1\t-3\n", "-1\t-2\n1\t-1\n", "-1\t-2\n1\t-4\n", "-1\t-2\n")) {
            Files.writeString(tree, "left\tright\n" + rows);
            run(2, supplied());
        }
    }

    @Test void rejectRepeatedDatasetOrCellAndMismatchedGenes() throws IOException {
        Files.writeString(manifest, MANIFEST.replace("M\t", "A\t"));
        run(2, supplied());
        Files.writeString(manifest, MANIFEST);
        Path matrix = inputs.resolve("c.tsv");
        String original = Files.readString(matrix);
        for (String bad : List.of(original.replace("c25\t", "c0\t"), original.replace("c25\t", "a0\t"),
                original.replace("g3\tg1", "g1\tg3"), original.replaceFirst("c0\t[0-9]+", "c0\t-1"))) {
            Files.writeString(matrix, bad);
            run(2, supplied());
        }
    }

    @Test void missingFilesSkipWithoutPublishingPartialMerges() throws IOException {
        for (String key : List.of("--datasets", "--features", "--tree", "--anchors")) {
            var args = supplied();
            args.set(args.indexOf(key) + 1, dir.resolve("absent.tsv").toString());
            run(3, args);
        }
        Files.writeString(manifest, MANIFEST.replace("c.tsv", "absent.tsv"));
        run(3, supplied());
    }

    @Test void ranksAreStepSpecificAndMustBeComplete() throws IOException {
        Path fit = run(0, supplied(), "--preserve-order", "true");
        Path ranks = fit.resolve("neighbors.tsv");
        var args = List.of("seurat-groups", "integrate-many", "--datasets", manifest.toString(),
                "--anchors", anchors.toString(), "--tree", tree.toString(), "--preserve-order", "true",
                "--k-weight", "5", "--no-config", "--no-log");
        Path replay = run(0, args, "--neighbors", ranks.toString());
        for (String f : List.of("neighbors.tsv", "weights.tsv", "integrated.tsv"))
            assertEquals(-1, Files.mismatch(fit.resolve(f), replay.resolve(f)));
        run(2, args, "--neighbors", ranks.toString(), "--dims", "3");
        run(2, supplied(), "--neighbors", ranks.toString());
        var lines = Files.readAllLines(ranks);
        String first = lines.get(1);
        Path altered = inputs.resolve("bad ranks.tsv");
        for (String bad : List.of(first.replaceFirst("^1", "2"), first.replace("\tb0\t1\t", "\tc0\t1\t"),
                "1\tb0\t1\ta0\t0", "1\tb0\t1\tb0\t-1", "1\tb0\t1\tb0\tNaN")) {
            lines.set(1, bad);
            run(2, args, "--neighbors", Files.write(altered, lines).toString());
        }
        lines.set(1, first);
        lines.add(first);
        run(2, args, "--neighbors", Files.write(altered, lines).toString());
        run(2, args, "--neighbors", Files.write(altered, lines.subList(0, lines.size()-2)).toString());
    }

    @Test void existingDestinationIsPreserved() throws IOException {
        Path out = run(0, supplied(), "--preserve-order", "true");
        byte[] before = Files.readAllBytes(out.resolve("integrated.tsv"));
        invoke(out, 2, supplied(), "--preserve-order", "false");
        assertArrayEquals(before, Files.readAllBytes(out.resolve("integrated.tsv")));
    }
}

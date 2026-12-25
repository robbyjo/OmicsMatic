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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeuratSctIntegrationTest {
    @TempDir Path root;
    private int trial;
    private static final String HEADER = "cell\tg3\tg1\textra";
    private static final String LIST = "dataset\tfile\nleft\ta.tsv\nright\tb.tsv\n";

    private Path run(int expected, String... options) throws IOException {
        Path out = root.resolve("result " + ++trial);
        var args = new ArrayList<>(List.of("seurat-groups", "integrate-many",
                "--datasets", root.resolve("list.tsv").toString(), "--out", out.toString(),
                "--no-config", "--no-log"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), console, console), log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        if (expected != 0) {
            String status = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(status), log::toString);
            String warning = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warning.contains(status), warning);
            for (String name : List.of("integrated.tsv", "scale-data.tsv", "weights.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private String write(String name, String text) throws IOException {
        return Files.writeString(root.resolve(name), text).toString();
    }

    private void signed() throws IOException {
        write("list.tsv", LIST);
        write("a.tsv", HEADER + "\na0\t-13\t2\t20\na1\t1\t5\t0\na2\t3\t2\t-20\n");
        write("b.tsv", HEADER + "\nb0\t-10\t-2\t20.5\nb1\t4\t1\t0.5\nb2\t10\t3\t-19.5\n");
    }

    private String[] replayInputs() throws IOException {
        return new String[] {
            "--anchors", write("pairs.tsv", "cell1\tcell2\tscore\na0\tb0\t1\na1\tb1\t1\n"),
            "--tree", write("tree.tsv", "left\tright\n-1\t-2\n"), "--preserve-order", "true",
            "--neighbors", write("ranks.tsv", "step\tcell\trank\tanchor_query\tdistance\n"
                    + "1\tb0\t1\tb0\t0\n1\tb0\t2\tb1\t8\n"
                    + "1\tb1\t1\tb1\t0\n1\tb1\t2\tb0\t8\n"
                    + "1\tb2\t1\tb1\t2\n1\tb2\t2\tb0\t10\n"),
            "--k-weight", "2"
        };
    }

    @Test void signedMatricesRequireExplicitSctEvenForReplay() throws IOException {
        signed();
        run(2, replayInputs());
    }

    @Test void replayCentersAcrossBothBranchesAndClipsOnlyTheUpperTail() throws IOException {
        signed();
        var args = new ArrayList<>(List.of(replayInputs()));
        args.addAll(List.of("--normalization", "sct"));
        Path out = run(0, args.toArray(String[]::new));
        // Both anchors have the same query minus reference difference (3,-4,0.5).
        // b2 has no anchor of its own, but receives that same correction.
        double[][] expected = {{-13,2,20},{1,5,0},{3,2,-20},{-13,2,20},{1,5,0},{7,7,-20}};
        double[] mean = {-14.0 / 6, 23.0 / 6, 0};
        List<String> raw = Files.readAllLines(out.resolve("integrated.tsv"));
        List<String> scale = Files.readAllLines(out.resolve("scale-data.tsv"));
        for (List<String> layer : List.of(raw, scale)) {
            assertEquals(HEADER, layer.get(0));
            assertEquals(7, layer.size());
        }
        for (int i = 0; i < expected.length; i++) {
            String id = (i < 3 ? "a" : "b") + (i % 3);
            String[] r = raw.get(i + 1).split("\t"), s = scale.get(i + 1).split("\t");
            assertEquals(id, r[0]);
            assertEquals(id, s[0]);
            for (int j = 0; j < mean.length; j++) {
                assertEquals(expected[i][j], Double.parseDouble(r[j + 1]), 1e-10, id);
                assertEquals(Math.min(10, expected[i][j] - mean[j]), Double.parseDouble(s[j + 1]), 1e-10, id);
            }
        }
    }

    @Test void invalidProfilesRejectBeforePublishing() throws IOException {
        signed();
        run(2, "--normalization", "raw", "--dims", "2");
        run(2, "--normalization", "sct", "--reduction", "invalid", "--dims", "2");
    }

    @Test void missingResidualsOrFeaturePanelSkipAndBadFeatureNamesFail() throws IOException {
        signed();
        run(3, "--normalization", "sct", "--features", root.resolve("missing.tsv").toString());
        run(2, "--normalization", "sct", "--features", write("bad.tsv", "feature\ng3\nabsent\n"));
        write("list.tsv", LIST.replace("b.tsv", "absent.tsv"));
        run(3, "--normalization", "sct");
    }

    @Test void signedDiscoveryUsesOrderedSubsetButCorrectsAllGenesAndReplaysBothLayers() throws IOException {
        write("list.tsv", LIST + "third\tc.tsv\n");
        var rng = new Random(26943);
        String header = "cell\tg1\tg2\tg3\tg4\tg5\tg6\tg7\tg8\textra";
        double[][] base = new double[36][9];
        for (double[] row : base)
            for (int j = 0; j < row.length; j++) row[j] = rng.nextGaussian() * (j + 1) / 3;
        for (String prefix : List.of("a", "b", "c")) {
            var data = new StringBuilder(header).append('\n');
            for (int i = 0; i < base.length; i++) {
                data.append(prefix).append(i);
                for (double value : base[i]) data.append('\t').append(value + rng.nextGaussian() * 0.12);
                data.append('\n');
            }
            write(prefix + ".tsv", data.toString());
        }
        String genes = write("features.tsv", "feature\ng8\ng2\ng1\ng4\ng6\ng5\ng3\ng7\n");
        for (String reduction : List.of("rpca", "cca")) {
            Path fit = run(0, "--normalization", "sct", "--reduction", reduction, "--features", genes,
                    "--dims", "3", "--k-anchor", "5", "--k-score", "10", "--k-weight", "12");
            assertEquals(3, Files.readAllLines(fit.resolve("steps.tsv")).size());
            var chosen = Files.readAllLines(fit.resolve("features.tsv"));
            assertEquals(9, chosen.size());
            assertEquals("g8\t1", chosen.get(1));
            assertEquals("g7\t8", chosen.get(8));
            assertTrue(Files.readAllLines(fit.resolve("neighbors.tsv")).size() > 1);
            Path replay = run(0, "--normalization", "sct", "--anchors", fit.resolve("anchors.tsv").toString(),
                    "--tree", fit.resolve("tree.tsv").toString(), "--preserve-order", "true",
                    "--neighbors", fit.resolve("neighbors.tsv").toString(), "--k-weight", "12");
            for (String name : List.of("integrated.tsv", "scale-data.tsv")) {
                List<String> rows = Files.readAllLines(fit.resolve(name));
                assertEquals(header, rows.get(0));
                assertEquals(109, rows.size());
                for (int cell = 0; cell < 108; cell++) {
                    String[] fields = rows.get(cell + 1).split("\t");
                    assertEquals(10, fields.length);
                    assertEquals("abc".charAt(cell / 36) + Integer.toString(cell % 36), fields[0]);
                    for (int j = 1; j < fields.length; j++) assertTrue(Double.isFinite(Double.parseDouble(fields[j])));
                }
                assertEquals(-1, Files.mismatch(fit.resolve(name), replay.resolve(name)), reduction + " " + name);
            }
        }
    }

    @Test void matrixMarketReaderAlignsSignedFeaturesAndPinsInputs() throws Exception {
        signed();
        String dir = "export";
        Files.createDirectory(root.resolve(dir));
        write("list.tsv", LIST.replace("a.tsv", dir));
        write("export/barcodes.tsv","a0\na1\na2\n");
        write("export/residual-features.tsv","extra\ng1\ng3\n");
        String matrix = "%%MatrixMarket matrix coordinate real general\n% from SCT\n3 3 8\n"
                + "3 1 -13\n2 1 2e0\n1 1 20\n3 2 1\n2 2 5\n3 3 3\n2 3 2\n1 3 -20\n";
        var opts = new ArrayList<>(List.of(replayInputs()));
        opts.addAll(List.of("--normalization","sct","--panel-only","true","--features",
                write("panel.tsv","feature\ng3\nextra\n")));
        run(3,opts.toArray(String[]::new));
        write("export/residuals.mtx",matrix);
        Path out = run(0,opts.toArray(String[]::new));
        var rows = Files.readAllLines(out.resolve("integrated.tsv"));
        assertEquals("cell\tg3\textra",rows.get(0));
        assertEquals(-13,Double.parseDouble(rows.get(1).split("\t")[1]));
        assertEquals(0,Double.parseDouble(rows.get(2).split("\t")[2]));
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        for (String key : List.of("barcodes","residual_features","residuals"))
            assertTrue(manifest.contains("matrix_1_" + key));
        for (String bad : List.of("1 1 -20","1 3 Infinity","1 4 -20","1 3 -2 0")) {
            write("export/residuals.mtx",matrix.replace("1 3 -20",bad));
            run(2,opts.toArray(String[]::new));
        }
    }

    @Test void fixedReferenceDoesNotAccumulateCorrectedQueries() throws Exception {
        signed();
        write("list.tsv", LIST + "third\tc.tsv\n");
        write("c.tsv", Files.readString(root.resolve("b.tsv")).replace("b","c"));
        var args = new ArrayList<>(List.of("--normalization","sct","--reference-index","1",
                "--k-weight","2","--anchors",write("pairs.tsv","cell1\tcell2\tscore\n"
                        + "a0\tb0\t1\na1\tb1\t1\na0\tc0\t1\na1\tc1\t1\n"),
                "--dims","2"));
        Path fit = run(0,args.toArray(String[]::new));
        var rows = Files.readAllLines(fit.resolve("integrated.tsv"));
        assertEquals(List.of("left\tright","-1\t-2","-1\t-3"),Files.readAllLines(fit.resolve("tree.tsv")));
        for (int i=4; i<7; i++) assertEquals(rows.get(i).substring(2),rows.get(i+3).substring(2));
        // Replay uses the saved neighbor distances, with no new PCA fit.
        args.subList(args.indexOf("--dims"),args.size()).clear();
        args.addAll(List.of("--neighbors",fit.resolve("neighbors.tsv").toString()));
        Path replay = run(0,args.toArray(String[]::new));
        assertEquals(-1,Files.mismatch(fit.resolve("scale-data.tsv"),replay.resolve("scale-data.tsv")));
        Files.writeString(root.resolve("pairs.tsv"),"b0\tc0\t1\n",java.nio.file.StandardOpenOption.APPEND);
        run(2,args.toArray(String[]::new));
    }

    @Test void rejectsConflictingProfilesAndInactiveOptions() throws IOException {
        signed();
        for (String[] options : List.of(new String[]{"--reference-index","3"},
                new String[]{"--reference-index","1","--preserve-order","true"},
                new String[]{"--panel-only","true"}, new String[]{"--k-filter","3"},
                new String[]{"--reduction","cca","--k-filter","0","--max-features","3"})) {
            var opts = new ArrayList<>(List.of("--normalization","sct","--dims","1"));
            opts.addAll(List.of(options));
            run(2,opts.toArray(String[]::new));
        }
    }
}

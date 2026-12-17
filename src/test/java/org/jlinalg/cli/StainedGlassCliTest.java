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
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class StainedGlassCliTest {
    private static final String LONG = "#query_name\tquery_start\tquery_end\treference_name\t"
            + "reference_start\treference_end\tperID_by_events\n";
    private static final String SHORT = "q\tq_st\tq_en\tr\tr_st\tr_en\tperID_by_events\n";
    @TempDir Path root;

    private static String panel(String id, int width, int... identities) {
        var data = new StringBuilder();
        for (int i = 0; i < identities.length; i++) {
            int x = (i + 1) * width, y = (i + 2) * width;
            data.append(id).append('\t').append(x).append('\t').append(x + width).append('\t')
                    .append(id).append('\t').append(y).append('\t').append(y + width).append('\t')
                    .append(identities[i]).append('\n');
        }
        return data.toString();
    }

    private Path input(String contents) throws IOException {
        return Files.writeString(root.resolve("points.tsv"), contents);
    }

    private static String invoke(int expected, String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, StainedGlassCli.run(args, stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        return log.toString(StandardCharsets.UTF_8);
    }

    private Path run(String action, Path path, String target, int expected, String... extras) throws IOException {
        Path out = root.resolve(target);
        var args = new ArrayList<>(List.of(action, "--input", path.toString(), "--out", out.toString()));
        args.addAll(List.of(extras));
        byte[] before = Files.exists(path) ? Files.readAllBytes(path) : null;
        String log = invoke(expected, args.toArray(String[]::new));
        if (before != null) assertArrayEquals(before, Files.readAllBytes(path));
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        if (expected != 0 || status.contains("NO_RESULT")) {
            String marker = expected == 0 ? "NO_RESULT" : expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(marker), log);
            assertTrue(warning.contains(marker), warning);
            for (String file : List.of("tiles.tsv", "square.svg", "triangle.svg", "results"))
                assertFalse(Files.exists(out.resolve(file)), file);
        } else {
            assertTrue(status.contains("completed"), status);
        }
        return out;
    }

    private static List<String[]> tiles(Path out, String id) throws IOException {
        var lines = Files.readAllLines(out.resolve("tiles.tsv"));
        assertEquals("panel\trow\tidentity\tbin\tfill\tx\ty\twidth", lines.get(0));
        return lines.stream().skip(1).map(line -> line.split("\t", -1)).filter(r -> id.equals(r[0])).toList();
    }

    @Test void mixedFramePrecisionMatchesRVertices() throws IOException {
        StringBuilder data = new StringBuilder(SHORT);
        for (int i = 1; i <= 120; i++) {
            int x = i * 10000, y = (i * 7 % 120 + 1) * 10000;
            data.append("scale1\t").append(x).append('\t').append(x + 10000)
                    .append("\tscale1\t").append(y).append('\t').append(y + 10000).append("\t100\n");
        }
        Path dir = run("plot", input(data.toString()), "diamond", 0);
        var vertices = Files.readAllLines(dir.resolve("vertices.tsv"));
        // Values from the original ggplot layer. R formats 209/120 as 1.741667.
        assertEquals(481, vertices.size());
        assertEquals(53423.0003562548, Double.parseDouble(vertices.get(1).split("\t")[3]), 1e-7);
        assertEquals(83729.6590250614, Double.parseDouble(vertices.get(2).split("\t")[4]), 1e-7);
    }

    @Test void retainsButDoesNotDrawTilesAcrossZero() throws IOException {
        String line = "test\t0\t10000\ttest\t0\t10000\t95\n";
        Path dir = run("plot", input(SHORT + line), "edge", 0);
        assertEquals(1, tiles(dir, "test").size());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("boundary"));
        assertFalse(Files.exists(dir.resolve("triangle.svg")));
        assertFalse(Files.readString(dir.resolve("square.svg")).contains("<title>95.0%"));
    }

    @Test void paletteCreditsArePackaged() {
        assertTrue(invoke(0, "--license").contains("Cynthia Brewer"));
    }

    @Test void helpIsRoutedThroughMain() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"stainedglass", "--help"}, stream, stream));
        }
        String help = log.toString(StandardCharsets.UTF_8);
        for (String term : List.of("plot", "original", "--input", "--out", "--scale", "--script"))
            assertTrue(help.contains(term), help);
    }

    @Test void longHeaderAndGzipPreserveWindowPositionsAndElevenColorBins() throws Exception {
        Path path = root.resolve("test points.tsv.gz");
        String data = LONG + panel("chrA", 10000, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100);
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(path))) {
            gzip.write(data.getBytes(StandardCharsets.UTF_8));
        }
        Path out = run("plot", path, "plots with spaces", 0);
        List<String[]> rows = tiles(out, "chrA");
        assertEquals(12, rows.size());
        for (int i = 0; i < rows.size(); i++) {
            String[] r = rows.get(i);
            assertEquals(i + 1, Integer.parseInt(r[1]));
            assertEquals(89 + i, Double.parseDouble(r[2]));
            assertEquals(Math.max(1, i), Integer.parseInt(r[3]));
            assertEquals((i + 1) * 10000, Double.parseDouble(r[5]));
            assertEquals((i + 2) * 10000, Double.parseDouble(r[6]));
            assertEquals(10000, Double.parseDouble(r[7]));
        }
        assertEquals("#5E4FA2", rows.get(0)[4]);
        assertEquals("#9E0142", rows.get(11)[4]);
        for (String file : List.of("bins.tsv", "vertices.tsv"))
            assertTrue(Files.readAllLines(out.resolve(file)).size() > 1);
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        for (String file : List.of("square.svg", "triangle.svg")) {
            var xml = factory.newDocumentBuilder().parse(out.resolve(file).toFile());
            assertEquals("svg", xml.getDocumentElement().getTagName());
        }
    }

    @Test void singletonKeepsItsSquareAndTheSingleLevelPalette() throws IOException {
        Path out = run("plot", input(SHORT + "chrX\t0\t10\tchrX\t0\t10\t100\n"), "results", 0);
        List<String[]> rows = tiles(out, "chrX");
        assertEquals(1, rows.size());
        assertEquals("1", rows.get(0)[3]);
        assertEquals("#FC8D59", rows.get(0)[4]);
        assertTrue(Files.exists(out.resolve("square.svg")));
    }

    @Test void repeatedBreaksCollapseAndInteriorTiesUseTheLowerBin() throws IOException {
        String table = SHORT + panel("axis", 100, 0, 0, 0, 0, 50, 50, 50, 50, 100, 100, 100, 100);
        List<String[]> rows = tiles(run("plot", input(table), "out", 0), "axis");
        assertEquals(12, rows.size());
        for (int i = 0; i < 12; i++) {
            assertEquals(i < 8 ? "1" : "2", rows.get(i)[3]);
            assertEquals(i < 8 ? "#FFFFBF" : "#FC8D59", rows.get(i)[4]);
        }
    }

    @Test void sharedQuantilesChangeBinsWithoutChangingPanelCoordinates() throws IOException {
        Path path = input(SHORT + panel("first", 10000, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)
                + panel("second", 300, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100));
        Path separate = run("plot", path, "local", 0, "--scale", "panel");
        Path shared = run("plot", path, "global", 0, "--scale", "shared");
        for (String id : List.of("first", "second")) {
            List<String[]> localRows = tiles(separate, id), sharedRows = tiles(shared, id);
            assertEquals(12, localRows.size());
            assertEquals(12, sharedRows.size());
            assertEquals("1", localRows.get(0)[3]);
            assertEquals("11", localRows.get(11)[3]);
            for (int i = 0; i < 12; i++) {
                var row = sharedRows.get(i);
                assertEquals(i + 1, Integer.parseInt(row[1]));
                assertEquals(id.equals("first") ? 10000 : 300, Double.parseDouble(row[7]));
                for (int j : new int[]{1, 2, 5, 6, 7}) assertEquals(localRows.get(i)[j], row[j]);
            }
        }
        assertEquals("6", tiles(shared, "first").get(11)[3]);
        assertEquals("6", tiles(shared, "second").get(0)[3]);
    }

    @Test void headerOnlyIsNoResult() throws IOException {
        Path out = run("plot", input(LONG), "empty", 0);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
    }

    @Test void missingFilesAreSkippedWithoutLaunchingR() throws IOException {
        run("plot", root.resolve("absent.tsv"), "missing", 3);
        run("original", input(LONG + panel("chrA", 100, 92, 98)), "no script", 3,
                "--script", root.resolve("absent.R").toString());
    }

    @Test void wrongDigestFailsBeforeRuntimeLookup() throws IOException {
        Path script = Files.writeString(root.resolve("wrong.R"), "not a release script");
        run("original", input(LONG + panel("chrA", 100, 92, 98)), "wrong digest", 2,
                "--script", script.toString(), "--rscript", root.resolve("missing-runtime").toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"a\t1\t2\tb\t1\t2\t50", "a\t1\t2\ta\t1\t2", "a\t-1\t2\ta\t1\t2\t50",
            "a\t2\t2\ta\t1\t2\t50", "a\t1\t2\ta\t4\t3\t50", "a\t1\t2\ta\t1\t2147483648\t50",
            "a\t1.5\t2\ta\t1\t2\t50", "a\t1\t2\ta\t1\t2\tNaN", "a\t1\t2\ta\t1\t2\tInfinity",
            "a\t1\t2\ta\t1\t2\t-0.01", "a\t1\t2\ta\t1\t2\t100.1", "../a\t1\t2\t../a\t1\t2\t75"})
    void malformedRowAfterValidDataLeavesNoPlots(String row) throws IOException {
        run("plot", input(SHORT + panel("a", 2, 95) + row + "\n"), "invalid", 2);
    }

    @Test void unknownScaleFailsAndExistingOutputIsPreserved() throws IOException {
        Path path = input(SHORT + panel("panel", 10, 10, 90));
        String message = invoke(2, "plot", "--input", path.toString(), "--out",
                root.resolve("unknown").toString(), "--scale", "bogus");
        assertTrue(message.contains("FAIL2"), message);
        Path prior = Files.createDirectory(root.resolve("prior"));
        Path file = Files.writeString(prior.resolve("square.svg"), "keep");
        invoke(2, "plot", "--input", path.toString(), "--out", prior.toString());
        assertEquals("keep", Files.readString(file));
        assertFalse(Files.exists(prior.resolve("analysis-status.json")));
    }
}

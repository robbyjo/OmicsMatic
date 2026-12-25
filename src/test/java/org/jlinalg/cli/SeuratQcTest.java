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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeuratQcTest {
    @TempDir Path tmp;
    private int next;
    private static final String ONE = "a\tcounts.tsv\n";
    private static final String[] LIMITS = {"--min-features", "2", "--min-counts", "10",
            "--max-counts", "20", "--max-percent-mt", "10"};

    private Path run(int expected, String samples, String spikes, String... options) throws IOException {
        Path list = Files.writeString(tmp.resolve("samples.tsv"), "dataset\tfile\n" + samples);
        Path out = tmp.resolve("run" + next++);
        var args = new ArrayList<>(List.of("qc", "--samples", list.toString(), "--spike-ins", spikes,
                "--out", out.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            int actual = SeuratGroupsCli.run(args.toArray(String[]::new), log, log);
            assertEquals(expected, actual, buffer.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(out.resolve("work")));
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected != 0) {
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
            for (String name : List.of("cell-qc.tsv", "sample-qc.tsv", "a", "b"))
                assertFalse(Files.exists(out.resolve(name)), name);
        } else {
            assertTrue(Files.isRegularFile(out.resolve("sample-qc.tsv")));
        }
        return out;
    }

    private Path run(String counts) throws IOException {
        Files.writeString(tmp.resolve("counts.tsv"), counts);
        return run(0, ONE, "include", LIMITS);
    }

    private static List<Map<String, String>> metrics(Path out) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve("cell-qc.tsv"));
        String[] header = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String, String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] values = line.split("\t", -1);
            assertEquals(header.length, values.length);
            var row = new HashMap<String, String>();
            for (int i = 0; i < header.length; i++) assertNull(row.put(header[i], values[i]));
            rows.add(row);
        }
        return rows;
    }

    private static List<String> ids(Path out, String file) throws IOException {
        return Files.readAllLines(out.resolve(file)).stream().map(s -> s.split("\t", -1)[0]).toList();
    }

    @Test void limitsAreInclusiveAndFeaturesRequirePositiveCounts() throws IOException {
        Path out = run("feature\tmin\tmax\tlow\thigh\tmt\tfew\n"
                + "MT-A\t1\t2\t0\t1\t2\t0\nX\t9\t18\t8\t20\t8\t10\nY\t0\t0\t1\t0\t0\t0\n");
        var rows = metrics(out);
        assertEquals(List.of("true", "true", "false", "false", "false", "false"),
                rows.stream().map(r -> r.get("keep")).toList());
        assertEquals(10.0, Double.parseDouble(rows.get(0).get("percent.mt")), 1e-12);
        assertEquals(1, Integer.parseInt(rows.get(5).get("nFeature_RNA")));
        assertEquals(List.of("min", "max"), ids(out, "a/cells.tsv"));
        for (var row : rows.subList(2, 6)) assertFalse(row.get("reason").isBlank());
    }

    @Test void spikeInPolicyChangesDecisionsBothWaysAndPreservesEndogenousErccGenes() throws IOException {
        Files.writeString(tmp.resolve("counts.tsv"), "feature\trescued\tover\tstable\n"
                + "MT-A\t0\t1\t1\nERCC6L2\t8\t18\t9\nERCC-00001\t2\t2\t0\n");
        Path with = run(0, ONE, "include", LIMITS);
        Path without = run(0, ONE, "exclude", LIMITS);
        assertEquals(List.of("rescued", "stable"), ids(with, "a/cells.tsv"));
        assertEquals(List.of("over", "stable"), ids(without, "a/cells.tsv"));
        assertEquals(List.of("MT-A", "ERCC6L2"), ids(without, "a/genes.tsv"));
        for (Path out : List.of(with, without))
            assertEquals(List.of("true", "true", "false"), metrics(out).stream().map(r -> r.get("changed")).toList());
        var over = metrics(without).get(1);
        assertEquals(19, Long.parseLong(over.get("nCount_RNA")));
        assertEquals(2, Integer.parseInt(over.get("nFeature_RNA")));
        assertEquals(1.0 / 19 * 100, Double.parseDouble(over.get("percent.mt")), 1e-12);
    }

    @Test void quotedGzipWithNoCornerExportsSparseColumnsInOriginalOrder() throws IOException {
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(tmp.resolve("sample.txt.gz")))) {
            gzip.write(("\"b_2\"\t\"drop\"\t\"a_1\"\n\"X\"\t9\t0\t0\n"
                    + "\"MT-A\"\t1\t1\t2\n\"Y\"\t0\t0\t18\n").getBytes(StandardCharsets.UTF_8));
        }
        Path out = run(0, "a\tsample.txt.gz\n", "include", LIMITS);
        assertEquals(List.of("b_2", "a_1"), ids(out, "a/cells.tsv"));
        assertEquals(List.of("X", "MT-A", "Y"), ids(out, "a/genes.tsv"));
        List<String> lines = Files.readAllLines(out.resolve("a/matrix.mtx"));
        assertEquals("%%MatrixMarket matrix coordinate integer general", lines.get(0));
        assertEquals(List.of("3 2 4", "1 1 9", "2 1 1", "2 2 2", "3 2 18"),
                lines.stream().filter(s -> !s.startsWith("%")).map(s -> s.trim().replaceAll("\\s+", " ")).toList());
    }

    @Test void zeroDepthIsMissingAndDoesNotProduceAnEmptyMatrix() throws IOException {
        Path out = run("feature\tempty\nMT-A\t0\nX\t0\n");
        var row = metrics(out).get(0);
        assertEquals("NA", row.get("percent.mt"));
        assertEquals("false", row.get("keep"));
        assertFalse(Files.exists(out.resolve("a/matrix.mtx")));
    }

    @Test void duplicateFeaturesOrBarcodesAreNotSilentlyMerged() throws IOException {
        for (String counts : List.of("feature\tc\nMT-A\t1\nX\t5\nX\t4\n",
                "feature\tc\tc\nMT-A\t1\t1\nX\t9\t10\n")) {
            Files.writeString(tmp.resolve("counts.tsv"), counts);
            run(2, ONE, "include", LIMITS);
        }
    }

    @Test void rejectsInvalidCountsAndRaggedRows() throws IOException {
        for (String row : List.of("-1", "0.5", "NA", "1\t2")) {
            Files.writeString(tmp.resolve("counts.tsv"), "feature\tc\nMT-A\t1\nX\t9\nY\t" + row + "\n");
            run(2, ONE, "include", LIMITS);
        }
    }

    @Test void missingSecondFileSkipsTheBatchWithoutPartialResults() throws IOException {
        Files.writeString(tmp.resolve("counts.tsv"), "feature\tc\nMT-A\t1\nX\t9\n");
        run(3, ONE + "b\tabsent.tsv\n", "include", LIMITS);
    }

    @Test void r053UsesInclusiveGeneCountDepthAndMitochondrialThresholds() throws IOException {
        var text = new StringBuilder("feature\tlo\thi\tunder\tover\thighMt\tfew\n");
        text.append("MT-A\t5000\t75000\t4999\t75000\t5001\t5000\n");
        for (int i = 0; i < 298; i++)
            text.append("X").append(i).append("\t1\t1\t1\t1\t1\t").append(i == 0 ? 0 : 1).append('\n');
        text.append("Y\t44702\t674702\t44702\t674703\t44701\t44703\n");
        Files.writeString(tmp.resolve("counts.tsv"), text);
        Path out = run(0, ONE, "include", "--profile", "r053");
        assertEquals(List.of("lo", "hi"), ids(out, "a/cells.tsv"));
        var rows = metrics(out);
        assertEquals(300, Integer.parseInt(rows.get(0).get("nFeature_RNA")));
        assertEquals(299, Integer.parseInt(rows.get(5).get("nFeature_RNA")));
        assertEquals(50000, Long.parseLong(rows.get(5).get("nCount_RNA")));
    }

    @Test void invalidThresholdsFailBeforePublishingResults() throws IOException {
        Files.writeString(tmp.resolve("counts.tsv"), "feature\tc\nMT-A\t1\nX\t9\n");
        run(2, ONE, "include", "--min-features", "2", "--min-counts", "20", "--max-counts", "10",
                "--max-percent-mt", "10");
        run(2, ONE, "include", "--min-features", "2", "--min-counts", "10", "--max-counts", "20",
                "--max-percent-mt", "101");
    }

    @Test void repeatedBarcodesAcrossSamplesRemainSeparate() throws IOException {
        Files.writeString(tmp.resolve("one.tsv"), "feature\tc\nMT-A\t1\nX\t9\n");
        Files.writeString(tmp.resolve("two.tsv"), "feature\tc\nMT-A\t2\nX\t18\n");
        Path out = run(0, "a\tone.tsv\nb\ttwo.tsv\n", "include", LIMITS);
        var rows = metrics(out);
        assertEquals(List.of("a", "b"), rows.stream().map(r -> r.get("dataset")).toList());
        assertEquals(List.of("c", "c"), rows.stream().map(r -> r.get("cell")).toList());
        assertEquals(List.of(10L, 20L), rows.stream().map(r -> Long.parseLong(r.get("nCount_RNA"))).toList());
        for (String sample : List.of("a", "b")) assertEquals(List.of("c"), ids(out, sample + "/cells.tsv"));
    }
}

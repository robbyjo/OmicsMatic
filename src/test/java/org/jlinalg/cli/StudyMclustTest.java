/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class StudyMclustTest {
    @TempDir Path tmp;

    // Interleave twenty observations per group. Both markers have empirical means 10 and 80.
    private static String matrix() {
        var text = new StringBuilder("id\tsame\tunequal\n");
        for (int j = -19, i = 0; j <= 19; j += 2) {
            text.append("c").append(i++).append('\t').append(10+j/16.0).append('\t').append(10+j/32.0).append('\n');
            text.append("c").append(i++).append('\t').append(80+j/16.0).append('\t').append(80+j/4.0).append('\n');
        }
        return text.toString();
    }

    private Path run(int expected, String text, String... flags) throws IOException {
        String key = UUID.randomUUID().toString();
        Path file = tmp.resolve(key+".tsv"), out = tmp.resolve(key);
        if (text != null) Files.writeString(file, text);
        var args = new ArrayList<>(List.of("mclust-java", "--input", file.toString(), "--out", out.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int status = StudyStatsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, bytes.toString(UTF_8));
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertEquals(expected == 0, Files.exists(out.resolve("results.tsv")));
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(code));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            assertFalse(Files.exists(out.resolve("assignments.tsv")));
        }
        return out;
    }

    @Test void selectsVarianceModelAndReportsEmpiricalMeans() throws IOException {
        Path out = run(0, matrix());
        try (var tab = AnalysisFileSupport.open(out.resolve("results.tsv"), "marker", "model", "bic",
                "log_likelihood", "signal", "noise", "snr", "log2_snr")) {
            var rows = tab.getRecords();
            assertEquals(2, rows.size());
            for (int j = 0; j < 2; j++) {
                var row = rows.get(j);
                assertEquals(j == 0 ? "same" : "unequal", row.get("marker"));
                assertEquals(j == 0 ? "E" : "V", row.get("model"));
                for (int c = 1; c <= 2; c++) assertEquals("20", row.get("class"+c+"_n"));
                double first = Double.parseDouble(row.get("class1_mean"));
                double second = Double.parseDouble(row.get("class2_mean"));
                assertEquals(10, Math.min(first,second), 1e-12);
                assertEquals(80, Math.max(first,second), 1e-12);
                assertEquals(80, Double.parseDouble(row.get("signal")), 1e-12);
                assertEquals(10, Double.parseDouble(row.get("noise")), 1e-12);
                assertEquals(8, Double.parseDouble(row.get("snr")), 1e-12);
                assertEquals(3, Double.parseDouble(row.get("log2_snr")), 1e-12);

                // The mean squared deviation of -19,-17,...,19 is 133. Far separated
                // components give negligible cross-density at every observation.
                double v1 = 133.0 / (j == 0 ? 256 : 1024);
                double v2 = 133.0 / (j == 0 ? 256 : 16);
                double ll = -40*Math.log(2) - 10*(Math.log(2*Math.PI*v1) + Math.log(2*Math.PI*v2) + 2);
                assertEquals(ll, Double.parseDouble(row.get("log_likelihood")), 1e-8);
                assertEquals(2*ll - (4+j)*Math.log(40), Double.parseDouble(row.get("bic")), 1e-8);
            }
        }
    }

    @Test void posteriorsMatchCellIdsAndReportedClasses() throws IOException {
        Path out = run(0, matrix(), "--seed", "220224", "--assignments", "true");
        var low = new HashMap<String,Integer>();
        try (var tab = AnalysisFileSupport.open(out.resolve("results.tsv"), "marker", "class1_mean")) {
            for (var row : tab) low.put(row.get("marker"), Double.parseDouble(row.get("class1_mean")) < 45 ? 1 : 2);
        }
        Set<String> expected = new HashSet<>();
        for (String marker : List.of("same","unequal"))
            for (int i = 0; i < 40; i++) expected.add(marker+":c"+i);
        try (var tab = AnalysisFileSupport.open(out.resolve("assignments.tsv"), "cell", "marker",
                "component", "posterior1", "posterior2")) {
            for (var row : tab) {
                String name = row.get("marker"), id = row.get("cell");
                assertTrue(expected.remove(name+":"+id), "Duplicate or unexpected assignment");
                int c = Integer.parseInt(row.get("component"));
                assertEquals(Integer.parseInt(id.substring(1))%2 == 0 ? low.get(name) : 3-low.get(name), c);
                double a = Double.parseDouble(row.get("posterior1"));
                double b = Double.parseDouble(row.get("posterior2"));
                assertTrue(a >= 0 && a <= 1 && b >= 0 && b <= 1);
                assertEquals(1, a+b, 1e-12);
                assertTrue((c == 1 ? a : b) > 1-1e-12);
            }
        }
        assertTrue(expected.isEmpty());
    }

    @Test void omittingAssignmentsPreservesSummary() throws IOException {
        Path full = run(0, matrix());
        assertTrue(Files.isRegularFile(full.resolve("assignments.tsv")));
        Path summary = run(0, matrix(), "--assignments", "false");
        assertFalse(Files.exists(summary.resolve("assignments.tsv")));
        assertEquals(Files.readString(full.resolve("results.tsv")), Files.readString(summary.resolve("results.tsv")));
    }

    @Test void rejectsDuplicateIdsAndHeaders() throws IOException {
        run(2, matrix().replace("c1\t","c0\t"));
        run(2, matrix().replace("unequal","same"));
    }

    @Test void rejectsMissingAndMalformedMeasurements() throws IOException {
        for (String value : List.of("NA", "NaN", "Infinity", "bad", ""))
            run(2, matrix().replace("9.40625\n",value+"\n"));
        run(2, matrix().replace("\t9.40625\n","\n"));
    }

    @Test void rejectsConstantMarker() throws IOException {
        run(2, "id\tflat\na\t4\nb\t4\nc\t4\nd\t4\ne\t4\nf\t4\n");
    }

    @Test void missingInputSkipsAnalysis() throws IOException {
        run(3, null);
    }

    @Test void samplesOnBothSidesOfTheRHashThreshold() throws Exception {
        // R 4.6.1. SHA-256 over big-endian signed 32-bit sample.int(n, 2000)-1.
        assertEquals("076252bc985189729c4b9287fbb8858ebb804f8e8ba535683b1b6393d8eae2d7",
                subsetHash(10_000_000, 220224));
        assertEquals("47403f4a46c90d10cb489db7e1f84d3fcdf7b2efd53c43cc0aef893d689e82e9",
                subsetHash(10_000_001, 220224));
        assertEquals("d27c68989d3dcac08c56d2a151837de5be9fd97eeab93906702a318da8dc75a2",
                subsetHash(10_000_001, 8));
    }

    private static String subsetHash(int n, int seed) throws Exception {
        var rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        int[] ids = UnivariateMixture.subset(n, rng);
        assertEquals(2000, Arrays.stream(ids).distinct().count());
        var buf = java.nio.ByteBuffer.allocate(4*ids.length);
        for (int id : ids) buf.putInt(id);
        return HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(buf.array()));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2FitCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String HEADER = "gene s1 s2 s3 s4 s5 s6 s7 s8\n";
    private static final String ZERO = "zero 0 0 0 0 0 0 0 0\n";
    private static final String COUNTS = HEADER + "01 8 12 9 11 36 44 38 42\n" + ZERO
            + "1 42 39 44 35 6 9 11 14\nβ 20 19 22 19 21 19 18 22\nsparse 0 3 5 4 13 4 10 9\n";
    private static final String DISP = "gene dispersion\n01 0.12\nzero NA\n1 0.20\nβ 0.10\nsparse 0.30\n";
    private static final String DESIGN = "sample Intercept condition\n"
            + "s1 1 0\ns2 1 0\ns3 1 0\ns4 1 0\ns5 1 1\ns6 1 1\ns7 1 1\ns8 1 1\n";
    private static final String NULL_MODEL = "sample Intercept\ns1 1\ns2 1\ns3 1\ns4 1\ns5 1\ns6 1\ns7 1\ns8 1\n";
    private static final String UNIT = NULL_MODEL.replace("Intercept", "sizeFactor");
    private static final String FACTORS = "sample sizeFactor\ns1 0.5\ns2 2\ns3 1\ns4 1\ns5 1\ns6 0.5\ns7 2\ns8 1\n";
    private static final String SCALE = " 0.5 2 1 1 1 0.5 2 1\n";
    private static final String NORMALIZATION = HEADER + "01" + SCALE + "zero" + SCALE
            + "1" + SCALE + "β" + SCALE + "sparse" + SCALE;
    private static final String RESULT = "gene\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj";

    private static Map<String, String> inputs() {
        var files = new LinkedHashMap<String, String>();
        files.put("--counts", COUNTS);
        files.put("--design", DESIGN);
        files.put("--dispersions", DISP);
        files.put("--size-factors", UNIT);
        return files;
    }

    private static Map<String, String> normalization(String matrix) {
        var files = inputs();
        files.remove("--size-factors");
        files.put("--normalization-factors", matrix);
        return files;
    }

    private Path run(int exit, Map<String, String> files, String... extra) throws IOException {
        Path out = dir.resolve("fit " + (++attempt));
        execute(exit, out, files, extra);
        return out;
    }

    private void execute(int exit, Path out, Map<String, String> files, String... extra) throws IOException {
        boolean existing = Files.exists(out);
        var args = new ArrayList<>(List.of("deseq2-tools", "fit", "--no-config", "--no-log",
                "--out", out.toString(), "--filtering", "false"));
        if (!List.of(extra).contains("--coefficient")) args.addAll(List.of("--coefficient", "condition"));
        for (var entry : files.entrySet()) {
            Path file = dir.resolve("input " + entry.getKey() + " " + attempt + ".tsv");
            if (entry.getValue() != null) Files.writeString(file, entry.getValue().replace(' ', '\t'));
            args.addAll(List.of(entry.getKey(), file.toString()));
        }
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(exit, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (exit == 0) {
            assertTrue(Files.isRegularFile(out.resolve("results.tsv")));
            return;
        }
        String code = exit == 3 ? "SKIP3" : "FAIL2";
        assertTrue(log.toString(UTF_8).contains(code), log::toString);
        if (existing) return;
        assertFalse(Files.exists(out.resolve("results.tsv")));
        assertFalse(Files.exists(out.resolve("selected.tsv")));
        if (exit == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
    }

    private static Map<String, String[]> results(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(RESULT, lines.get(0));
        var result = new LinkedHashMap<String, String[]>();
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(7, row.length);
            assertNull(result.put(row[0], row));
        }
        return result;
    }

    private static double value(String[] row, int column) {
        double x = Double.parseDouble(row[column]);
        assertTrue(Double.isFinite(x), row[0]);
        return x;
    }

    @Test void waldPreservesExactIdsAndEstimatesSignedLogRatios() throws IOException {
        var rows = results(run(0, inputs()));
        assertEquals(List.of("01", "zero", "1", "β", "sparse"), List.copyOf(rows.keySet()));
        for (String id : List.of("01", "1", "β", "sparse")) {
            String[] row = rows.get(id);
            assertTrue(value(row, 3) > 0);
            assertEquals(value(row, 2) / value(row, 3), value(row, 4), 1e-9);
            assertTrue(value(row, 5) >= 0 && value(row, 5) <= value(row, 6) && value(row, 6) <= 1);
        }
        assertEquals(25, value(rows.get("01"), 1), 1e-12);
        assertEquals(6, value(rows.get("sparse"), 1), 1e-12);
        assertEquals(2, value(rows.get("01"), 2), 1e-4);
        assertEquals(-2, value(rows.get("1"), 2), 1e-4);
        assertEquals(0, value(rows.get("β"), 2), 1e-4);
        assertEquals(Math.log(3) / Math.log(2), value(rows.get("sparse"), 2), 1e-4);
        assertTrue(value(rows.get("01"), 4) > 0 && value(rows.get("1"), 4) < 0);
    }

    @Test void retainedZeroGeneIsExcludedFromTheAdjustedFamily() throws IOException {
        var all = results(run(0, inputs()));
        String[] zero = all.get("zero");
        assertEquals(0, value(zero, 1));
        for (int c = 2; c <= 6; c++) assertEquals("NA", zero[c]);
        var subset = inputs();
        subset.put("--counts", COUNTS.replace(ZERO, ""));
        subset.put("--dispersions", DISP.replace("zero NA\n", ""));
        var kept = results(run(0, subset, "--test", "wald"));
        assertEquals(4, kept.size());
        for (var entry : kept.entrySet())
            assertEquals(value(entry.getValue(), 6), value(all.get(entry.getKey()), 6), 1e-12);
    }

    @Test void repeatedMatrixOffsetsMatchUnequalSampleSizeFactors() throws IOException {
        var samples = inputs();
        samples.put("--size-factors", FACTORS);
        var perSample = results(run(0, samples));
        var perGene = results(run(0, normalization(NORMALIZATION)));
        assertEquals(227.0 / 8, value(perSample.get("01"), 1), 1e-12);
        assertEquals(perSample.keySet(), perGene.keySet());
        for (String id : perSample.keySet()) {
            if (id.equals("zero")) continue;
            for (int c = 1; c <= 6; c++)
                assertEquals(value(perSample.get(id), c), value(perGene.get(id), c), 1e-10);
        }
        var changed = results(run(0, normalization(NORMALIZATION.replace("01" + SCALE, "01 1 1 1 1 1 1 1 1\n"))));
        assertEquals(25, value(changed.get("01"), 1), 1e-12);
        assertEquals(value(perGene.get("1"), 1), value(changed.get("1"), 1), 1e-12);
    }

    private static double likelihoodGain(double groupMean, double pooledMean, double dispersion) {
        // Four replicates per group with unit size factors. Terms independent of the mean cancel.
        return 4 * (groupMean * Math.log(groupMean / pooledMean)
                - (groupMean + 1 / dispersion) * Math.log((1 + dispersion * groupMean) / (1 + dispersion * pooledMean)));
    }

    @Test void nestedLikelihoodRatioUsesBothFitsAndReportsTheFullModelCoefficient() throws IOException {
        var files = inputs();
        files.put("--reduced", NULL_MODEL);
        var lrt = results(run(0, files, "--test", "lrt"));
        var wald = results(run(0, inputs(), "--test", "wald"));
        for (String id : List.of("01", "1", "β", "sparse")) {
            String[] row = lrt.get(id);
            assertEquals(value(wald.get(id), 2), value(row, 2), 1e-6);
            assertTrue(value(row, 3) > 0);
            assertTrue(value(row, 4) >= -1e-9);
            assertTrue(value(row, 5) >= 0 && value(row, 5) <= value(row, 6) && value(row, 6) <= 1);
        }
        double expected = 2 * (likelihoodGain(10, 25, .12) + likelihoodGain(40, 25, .12));
        assertEquals(expected, value(lrt.get("01"), 4), 1e-5);
        assertTrue(value(lrt.get("1"), 4) > 0 && value(lrt.get("1"), 2) < 0);
        assertEquals("NA", lrt.get("zero")[5]);
    }

    private void reject(String key, String content) throws IOException {
        var files = inputs();
        files.put(key, content);
        run(2, files);
    }

    @Test void rejectBadCountsAndMismatchedOrUnavailableDispersions() throws IOException {
        for (String bad : List.of("-1", "1.5", "NaN", "NA"))
            reject("--counts", COUNTS.replace("01 8", "01 " + bad));
        reject("--counts", COUNTS.replace("01 8", "1 8"));
        reject("--counts", COUNTS.replace("s1 s2", "s2 s1"));
        for (String bad : List.of("NA", "-0.2", "Infinity", "NaN"))
            reject("--dispersions", DISP.replace("0.12", bad));
        reject("--dispersions", DISP.replace("01 0.12\nzero NA", "zero NA\n01 0.12"));
        reject("--dispersions", DISP.replace("sparse 0.30\n", ""));
    }

    @Test void rejectAmbiguousOrInvalidNormalization() throws IOException {
        for (String bad : List.of("0", "-1", "NaN"))
            reject("--size-factors", FACTORS.replace("s1 0.5", "s1 " + bad));
        reject("--size-factors", UNIT.replace("s1 1\ns2 1", "s2 1\ns1 1"));
        reject("--normalization-factors", NORMALIZATION);
        for (String bad : List.of(NORMALIZATION.replace("s1 s2", "s2 s1"),
                NORMALIZATION.replace("01 0.5", "wrong 0.5"), NORMALIZATION.replace("sparse 0.5", "sparse 0"),
                NORMALIZATION.replace("β 0.5", "β NaN")))
            run(2, normalization(bad));
    }

    @Test void rejectUnidentifiableCoefficientsAndBrokenDesigns() throws IOException {
        run(2, inputs(), "--coefficient", "not_a_column");
        reject("--design", DESIGN.replace(" 1 0\n", " 1 1\n"));
        reject("--design", DESIGN.replace("s1 1 0\ns2 1 0", "s2 1 0\ns1 1 0"));
        reject("--design", DESIGN.replace("s2 1 0", "s2 1 NaN"));
        reject("--design", DESIGN.replace("s8 1 1\n", ""));
        reject("--design", DESIGN.replace("Intercept condition", "condition condition"));
    }

    @Test void reducedDesignMustBeStrictlyNestedAndSampleMatched() throws IOException {
        String batch = "sample batch\ns1 0\ns2 1\ns3 0\ns4 1\ns5 0\ns6 1\ns7 0\ns8 1\n";
        for (String bad : List.of(batch, DESIGN, NULL_MODEL.replace("s7 1", "other 1"),
                NULL_MODEL.replace(" 1\n", " 0\n"))) {
            var files = inputs();
            files.put("--reduced", bad);
            run(2, files, "--test", "lrt");
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"--counts", "--design", "--dispersions", "--size-factors", "--normalization-factors"})
    void missingFileSkipsWithoutResults(String option) throws IOException {
        var files = option.equals("--normalization-factors") ? normalization(null) : inputs();
        files.put(option, null);
        run(3, files);
    }

    @Test void existingResultsAreNeverReplaced() throws IOException {
        Path out = run(0, inputs());
        byte[] original = Files.readAllBytes(out.resolve("results.tsv"));
        execute(2, out, normalization(NORMALIZATION));
        assertArrayEquals(original, Files.readAllBytes(out.resolve("results.tsv")));
    }

    @Test void helpListsBothNormalizationAndTestChoices() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"deseq2-tools", "fit", "--help"}, stream, stream));
        }
        for (String option : List.of("--counts", "--design", "--coefficient", "--dispersions", "--size-factors",
                "--normalization-factors", "--test", "--reduced"))
            assertTrue(log.toString(UTF_8).contains(option), option);
    }
}

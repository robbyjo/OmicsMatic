/* SPDX-License-Identifier: GPL-3.0-or-later */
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
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class GatkDenoiseTest {
    @TempDir Path root;
    private int trial;
    private static final String HD = "@HD\tVN:1.6\tSO:coordinate\n";
    private static final String SQ = "@SQ\tSN:1\tLN:100\n@SQ\tSN:2\tLN:100\n";
    private static final String RG = "@RG\tID:GATKCopyNumber\tSM:Tumor42\n";
    private static final String LOCUS = "CONTIG\tSTART\tEND\t";
    private static final String COUNTS = HD + SQ + RG + LOCUS + "COUNT\n";
    private static final String ANNOTATIONS = HD + SQ + LOCUS + "GC_CONTENT\n";
    private static final List<String> REGIONS = List.of("1\t1\t10", "1\t11\t20", "1\t31\t40",
            "2\t1\t10", "2\t91\t100");
    private static final List<String> OUTPUTS = List.of("sample.standardizedCR.tsv", "sample.denoisedCR.tsv");

    private static String rows(String... values) {
        var table = new StringBuilder();
        for (int i = 0; i < values.length; i++)
            table.append(REGIONS.get(i)).append('\t').append(values[i]).append('\n');
        return table.toString();
    }

    private String file(String name, String content) throws IOException {
        return Files.writeString(root.resolve(name), content).toString();
    }

    private Path run(int code, String input, String... options) throws IOException {
        Path out = root.resolve("results" + ++trial);
        var args = new ArrayList<>(List.of("--method", "denoise-read-counts", "--input", input,
                "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, GatkToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (code == 0) {
            assertTrue(Files.size(out.resolve("normalization.tsv")) > 0);
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        } else {
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String name : OUTPUTS) assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static void checkBoth(Path out, double... expected) throws IOException {
        for (String name : OUTPUTS) {
            List<String> lines = Files.readAllLines(out.resolve(name));
            assertTrue(lines.stream().anyMatch(s -> s.startsWith("@RG\t") && s.contains("\tSM:Tumor42")), name);
            for (String contig : List.of("1", "2"))
                assertTrue(lines.stream().anyMatch(s -> s.startsWith("@SQ\t")
                        && s.contains("\tSN:" + contig) && s.contains("\tLN:100")), name);
            var table = lines.stream().filter(s -> !s.startsWith("@")).toList();
            assertEquals(LOCUS + "LOG2_COPY_RATIO", table.get(0));
            assertEquals(expected.length + 1, table.size());
            for (int i = 0; i < expected.length; i++) {
                String[] fields = table.get(i+1).split("\t", -1);
                assertEquals(4, fields.length);
                assertEquals(REGIONS.get(i), String.join("\t", fields[0], fields[1], fields[2]));
                assertEquals(expected[i], Double.parseDouble(fields[3]), 1e-6, name + " " + REGIONS.get(i));
            }
        }
    }

    @Test void medianScalingAndZeroFloorUseAllContigsTogether() throws IOException {
        String input = file("counts.tsv", COUNTS + rows("0", "5", "10", "20", "40"));
        checkBoth(run(0, input), -29.897352853986263, -1, 0, 1, 2);
    }

    @Test void subtractsMedianOnLogScaleForAnEvenNumberOfIntervals() throws IOException {
        // The middle counts have arithmetic median 5 but geometric center 4.
        String input = file("counts.tsv", COUNTS + rows("1", "2", "8", "32"));
        checkBoth(run(0, input), -2, -1, 1, 3);
    }

    @Test void uniformGcLeavesRelativeCoverageUnchanged() throws IOException {
        String input = file("counts.tsv", COUNTS + rows("12", "6", "24", "3", "48"));
        String gc = file("gc.tsv", ANNOTATIONS + rows("0.5", "0.5", "0.5", "0.5", "0.5"));
        checkBoth(run(0, input, "--annotated-intervals", gc), 0, -1, 1, -2, 2);
    }

    @Test void adjacentGcBinsWeightTheirMediansByOccupancy() throws IOException {
        // Rounding gives two sites in bin 50 (median 20) and three in 51 (median 60).
        // With w=exp(-1/2.02), the smoothed levels on the count scale are
        // (40+180w)/(2+3w) and (40w+180)/(2w+3). The second interval is the new median.
        String input = file("counts.tsv", COUNTS + rows("10", "30", "20", "60", "80"));
        String gc = file("gc.tsv", ANNOTATIONS + rows("0.5", "0.503", "0.514", "0.511", "0.507"));
        checkBoth(run(0, input, "--annotated-intervals", gc),
                -1.5849625007211563, 0, -0.8938831453821641, 0.691079355338992, 1.106116854617836);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "1\t1\t10\t0\n1\t11\t20\t0\n1\t31\t40\t8\n",
            "1\t1\t10\t0\n1\t11\t20\t0\n", "1\t1\t10\t3.5\n", "1\t1\t10\t-1\n",
            "1\t1\t10\t2\t3\n", "1\t1\t10\n", "1\t0\t10\t5\n", "1\t10\t9\t5\n",
            "2\t98\t101\t5\n", "X\t1\t2\t5\n", "1\t11\t20\t5\n1\t1\t10\t6\n",
            "2\t1\t5\t8\n1\t20\t25\t6\n", "1\t1\t10\t2\n1\t10\t11\t5\n"})
    void rejectsInvalidCoverageCountsOrCoordinates(String data) throws IOException {
        run(2, file("counts.tsv", COUNTS + data));
    }

    @Test void requiresOneSampleAndATargetDictionary() throws IOException {
        for (String header : List.of(COUNTS.replace(RG, ""), COUNTS.replace(SQ, ""),
                COUNTS.replace("SM:Tumor42", "SM:"), COUNTS.replace("COUNT\n", "READS\n"),
                COUNTS.replace(RG, RG + "@RG\tID:second\tSM:other\n")))
            run(2, file("counts.tsv", header + rows("10", "20", "30")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"-0.01", "1.01", "NaN", "Infinity", "bad"})
    void rejectsInvalidGcContent(String value) throws IOException {
        String input = file("counts.tsv", COUNTS + rows("10", "20", "30"));
        run(2, input, "--annotated-intervals", file("gc.tsv", ANNOTATIONS + rows("0.42", "0.5", value)));
    }

    @Test void requiresExactTargetMatchForAnnotations() throws IOException {
        String input = file("counts.tsv", COUNTS + rows("10", "20", "30"));
        String gc = ANNOTATIONS + rows("0.42", "0.5", "0.6");
        for (String wrong : List.of(gc.replace("1\t31\t40", "1\t31\t41"),
                ANNOTATIONS + rows("0.42", "0.5"), gc + "2\t1\t2\t0.5\n",
                gc.replace("GC_CONTENT", "OTHER")))
            run(2, input, "--annotated-intervals", file("gc.tsv", wrong));
    }

    @Test void refusesConflictingOrInapplicableOptions() throws IOException {
        String input = file("counts.tsv", COUNTS + rows("10", "20", "30"));
        String gc = file("gc.tsv", ANNOTATIONS + rows("0.42", "0.5", "0.6"));
        run(2, input, "--calling-z", "3");
        run(2, input, "--number-of-eigensamples", "-1");
        run(2, input, "--annotated-intervals", gc, "--count-panel", file("panel.hdf5", "invalid\n"));
    }

    @Test void skipsUnavailableInputs() throws IOException {
        String absent = root.resolve("absent").toString();
        run(3, absent);
        String input = file("counts.tsv", COUNTS + rows("10", "20", "30"));
        run(3, input, "--annotated-intervals", absent);
        run(3, input, "--count-panel", absent);
    }
}

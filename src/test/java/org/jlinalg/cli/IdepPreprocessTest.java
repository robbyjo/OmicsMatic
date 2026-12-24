/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IdepPreprocessTest {
    @TempDir Path dir;
    private record Run(int status, String messages, Path out) {}
    private Run run(String matrix, String... extra) throws IOException {
        String stem = UUID.randomUUID().toString();
        Path input = dir.resolve(stem + ".tsv.gz");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(input))) {
            gz.write(matrix.getBytes(StandardCharsets.UTF_8));
        }
        Path out = dir.resolve(stem);
        var args = new ArrayList<>(List.of("preprocess", "--counts", input.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        int status;
        try (var printer = new PrintStream(bytes)) {
            status = IdepPreprocess.run(args.toArray(String[]::new), printer, printer);
        }
        return new Run(status, bytes.toString(StandardCharsets.UTF_8), out);
    }
    private static final String HEAD = "feature\tA\tB\n";
    private static final String UNITS = "u1\t1\t1\nu2\t1\t1\nu3\t1\t1\nu4\t1\t1\nu5\t1\t1\nu6\t1\t1\n";
    private static List<String[]> table(Run r, String name) throws IOException {
        assertEquals(0, r.status, r.messages);
        return Files.readAllLines(r.out.resolve(name + ".tsv")).stream().skip(1).map(x -> x.split("\\t", -1)).toList();
    }
    private static String[] row(Run r, String name, String id) throws IOException {
        return table(r, name).stream().filter(fields -> fields[0].equals(id)).findFirst().orElseThrow();
    }
    @Test void filtersUseFullLibraryEqualityThenRetainedMedianOfLogRatios() throws Exception {
        String matrix = HEAD + UNITS + "b\t2\t2\n";
        Run at = run(matrix, "--min-cpm", "125000", "--min-samples", "2");
        assertEquals("7", row(at, "samples", "A")[4]);
        assertEquals("2", row(at, "features", "u1")[1]);
        assertArrayEquals(new String[]{"u1","1","1"}, row(at, "raw-counts", "u1"));
        assertEquals(Math.log(5) / Math.log(2), Double.parseDouble(row(at, "transformed", "u1")[1]), 1e-14);
        Run above = run(matrix, "--min-cpm", Double.toString(Math.nextUp(125000d)));
        assertEquals(2, above.status);
        assertTrue(above.messages.contains("retained 1"));
    }
    @Test void mediansAndZerosAreFilledBeforeTiesToEvenRounding() throws Exception {
        String matrix = HEAD + UNITS + "mid\tNA\t2.5\nround\t3.5\t4.5\n";
        Run median = run(matrix);
        assertEquals("1", row(median, "features", "mid")[3]);
        assertArrayEquals(new String[]{"mid","2","2"}, row(median, "raw-counts", "mid"));
        assertArrayEquals(new String[]{"round","4","4"}, row(median, "raw-counts", "round"));
        Run zero = run(matrix, "--missing", "treatAsZero");
        assertArrayEquals(new String[]{"mid","0","2"}, row(zero, "raw-counts", "mid"));
        assertEquals("7", row(zero, "samples", "B")[4]);
        assertEquals(2, run(matrix + "all\tNA\tNA\n").status);
    }
    @Test void rawAndTransformedSortSeparatelyAndStableTiesKeepOriginalOrder() throws Exception {
        String matrix = HEAD + UNITS + "abs\t129\t145\nrel\t1\t5\n";
        Run r = run(matrix);
        assertEquals("abs", table(r, "raw-counts").get(0)[0]);
        assertEquals("rel", table(r, "transformed").get(0)[0]);
        assertEquals(List.of("u1","u2","u3","u4","u5","u6"),
                table(r, "transformed").stream().skip(2).map(x -> x[0]).toList());
    }
    @Test void largeCountRuleRoundsRetainedMatrixAfterFiltering() throws Exception {
        String matrix = HEAD + "a\t2000000001\t2000000003\n" + UNITS.replace("\t1", "\t100");
        Run r = run(matrix, "--min-cpm", "0");
        assertEquals("100000000", row(r, "raw-counts", "a")[1]);
        assertEquals("5", row(r, "raw-counts", "u1")[1]);
        assertTrue(r.messages.contains("20.0"));
    }
    @Test void zeroOffsetKeepsNegativeInfinityAndUndefinedSdLast() throws Exception {
        Run r = run(HEAD + UNITS + "z\t0\t3\n", "--pseudocount", "0");
        assertEquals("-Inf", row(r, "transformed", "z")[1]);
        assertEquals("z", table(r, "transformed").get(6)[0]);
        assertTrue(r.messages.contains("negative infinities"));
    }
    @Test void strictInputAndDegenerateFactorsHaveActionableFailures() throws Exception {
        assertEquals(2, run(HEAD + UNITS + "u2\t3\t1\n").status);
        assertEquals(2, run(HEAD + UNITS + "z\t-1\t3\n").status);
        assertEquals(2, run(HEAD + UNITS + "z\tInf\t3\n").status);
        assertEquals(2, run(HEAD + UNITS, "--missing", "unknown").status);
        assertEquals(2, run(HEAD + UNITS, "--min-samples", "3").status);
        assertTrue(run(HEAD + UNITS.replace("\t1\n","\t0\n")).messages.contains("Zero"));
        Run disjoint = run(HEAD + UNITS.replace("\t1\n","\t0\n") + "z\t0\t2\n");
        assertEquals(2, disjoint.status);
        assertTrue(disjoint.messages.contains("every gene"));
    }
}

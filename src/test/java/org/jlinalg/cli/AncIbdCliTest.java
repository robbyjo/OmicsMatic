/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AncIbdCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private int call(String... args) throws Exception {
        error.reset();
        try (var out = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8);
             var err = new PrintStream(error, true, StandardCharsets.UTF_8)) {
            return AncIbdCli.run(args, out, err);
        }
    }
    @Test void strictThresholdsOrientationAndZeroStatisticsMatchTheOriginal() throws Exception {
        String input = "iid1\tiid2\tch\tlength\tlengthM\n"
            + "B\tA\t1\t1981\t0.09\nA\tB\t2\t5000\t0.06\nA\tB\t1\t2400\t0.08\n"
            + "A\tB\t3\t2640\t0.12\nA\tB\t4\t2300\t0.10\nA\tB\t5\t4000\t0.18\n"
            + "C\tD\t1\t1600\t0.07\nA\tE\t1\tNA\t0.11\n";
        Path segments = dir.resolve("segments.tsv.gz"), output = dir.resolve("summary.tsv");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(segments))) { gzip.write(input.getBytes(StandardCharsets.UTF_8)); }
        assertEquals(0, call("summarize", "--segments", segments.toString(), "--out", output.toString(), "--min-cms", "16,8"));
        var lines = Files.readAllLines(output);
        assertEquals("iid1\tiid2\tmax_IBD\tsum_IBD>16\tn_IBD>16\tsum_IBD>8\tn_IBD>8", lines.get(0));
        assertEquals(4, lines.size());
        String[] first = lines.get(1).split("\t");
        assertEquals("A", first[0]); assertEquals("B", first[1]);
        assertEquals(18, Double.parseDouble(first[2]), 1e-10); assertEquals(18, Double.parseDouble(first[3]), 1e-10);
        assertEquals(28, Double.parseDouble(first[5]), 1e-10); assertEquals(2, Double.parseDouble(first[6]));
        assertEquals("B\tA\t0.0\t0.0\t0.0\t9.0\t1.0", lines.get(2));
        assertEquals("C\tD\t0.0\t0.0\t0.0\t0.0\t0.0", lines.get(3));
    }
    @Test void emptyFilteringRetainsHeaderAndMalformedInputCannotPublish() throws Exception {
        Path input = dir.resolve("segments.tsv"), output = dir.resolve("out.tsv");
        Files.writeString(input, "iid1\tiid2\tlengthM\tlength\na\tb\t0.08\t1760\n");
        assertEquals(0, call("summarize", "--segments", input.toString(), "--out", output.toString(), "--min-cms", "8.0"));
        assertEquals("iid1\tiid2\tmax_IBD\tsum_IBD>8.0\tn_IBD>8.0\n", Files.readString(output));
        Files.writeString(input, "iid1\tiid2\tlength\na\tb\t4000\n");
        Path bad = dir.resolve("bad.tsv");
        assertEquals(2, call("summarize", "--segments", input.toString(), "--out", bad.toString()));
        assertFalse(Files.exists(bad)); assertTrue(error.toString().contains("lengthM"));
    }
    @Test void missingRuntimeIsSkippedWithoutScientificProducts() throws Exception {
        Path result = dir.resolve("missing");
        assertEquals(3, call("pair", "--hdf5", dir.resolve("geno.h5").toString(), "--chrom", "22", "--iid1", "A",
            "--iid2", "B", "--python", dir.resolve("missing-python").toString(), "--out", result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(result.resolve("results")));
    }
    @Test void unsupportedChromosomeAndSelfPairsAreRejected() throws Exception {
        Path out = dir.resolve("bad");
        assertEquals(2, call("pair", "--chrom", "23", "--iid1", "A", "--iid2", "B", "--hdf5", "x.h5", "--out", out.toString()));
        assertEquals(2, call("pair", "--chrom", "1", "--iid1", "A", "--iid2", "A", "--hdf5", "x.h5", "--out", out.toString()));
        assertFalse(Files.exists(out));
    }
}

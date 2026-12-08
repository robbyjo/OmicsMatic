/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbdseqOriginalTest {
    @TempDir Path dir;
    private int detect(Path input, String output, String... extra) {
        List<String> args = new ArrayList<>(List.of("--vcf", input.toString(),
                "--out", dir.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return IbdseqOriginal.run(args.toArray(String[]::new), quiet, quiet);
        }
    }
    private Path genotypes() throws IOException {
        Path vcf = dir.resolve("small data.vcf.gz");
        try (var out = new PrintWriter(new GZIPOutputStream(Files.newOutputStream(vcf)))) {
            out.println("##fileformat=VCFv4.1");
            out.println("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
            out.println("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF");
            for (int i = 1; i <= 60; i++) {
                String gts = i % 2 == 0 ? "0/0\t0/0\t1/1\t1/1\t0/1\t0/1" : "1/1\t1/1\t0/0\t0/0\t0/1\t0/1";
                out.println("22\t" + (1000 + i) + "\trs" + i + "\tA\tG\t.\tPASS\t.\tGT\t" + gts);
            }
            out.println("22\t1061\tmulti\tA\tC,G\t.\tPASS\t.\tGT\t1/2\t1/2\t0/0\t0/0\t0/1\t0/2");
        }
        return vcf;
    }

    @Test void callerPreservesSegmentSchemaAndExclusions() throws Exception {
        Path vcf = genotypes();
        Path excluded = Files.writeString(dir.resolve("exclude.txt"), "E\n");
        Path markers = Files.writeString(dir.resolve("markers.txt"), "rs1\n22:1002\n");
        assertEquals(0, detect(vcf, "positive", "--exclude-samples", excluded.toString(),
                "--exclude-markers", markers.toString(), "--chrom", "22:1001-1061", "--ibd-lod", "0.1",
                "--ibd-trim", "0.01", "--error-max", "0.001", "--error-prop", "0.25",
                "--r2-window", "5", "--r2-max", "1", "--min-alleles", "2", "--threads", "2", "--debug", "false"));
        Path root = dir.resolve("positive");
        var rows = Files.readAllLines(root.resolve("segments.ibd"));
        assertFalse(rows.isEmpty());
        for (String row : rows) {
            String[] f = row.split("\t");
            assertEquals(8, f.length);
            assertEquals("22", f[4]);
            assertFalse(List.of(f[0], f[2]).contains("E"));
            assertTrue(Integer.parseInt(f[5]) > 1002 && Integer.parseInt(f[6]) <= 1061);
        }
        assertTrue(Files.isRegularFile(root.resolve("segments.hbd")));
        assertTrue(Files.isRegularFile(root.resolve("segments.r2.filtered")));
        assertTrue(Files.readString(root.resolve("segments.log")).contains("End Time"));
    }

    @Test void oneMinorHomozygoteCountsAsTwoObservedAlleles() throws Exception {
        Path vcf = Files.writeString(dir.resolve("copy-count.vcf"), String.join("\n",
                "##fileformat=VCFv4.1", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD",
                "22\t100\tsingle-homozygote\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/0\t0/0\t0/0",
                "22\t200\tsingle-heterozygote\tT\tC\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0",
                "22\t300\ttwo-carriers\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1\t0/0\t0/0", ""));
        assertEquals(0, detect(vcf, "copy-count", "--r2-window", "0"));
        String log = Files.readString(dir.resolve("copy-count/segments.log"));
        assertTrue(log.lines().anyMatch(l -> l.trim().matches(">= minalleles\\s*:\\s*2")));
    }

    @Test void validZeroRetainsOutputsAndWarns() throws Exception {
        assertEquals(0, detect(genotypes(), "zero", "--ibd-lod", "1000000"));
        assertEquals(0L, Files.size(dir.resolve("zero/segments.ibd")));
        assertEquals(0L, Files.size(dir.resolve("zero/segments.hbd")));
        assertTrue(Files.readString(dir.resolve("zero/WARNINGS.md")).contains("zero IBD"));
    }

    @Test void absentInputAndInvalidUpstreamInputHaveDifferentExitCodes() throws Exception {
        assertEquals(3, detect(dir.resolve("absent.vcf"), "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        Path malformed = Files.writeString(dir.resolve("bad.vcf"), "invalid genotypes\n");
        assertEquals(2, detect(malformed, "invalid"));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("caller.log"));
        assertTrue(Files.size(dir.resolve("invalid/caller.log")) > 0);
        assertFalse(Files.exists(dir.resolve("invalid/segments.ibd")));
        assertEquals(2, detect(malformed, "nan", "--r2-max", "NaN"));
    }
}

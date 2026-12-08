/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MetileneInputsTest {
    @TempDir Path dir;
    private int run(String... args) {
        var sink = new PrintStream(OutputStream.nullOutputStream());
        return MetileneCli.run(args, sink, sink);
    }
    private Path put(String file, String data) throws IOException {
        return Files.writeString(dir.resolve(file), data);
    }
    private int prepare(String scale, String output) throws IOException {
        Path manifest = put("samples.tsv", "sample\tgroup\tbedgraph\nb\tg2\tb.bed\na\tg1\ta.bed\n");
        return run("prepare","--samples",manifest.toString(),"--scale",scale,"--out",dir.resolve(output).toString());
    }
    @Test void preparesUnionSegmentEndsWithSourceFractionSpellingAndGroupOrder() throws Exception {
        put("a.bed","track type=bedGraph\nchr1\t0\t4\t0.200\nchr10\t6\t7\t0\n");
        put("b.bed","chr1\t1\t3\t1\nchr1\t4\t5\t0.4\nchr2\t9\t10\t0.5\n");
        assertEquals(0,prepare("fraction","out"));
        assertEquals("chrom\tpos\tg1\tg2\nchr1\t1\t0.200\tNA\nchr1\t3\t0.200\t1\nchr1\t4\t0.200\tNA\nchr1\t5\tNA\t0.4\nchr10\t7\t0\tNA\nchr2\t10\tNA\t0.5\n",
                Files.readString(dir.resolve("out/matrix.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("segment ends"));
    }
    @Test void distinguishesScaleMissingAndZeroCoverage() throws Exception {
        put("a.bed","1\t0\t1\t25\n"); put("b.bed","1\t0\t1\t0\n");
        assertEquals(0,prepare("percent","percent"));
        assertTrue(Files.readString(dir.resolve("percent/matrix.tsv")).contains("1\t1\t0.25\t0\n"));
        assertEquals(2,prepare("fraction","invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/matrix.tsv")));
        put("a.bed","1\t0\t1\t66\t2\t1\n"); put("b.bed","1\t0\t1\t0\t0\t0\n");
        assertEquals(0,prepare("counts","counts"));
        assertTrue(Files.readString(dir.resolve("counts/matrix.tsv")).contains("0.6666666666666666\tNA"));
        assertTrue(Files.readString(dir.resolve("counts/WARNINGS.md")).contains("Zero-depth"));
    }
    @Test void rejectsSourceRewrittenContigsAndOverlappingTracksAndSkipsMissingFiles() throws Exception {
        put("a.bed","chr1\t0\t2\t0\nchr1\t1\t3\t1\n");
        put("b.bed","chr1\t0\t1\t0\n");
        assertEquals(2,prepare("fraction","overlap"));
        put("a.bed","contig_end\t10\t11\t0.4\n");
        assertEquals(2,prepare("fraction","alias"));
        assertTrue(Files.readString(dir.resolve("alias/WARNINGS.md")).contains("alias"));
        Files.delete(dir.resolve("a.bed"));
        assertEquals(3,prepare("fraction","missing"));
        assertFalse(Files.exists(dir.resolve("missing/matrix.tsv")));
    }
    @Test void differentiatesSourceAndBothPaperThresholdsAndPreservesSignedFields() throws Exception {
        Path calls = put("calls.tsv", """
                chr1	10	20	0.009	-0.100	10	1	.	0.1	0.2
                chr1	20	20	0.001	0.4	11	1	1	0.5	0.1
                chr1	30	35	0.01	0.2	10	1	1	0.3	0.1
                chr1	35	45	0.05	0.2	10	1	1	0.3	0.1
                chr1	45	48	0.002	-0.35	10	1	1	0.2	0.55
                """);
        for (String profile : new String[]{"original","p174-discovery","p174"}) {
            Path out = dir.resolve(profile);
            assertEquals(0,run("filter","--profile",profile,"--calls",calls.toString(),"--out",out.toString()));
            int n = switch (profile) { case "original" -> 4; case "p174-discovery" -> 3; default -> 1; };
            assertEquals(n, Files.readAllLines(out.resolve("filtered.tsv")).size());
        }
        assertEquals("chr1\t45\t48\t0.002\t-0.35\t10\t0.2\t0.55\n", Files.readString(dir.resolve("p174/filtered.tsv")));
        assertEquals("chr1\t45\t48\t-0.35\n", Files.readString(dir.resolve("p174/differences.bedGraph")));
        assertTrue(Files.readString(dir.resolve("p174/summary.tsv")).endsWith("5\t1\t0\t1\t0\n"));
    }
    @Test void protectsPublishedResultsAndDistinguishesEmptyPassingSetFromMalformedInput() throws Exception {
        Path source = put("calls.tsv","chr1\t1\t10\t1\t-0.9\t1\t0.4\t.\t0.05\t0.95\n");
        Path out=dir.resolve("filtered");
        assertEquals(0,run("filter","--calls",source.toString(),"--out",out.toString()));
        assertEquals(0,Files.size(out.resolve("filtered.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No rows"));
        put("calls.tsv","chr1\t1\t10\tNA\t-0.9\t1\t0.4\t.\t0.05\t0.95\n");
        assertEquals(2,run("filter","--calls",source.toString(),"--out",out.toString()));
        Path malformed=dir.resolve("malformed");
        assertEquals(2,run("filter","--calls",source.toString(),"--out",malformed.toString()));
        assertFalse(Files.exists(malformed.resolve("filtered.tsv")));
    }
}

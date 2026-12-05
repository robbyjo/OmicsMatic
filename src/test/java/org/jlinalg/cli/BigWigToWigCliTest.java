/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BigWigToWigCliTest {
    @TempDir Path dir;

    private int call(String track, Path output, String... options) throws Exception {
        Path file = Path.of(Objects.requireNonNull(getClass().getResource("/igv/bigwig/" + track + ".bw")).toURI());
        var args = new ArrayList<>(List.of("--input", file.toString(), "--out", output.toString()));
        args.addAll(Arrays.asList(options));
        try (var messages = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8)) {
            return BigWigToWigCli.run(args.toArray(String[]::new), messages, messages);
        }
    }

    private String export(String track, String... options) throws Exception {
        Path output = dir.resolve(track + "-" + java.util.UUID.randomUUID() + ".wig");
        assertEquals(0, call(track, output, options));
        return Files.readString(output);
    }

    @Test void retainsRangeOverhangsAndStartsEachSectionCorrectly() throws Exception {
        String[] options = {"--chrom", "chr1", "--start", "8", "--end", "12"};
        assertEquals("#bedGraph section chr1:7-341\nchr1\t7\t9\t-80.8187\nchr1\t11\t13\t19.0663\n", export("bedgraph-1", options));
        assertEquals("variableStep chrom=chr1 span=2\n8\t-8.17205\n12\t30.5816\n", export("variable-1", options));
        assertEquals("fixedStep chrom=chr1 start=8 step=4 span=2\n-31.4519\n75.6404\n", export("fixed-1", options));
        assertEquals("fixedStep chrom=chr1 start=12 step=4 span=2\n75.6404\n", export("fixed-1", "--range", "chr1:13-13"));
    }

    @Test void queryInsideRawBlockGapKeepsOnlyUpstreamEagerHeaders() throws Exception {
        String[] gap = {"--range", "chr1 9 11"};
        assertEquals("#bedGraph section chr1:7-341\n", export("bedgraph-1", gap));
        assertEquals("variableStep chrom=chr1 span=2\n", export("variable-1", gap));
        assertEquals("", export("fixed-1", gap));
    }

    @Test void repeatedRangesAndNamedBedUseOriginalLayouts() throws Exception {
        String ranges = export("bedgraph-1", "--range", "chr1:12-12", "--range", "chr1 7 8", "--range", "chr1:8-8");
        assertEquals(("#bedGraph section chr1:7-341\nchr1\t7\t9\t-80.8187\n").repeat(2)
            + "#bedGraph section chr1:7-341\nchr1\t11\t13\t19.0663\n", ranges);
        Path bed = dir.resolve("names.bed");
        Files.writeString(bed, "chr1\t11\t12\tsecond\nchr1\t7\t8\tfirst\n");
        assertEquals("chr1\t7\t9\tfirst\t-80.8187\nchr1\t11\t13\tsecond\t19.0663\n", export("bedgraph-1", "--bed", bed.toString()));
        assertEquals("8\tfirst\t-8.17205\n12\tsecond\t30.5816\n", export("variable-1", "--bed", bed.toString()));
        assertEquals("first\t-31.4519\nsecond\t75.6404\n", export("fixed-1", "--bed", bed.toString()));
        Path positions = dir.resolve("positions.txt");
        Files.writeString(positions, "chr1:12-12\n# comment\nchr1:8-8\n");
        assertEquals("fixedStep chrom=chr1 start=8 step=4 span=2\n-31.4519\nfixedStep chrom=chr1 start=12 step=4 span=2\n75.6404\n",
            export("fixed-1", "--positions", positions.toString()));
    }

    @Test void invalidRangesCannotPublishPartialOutput() throws Exception {
        Path out = dir.resolve("bad.wig");
        assertEquals(2, call("bedgraph-1", out, "--range", "chr1:8-8", "--range", "unknown:1-9"));
        assertFalse(Files.exists(out));
        assertEquals(2, call("bedgraph-1", out, "--range", "chr1:0-8"));
        assertEquals(2, call("bedgraph-1", out, "--range", "chr1:8-8", "--start", "7"));
        assertEquals("", export("bedgraph-1", "--chrom", "unknown", "--skip-chrom-check"));
        Files.writeString(out, "keep");
        assertEquals(2, call("bedgraph-1", out));
        assertEquals("keep", Files.readString(out));
    }
}

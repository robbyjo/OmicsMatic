/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.io.StringWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.genetics.GenomeDepth;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GenomeCoverageCliTest {
    @TempDir Path dir;
    private int run(Path input, Path sizes, String name, String... flags) {
        var args=new ArrayList<>(List.of("--method","genomecov","--input",input.toString(),"--sizes",sizes.toString(),
                "--genome-build","fixture","--out",dir.resolve(name).toString()));
        args.addAll(List.of(flags));
        var sink=new PrintStream(new ByteArrayOutputStream());
        return GenomicIntervalCli.run(args.toArray(String[]::new),sink,sink);
    }

    @Test void sparseLongChromosomeKeepsWideCoordinatesWithoutPerBaseAllocation() throws Exception {
        var text=new StringWriter();
        var depth=new GenomeDepth(Map.of("chr",7_000_000_000L),GenomeDepth.Report.BGA,1,Integer.MAX_VALUE,text);
        depth.chromosome("chr");
        depth.add(6_000_000_000L,6_000_000_002L);
        depth.add(6_000_000_001L,6_000_000_003L);
        assertEquals(3,depth.finish());
        assertEquals("chr\t0\t6000000000\t0\nchr\t6000000000\t6000000001\t1\nchr\t6000000001\t6000000002\t2\n"
                +"chr\t6000000002\t6000000003\t1\nchr\t6000000003\t7000000000\t0\n",text.toString());
    }

    @Test void invalidGroupingQuarantinesPartialFileAndCannotOverwrite() throws Exception {
        Path sizes=Files.writeString(dir.resolve("sizes"),"a\t20\nb\t10\n");
        Path bed=Files.writeString(dir.resolve("records.bed"),"a\t1\t6\nb\t1\t5\na\t12\t15\n");
        assertEquals(2,run(bed,sizes,"failed","--report","bg"));
        Path out=dir.resolve("failed");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("reappeared"));
        assertFalse(Files.exists(out.resolve("coverage.bedgraph")));
        assertTrue(Files.isRegularFile(out.resolve("partial/coverage.bedgraph")));
        assertEquals(2,run(bed,sizes,"failed","--report","bg"));
    }

    @Test void emptyAndGzipBedRetainReferenceDenominators() throws Exception {
        Path sizes=Files.writeString(dir.resolve("sizes"),"a\t10\nb\t10\n");
        Path input=dir.resolve("empty.bed.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(input))) {out.write("# header\n".getBytes(StandardCharsets.UTF_8));}
        assertEquals(0,run(input,sizes,"zero"));
        assertEquals("a\t0\t10\t10\t1\nb\t0\t10\t10\t1\ngenome\t0\t20\t20\t1\n",Files.readString(dir.resolve("zero/histogram.tsv")));
        assertTrue(Files.readString(dir.resolve("zero/WARNINGS.md")).contains("No covered bases"));
    }

    @Test void bedBlockErrorsIdentifySourceLine() throws Exception {
        Path sizes=Files.writeString(dir.resolve("sizes"),"a\t12\n");
        Path bed=Files.writeString(dir.resolve("bad.bed"),"a\t1\t8\tname\t0\t+\t1\t8\t0\t2\t1,2,\t0,\n");
        assertEquals(2,run(bed,sizes,"bad","--split","true","--report","bga"));
        String warning=Files.readString(dir.resolve("bad/WARNINGS.md"));
        assertTrue(warning.contains("line 1") && warning.contains("block count"));
    }
}

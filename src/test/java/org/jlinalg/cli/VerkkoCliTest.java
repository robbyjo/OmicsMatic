/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.assembly.AssemblyContiguity;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VerkkoCliTest {
    @TempDir Path tmp;

    @Test void nativeMetricsAcrossLinesAndTerminalGaps() throws Exception {
        Path fa=tmp.resolve("sample.gz");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(fa))) {
            gz.write(">a description\r\nnnACNN\nNAcgRNN\n>b\nNNNN\n".getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        var s=AssemblyContiguity.read(fa,3);
        assertEquals(new AssemblyContiguity.Metrics(2,17,13,13,1),s.scaffolds());
        assertEquals(new AssemblyContiguity.Metrics(2,10,6,6,1),s.contigs());
        assertEquals(11,s.ns());
        assertEquals(3,s.gc());
        assertEquals(1,s.ambiguous());
        assertEquals(2,s.gapRuns());
    }

    @Test void partialStatisticsAndDuplicateIdsAreWithheld() throws Exception {
        Path fa=Files.writeString(tmp.resolve("bad.fa"),">x\nACG\n>x\nA\n");
        Path out=tmp.resolve("failed");
        assertEquals(2,VerkkoCli.run(new String[]{"--method","stats","--fasta",fa.toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("duplicate"));
        assertFalse(Files.exists(out.resolve("results")));
        Files.writeString(fa,">x\nACX\n");
        assertThrows(java.io.IOException.class,()->AssemblyContiguity.read(fa,1));
    }

    @Test void ndHalfLengthAndAllGapRecord() throws Exception {
        Path fa=Files.writeString(tmp.resolve("assembly.fa"),">a\nnnnnn\n>b\nACG\n>c\nTT\n");
        var s=AssemblyContiguity.read(fa,1);
        assertEquals(new AssemblyContiguity.Metrics(3,10,5,5,1),s.scaffolds());
        assertEquals(new AssemblyContiguity.Metrics(2,5,3,3,1),s.contigs());
        Path out=tmp.resolve("ok");
        var args=new String[]{"--method","stats","--fasta",fa.toString(),"--gap-min","1","--out",out.toString()};
        assertEquals(0,VerkkoCli.run(args,System.out,System.err));
        assertEquals(3,Files.readAllLines(out.resolve("results/assembly-statistics.tsv")).size());
        assertEquals(2,VerkkoCli.run(args,System.out,System.err));
    }

    @Test void missingInstallationProvidesAction() throws Exception {
        Path out=tmp.resolve("skip");
        assertEquals(3,VerkkoCli.run(new String[]{"--method","assemble","--edition","1.3.1","--home",tmp.resolve("missing").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Install"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.BedGraphSignals.Segment;
import org.jlinalg.genetics.BigWigMergeInput;
import org.jlinalg.genetics.BigWigWriter;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SpinTracksCliTest {
    @TempDir Path root;
    static final String BED="chr1\t0\t2\tA\nchr1\t2\t5\tB\nchr1\t6\t8\tA\n";
    static final String TRACK="chr1\t0\t3\t1\nchr1\t4\t6\t2\nchr1\t6\t8\t4\n";
    static final String MANIFEST="mark\tsource\tpath\nac\tAvocado\tsig.bg\n";

    @BeforeEach void init() throws Exception {
        Files.writeString(root.resolve("input"),BED);
        Files.writeString(root.resolve("sizes"),"chr1\t8\n");
        Files.writeString(root.resolve("tracks"),MANIFEST);
        Files.writeString(root.resolve("sig.bg"),TRACK);
    }

    Path call(int code,String missing) throws Exception {
        var bytes=new ByteArrayOutputStream();
        var log=new PrintStream(bytes);
        Path out=root.resolve("out");
        assertEquals(code,SpinTracksCli.run(new String[]{"enrich","--input",root.resolve("input").toString(),
            "--sizes",root.resolve("sizes").toString(),"--tracks",root.resolve("tracks").toString(),"--missing",missing,
            "--assembly","toy","--out",out.toString()},log,log),bytes.toString());
        if (code!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("heatmap.tsv")));
        }
        return out;
    }

    @Test void covered() throws Exception {
        var out=call(0,"covered");
        var r=Files.readAllLines(out.resolve("enrichment.tsv"));
        assertTrue(r.get(1).startsWith("ac\tAvocado\tA\t2\t4\t4\t10.0\t2.5\t"));
        assertTrue(r.get(2).startsWith("ac\tAvocado\tB\t1\t3\t2\t3.0\t1.5\t"));
        assertEquals(Math.log(2.5*7/15)/Math.log(2),Double.parseDouble(r.get(1).split("\t")[9]),1e-13);
    }

    @Test void zeroFill() throws Exception {
        assertTrue(Files.readString(call(0,"zero").resolve("enrichment.tsv")).contains("\t3.0\t1.0\t1.875\t"));
    }

    @Test void missingIsError() throws Exception { call(2,"error"); }
    @Test void badOption() throws Exception { call(2,"mean"); }

    @Test void missingSecondTrack() throws Exception {
        Files.writeString(root.resolve("tracks"),MANIFEST+"me\tmeasured\tmissing.bw\n");
        call(3,"covered");
    }

    @Test void duplicateMark() throws Exception {
        Files.writeString(root.resolve("tracks"),MANIFEST+"ac\tmeasured\tsig.bg\n");
        call(2,"covered");
    }

    @Test void noPseudocount() throws Exception {
        Files.writeString(root.resolve("sig.bg"),"chr1\t0\t2\t0\nchr1\t5\t6\t1\n");
        assertTrue(Files.readString(call(0,"covered").resolve("heatmap.tsv")).contains("\t-Inf\tNA\n"));
    }

    @Test void signedMeansAndUnassignedChromosome() throws Exception {
        Files.writeString(root.resolve("sizes"),"chr1\t8\nchr2\t8\n");
        Files.writeString(root.resolve("sig.bg"),"chr1\t0\t2\t-1\nchr2\t0\t8\t3\nchr1\t2\t6\t3\nchr1\t6\t8\t-1\n");
        var out=call(0,"error");
        assertTrue(Files.readString(out.resolve("enrichment.tsv")).contains("\t-4.0\t-1.0\t2.0\tNA\n"));
        assertEquals(Math.log(1.5)/Math.log(2),Double.parseDouble(
                Files.readAllLines(out.resolve("heatmap.tsv")).get(1).split("\t")[3]),1e-13);
    }

    @Test void duplicateSize() throws Exception {
        Files.writeString(root.resolve("sizes"),"chr1\t8\nchr1\t8\n");
        call(2,"covered");
    }

    @Test void zeroGenome() throws Exception {
        Files.writeString(root.resolve("sig.bg"),"chr1\t0\t8\t0\n");
        assertTrue(Files.readString(call(0,"error").resolve("heatmap.tsv")).contains("\tNA\tNA\n"));
    }

    @ParameterizedTest @ValueSource(strings={"chr1\t1\t3\tB","chr1\t8\t8\tB","chr1\t8\t9\tB",
            "chr2\t0\t3\tB","chr1\t0\t2","chr1\t0\t2\t."})
    void malformedStates(String line) throws Exception {
        Files.writeString(root.resolve("input"),line.endsWith("\t.") ? line : BED+line);
        call(2,"covered");
    }

    @ParameterizedTest @ValueSource(strings={"chr1\t7\t8\t0","chr1\t8\t9\t3","chr1\t0\t8\tNaN","chr1\t1\t2\tInfinity"})
    void malformedTrack(String line) throws Exception {
        Files.writeString(root.resolve("sig.bg"),line.startsWith("chr1\t7") ? TRACK+line : line);
        call(2,"covered");
    }

    void binary(long length) throws Exception {
        BigWigWriter.write(root.resolve("sig.bw"),Map.of("chr1",length),List.of(new Segment("chr1",0,length,1.5)),
                BigWigWriter.Options.defaults(),()->{});
        Files.writeString(root.resolve("tracks"),MANIFEST.replace(".bg",".bw"));
    }

    @Test void dictionaryMismatch() throws Exception {
        binary(9);
        call(2,"covered");
    }

    @Test void spansWindow() throws Exception {
        binary(1500000);
        Files.writeString(root.resolve("sizes"),"chr1\t1500000\n");
        try (var reader=new BigWigMergeInput(root.resolve("sig.bw"))) {
            assertThrows(UnsupportedOperationException.class,()->reader.chromosomes().clear());
            assertThrows(IllegalArgumentException.class,()->reader.visit("chr1",0,2147483648L,(a,b,v)->{}));
        }
        assertTrue(Files.readString(call(0,"error").resolve("genome.tsv")).contains("\t1500000\t2250000.0\t1.5\t"));
    }
}

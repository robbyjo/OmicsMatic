/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.BedGraphSignals.Segment;
import org.jlinalg.genetics.BigWigWriter;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class BigWigMergeCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    Path track(String file, Map<String, Long> dictionary, Segment... intervals) throws Exception {
        Path path = dir.resolve(file);
        var options = new BigWigWriter.Options(true, 2, 2, 4 << 20, false, true);
        BigWigWriter.write(path, dictionary, List.of(intervals), options, () -> {});
        return path;
    }

    Path track(String file, double value) throws Exception {
        return track(file, Map.of("chr1", 12L), new Segment("chr1", 2, 6, value));
    }

    int call(Object... args) throws Exception {
        String[] words = new String[args.length];
        for (int i = 0; i < args.length; i++) words[i] = args[i].toString();
        messages.reset();
        try (var stream = new PrintStream(messages)) {
            return BigWigMergeCli.run(words, stream, stream);
        }
    }

    @Test void numbersArePromotedAndAccumulatedInInputOrder() throws Exception {
        Path a = track("a", 16777216), b = track("b", 1), c = track("c", -16777216);
        Path output = dir.resolve("exact");
        assertEquals(0, call(a,b,c,output), messages::toString);
        assertEquals("chr1\t2\t6\t1\n", Files.readString(output));
        Path huge = track("huge", 1e20), minus = track("minus", -1e20);
        Path erased = dir.resolve("erased"), recovered = dir.resolve("recovered");
        assertEquals(0, call(huge,b,minus,erased));
        assertEquals("", Files.readString(erased));
        assertEquals(0, call(huge,minus,b,recovered));
        assertEquals("chr1\t2\t6\t1\n", Files.readString(recovered));
    }

    @Test void clippedRunsFilterStrictlyAfterAdjustmentAndEmitUncoveredBases() throws Exception {
        var a = track("a", Map.of("chr1", 10L), new Segment("chr1", 2, 7, 5));
        var b = track("b", Map.of("chr1", 10L), new Segment("chr1", 4, 6, -1));
        Path sum = dir.resolve("sum"), max = dir.resolve("max");
        assertEquals(0, call("--input",a,"--input",b,"--clip","2","--adjust","1","--threshold","2","--out",sum));
        assertEquals("chr1\t2\t4\t3\nchr1\t6\t7\t3\n", Files.readString(sum));
        assertEquals(0, call("-max","-clip=2","-adjust=1",a,b,max));
        assertEquals("chr1\t0\t2\t1\nchr1\t2\t7\t3\nchr1\t7\t10\t1\n", Files.readString(max));
        Path negative = dir.resolve("negative");
        var n = track("n", -1);
        assertEquals(0, call("-max","-threshold=-1",n,n,negative));
        assertEquals("chr1\t0\t12\t0\n", Files.readString(negative));
    }

    @Test void nativeChromosomeOrderAndDuplicateListInputs() throws Exception {
        var a = track("a", Map.of("chr10",3L,"chr2",3L,"chr1",3L,"chr02",3L),
            new Segment("chr1",0,1,2));
        Path list = dir.resolve("list"), out = dir.resolve("output");
        Files.writeString(list, a + "\t" + a + "\n");
        assertEquals(0, call("-inList","-adjust=1",list,out));
        assertEquals("chr1\t0\t1\t5\nchr1\t1\t3\t1\nchr2\t0\t3\t1\nchr02\t0\t3\t1\nchr10\t0\t3\t1\n",
            Files.readString(out));
        Files.writeString(list, "");
        assertEquals(0, call("--input-list",list,"--out",dir.resolve("empty")));
        assertTrue(messages.toString().contains("empty bedGraph"));
        Files.writeString(list, "#comment\n");
        assertEquals(2, call("--input-list",list,"--out",dir.resolve("comment")));
        assertFalse(Files.exists(dir.resolve("comment")));
        assertEquals(2, call(a,dir.resolve("singleton")));
    }

    @Test void windowSpanningSignalsMergeAndPreAdjustedBoundarySurvivesRounding() throws Exception {
        var a = track("a", Map.of("chr1",140_000L), new Segment("chr1",65_000,85_000,1.25),
            new Segment("chr1",85_000,135_000,1.5));
        Path list = dir.resolve("list"), out = dir.resolve("result");
        Files.writeString(list, a.toString());
        assertEquals(0, call("--input-list",list,"--adjust","1e30","--out",out));
        assertEquals("chr1\t0\t65000\t1e+30\nchr1\t65000\t85000\t1e+30\n"
            + "chr1\t85000\t135000\t1e+30\nchr1\t135000\t140000\t1e+30\n", Files.readString(out));
    }

    @Test void overlappingInputMultiplicitySurvivesCrowdedSweep() throws Exception {
        Path input = track("signal", 1.25);
        Path list = dir.resolve("many");
        Files.writeString(list, (input.toString() + "\n").repeat(75));
        Path out = dir.resolve("all");
        assertEquals(0, call("--input-list", list, "--out", out), messages::toString);
        assertEquals("chr1\t2\t6\t93.75\n", Files.readString(out));
    }

    @Test void genuineLibBigWigPaddedIndexAndEmptyMixedStepSection() throws Exception {
        // pyBigWig fixedStep and variableStep on a 20-base chromosome. The R-tree end is 27.
        Path input = Path.of(java.util.Objects.requireNonNull(getClass().getResource(
            "/igv/bigwig/merge-mixed-padded.bw")).toURI());
        Path list = dir.resolve("inputs"), out = dir.resolve("merged");
        Files.writeString(list, input.toString());
        assertEquals(0, call("--input-list", list, "--out", out), messages::toString);
        assertEquals("c\t0\t2\t2\nc\t3\t5\t3\nc\t6\t8\t1\nc\t10\t12\t2\nc\t14\t16\t4\n",
            Files.readString(out));
    }

    @Test void incompatibleAssembliesAndExistingOutputArePreserved() throws Exception {
        Path a = track("a", 4), b = track("b", Map.of("chr1",52L));
        Path output = dir.resolve("result");
        assertEquals(2, call(a,b,output));
        assertFalse(Files.exists(output));
        assertTrue(messages.toString().contains("Conflicting chromosome lengths"));
        Files.writeString(output, "keep");
        assertEquals(2, call(a,a,output));
        assertEquals("keep", Files.readString(output));
    }
}

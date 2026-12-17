/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SigProfilerCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, SigProfilerCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path overlap(int expected, String calls, String amplicons) throws Exception {
        Path a=Files.writeString(dir.resolve("inputs.tsv"),"sample\tchrom\tpos\tclass\tgroup\n"+calls);
        Path b=Files.writeString(dir.resolve("regions.tsv"),"sample\tamplicon\tcategory\tintervals\n"+amplicons);
        return check(expected,"overlap","--calls",a.toString(),"--amplicons",b.toString());
    }
    private static final String EVENTS="A\t1\t30\t2\t7\nA\t1\t10\t2\t7\nB\t1\t15\t2\t7\n";
    private static final String AMPS="A\tamp1\tecDNA\t1:1-10,1:15-18,1:30-35\n";

    @Test void oneGroupAcrossThreeIntervals() throws Exception {
        var result=overlap(0,EVENTS,AMPS);
        assertTrue(Files.readString(result.resolve("rates.tsv")).contains("ecDNA\t3\t1\t0.333333"));
        assertEquals(2,Files.readAllLines(result.resolve("overlaps.tsv")).size());
        assertTrue(Files.readString(result.resolve("events.tsv")).contains("A\t7\t1\t10\t30"));
    }
    @Test void unknownSampleIsNotZero() throws Exception {
        var result=overlap(0,EVENTS,"Z\tamp1\tChrAmp\t1:14-23\nA\tamp1\tChrAmp\t1:31-32\n");
        var rates=Files.readString(result.resolve("rates.tsv"));
        assertTrue(rates.contains("Z\tamp1\tChrAmp\t1\tNA\tNA\tNA"));
        assertTrue(rates.contains("A\tamp1\tChrAmp\t1\t0\t0.0\t0.0"));
    }
    @Test void residualWarnings() throws Exception {
        var result=overlap(0,"A\t1\t15\tunclassified\t.\nA\t1\t20\t1a\t1\n",AMPS);
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("no subclass"));
        assertEquals(1,Files.readAllLines(result.resolve("events.tsv")).size());
    }
    @Test void groupCannotCrossChromosomes() throws Exception { overlap(2,EVENTS+"A\t2\t22\t2\t7\n",AMPS); }
    @Test void duplicateAmplicon() throws Exception { overlap(2,EVENTS,AMPS+AMPS); }
    @Test void reverseRange() throws Exception { overlap(2,EVENTS,AMPS.replace("1:1-10","1:5-1")); }
    @Test void missingGroup() throws Exception { overlap(2,"A\t1\t10\t2\t.\n",AMPS); }
    @Test void invalidAssembly() throws Exception { check(2,"simulate","--assembly","custom"); }
    @Test void missingRuntime() throws Exception {
        check(3,"clusters","--assembly","GRCh38","--python",dir.resolve("absent").toString());
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GentrainCallRatesTest {
    @TempDir Path dir;
    private Path file(String name,String text) throws Exception {return Files.writeString(dir.resolve(name),text);}
    private Path run(String name, Map<String,String> options) throws Exception {
        Path folder=Files.createDirectory(dir.resolve(name));
        GentrainCallRates.run(options,folder,new HashMap<>(),new ArrayList<>());return folder;
    }
    @Test void interleavedPartialCallsUseDeclaredAssayAndRoster() throws Exception {
        Path assay=file("assay","x\ny\nz\nw\n"),roster=file("roster","s2\ns1\nabsent\n");
        Path calls=file("calls","sample\tmarker\tgenotype\ns1\tx\tA\ns2\tx\tH\ns1\ty\tU\nother\tx\tB\ns2\tw\tU\ns1\tz\tB\ns1\tw\tH\ns2\toutside\tA\n");
        var r=run("r",Map.of("calls",calls.toString(),"assay-markers",assay.toString(),"sample-roster",roster.toString(),"coding","ahb","min-call-rate","0.75"));
        var rows=Files.readAllLines(r.resolve("sample-call-rates.tsv"));
        assertEquals("s2\t0.25\t1\t4\t2\t1\t2\tbelow-threshold",rows.get(1));
        assertEquals("s1\t0.75\t3\t4\t4\t1\t0\tretained",rows.get(2));
        assertEquals("absent\t0\t0\t4\t0\t0\t4\tbelow-threshold",rows.get(3));
        assertEquals(List.of("s1"),Files.readAllLines(r.resolve("retained-samples.txt")));
    }
    @Test void distinguishesStrictPerCallScoreFromInclusiveSampleRate() throws Exception {
        var m=file("assay","a\nb\n");
        var c=file("calls","marker\tsample\tGC Score\tGenTrain Score\na\tX\t0.15\t1\nb\tX\t0.15000000000000000001\t0\n");
        var opts=new HashMap<>(Map.of("calls",c.toString(),"assay-markers",m.toString(),"rule","gencall","min-gc-score","0.15","min-call-rate","0.5"));
        var result=run("good",opts);
        assertTrue(Files.readString(result.resolve("sample-call-rates.tsv")).contains("X\t0.5\t1\t2\t2\t1\t0\tretained"));
        opts.put("gc-column","GenTrain Score");
        assertThrows(java.io.IOException.class,()->run("bad",opts));
    }
    @Test void duplicateAfterCompletedSampleFailsAndBlankNoCallIsKeptInDenominator() throws Exception {
        var m=file("assay","a\n");
        var c=file("calls","sample\tmarker\tgenotype\ns1\ta\tAA\ns2\ta\t\ns1\ta\tAA\n");
        assertTrue(assertThrows(java.io.IOException.class,()->run("dup",Map.of("calls",c.toString(),"assay-markers",m.toString()))).getMessage().contains("Duplicate genotype"));
        Files.writeString(c,"sample\tmarker\tgenotype\ns2\ta\t\n");
        assertTrue(Files.readString(run("zero",Map.of("calls",c.toString(),"assay-markers",m.toString())).resolve("sample-call-rates.tsv")).contains("s2\t0\t0\t1\t1\t1\t0"));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkTiersTest {
    @TempDir Path tmp;
    private int count;
    private static final String OPTS = "--scope trait --primary-cutoff 5e-8 --cutoff 5e-7 --boundary strict "
            + "--r2-list 0.05 --kb 1 --prior-bp 100 --prior-basis index --prior-include all";
    private static final String INPUT = "trait chr pos id p\n"
            + "X 1 500 c 1e-8\nX 1 10 a 1e-15\nX 1 30 b 2e-10\n"
            + "X 1 110 d 8e-8\nX 1 111 e 1e-7\nX 1 200 f 4e-7\n"
            + "Y 1 110 d 1e-7\nY 1 111 e 2e-7\nX 1 600 g 1e-7\n"
            + "X 2 10 h 3e-7\nX 1 999 i 5e-8\nX 1 880 j 5e-7\n";

    private Path run(int expected, String input, String choices) throws IOException {
        Files.writeString(tmp.resolve("p.bim"),"1 a 0 10 A C\n1 z 0 20 G A\n1 b 0 30 A C\n1 d 0 110 A G\n"
                + "1 e 0 111 A T\n1 f 0 200 A C\n1 c 0 500 A G\n1 g 0 600 A C\n1 j 0 880 A T\n"
                + "1 i 0 999 G C\n2 h 0 10 C T\n");
        Files.writeString(tmp.resolve("p.fam"),"f i 0 0 1 -9\nf j 0 0 2 -9\nf k 0 0 1 -9\nf l 0 0 2 -9\n");
        // a/b/d/e/f have identical hard calls. c is uncorrelated, g fixed, h entirely missing.
        Files.write(tmp.resolve("p.bed"), new byte[]{0x6c,0x1b,1,-16,-16,-16,-16,-16,-16,-52,0,-16,-16,85});
        Path table = tmp.resolve("test.tsv"), dir = tmp.resolve("results"+ ++count);
        Files.writeString(table,input.replace(' ','\t'));
        var args = new ArrayList<>(List.of("leads","--input",table.toString(),"--genome-build","GRCh38",
                "--out",dir.toString(),"--bfile",tmp.resolve("p").toString()));
        args.addAll(List.of(choices.split(" ")));
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(expected,PlinkClumpCli.run(args.toArray(String[]::new),out,out),bytes::toString);
        }
        if (expected == 2) {
            assertTrue(bytes.toString().contains("FAIL2"));
            assertFalse(Files.exists(dir.resolve("signals.tsv")));
        }
        return dir;
    }

    private List<String> data(Path d, String file) throws IOException {
        return Files.readAllLines(d.resolve(file+".tsv")).stream().skip(1)
                .map(s -> s.replace('\t',' ')).toList();
    }

    @Test void sameTierDependsOnLdAndFallbackUsesItsOwnMarkers() throws IOException {
        Path d = run(0, INPUT, OPTS);
        var held = data(d,"held");
        assertEquals(3,held.size());
        assertTrue(held.contains("0.05 X 1 110 d 8e-8 4 PRIOR_REGION a a 100"));
        assertTrue(held.contains("0.05 X 1 999 i 5e-8 11 PRIMARY_BOUNDARY NA NA NA"));
        assertTrue(held.contains("0.05 X 1 600 g 1e-7 9 PRIOR_REGION c c 100"));
        var rows = data(d,"signals");
        assertEquals(5,rows.size());
        assertTrue(rows.contains("0.05 1 PRIMARY X 1 10 a 1e-15 1 SUPPORTED 4 4 POLYMORPHIC"));
        assertTrue(rows.contains("0.05 2 SECONDARY X 1 111 e 1e-7 1 SUPPORTED 4 4 POLYMORPHIC"));
        assertTrue(rows.contains("0.05 3 PRIMARY X 1 500 c 1e-8 0 UNSUPPORTED 4 4 POLYMORPHIC"));
        assertTrue(rows.stream().anyMatch(s -> s.contains("SECONDARY Y 1 110 d 1e-7 1 SUPPORTED")));
        assertTrue(rows.stream().anyMatch(s -> s.contains("SECONDARY X 2 10 h 3e-7 0 UNSUPPORTED 0 0 NO_CALLS")));
        assertEquals(8,data(d,"membership").size());
        assertEquals(11,data(d,"leads").size());
    }

    @Test void memberCenteredAndSupportedOnlyAreSeparateDecisions() throws IOException {
        Path d = run(0,INPUT,OPTS.replace("index","members").replace("all","supported"));
        var held = data(d,"held");
        assertTrue(held.contains("0.05 X 1 111 e 1e-7 5 PRIOR_REGION a b 81"));
        var signals = data(d,"signals");
        assertTrue(signals.stream().anyMatch(s -> s.endsWith("X 1 600 g 1e-7 0 UNSUPPORTED 4 0 FIXED")));
        assertTrue(signals.stream().anyMatch(s -> s.contains("X 1 200 f 4e-7 0 UNSUPPORTED")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("cannot establish LD"));
    }

    @Test void logarithmicScoresRetainStrictDirectionAndEveryPassIsIndependent() throws IOException {
        String table = "trait chr pos id neg_log10_p\nX 1 10 a 401\nX 1 30 b 8\nX 1 110 d 7\n"
                + "X 1 111 e 6.5\nX 1 200 f 6\n";
        Path d = run(0,table,OPTS.replace("5e-8","7").replace("5e-7","6").replace("0.05","0.05,0.95")
                +" --metric neg_log10_p");
        assertEquals(4,data(d,"signals").size());
        assertEquals(6,data(d,"membership").size());
        assertEquals(2,data(d,"held").size());
        assertTrue(data(d,"held").stream().allMatch(s -> s.contains("PRIMARY_BOUNDARY")));
    }

    @Test void noPrimaryClumpAllowsSecondaryClumps() throws IOException {
        var d = run(0,"trait chr pos id p\nX 1 111 e 9e-8\nX 1 200 f 4e-7\n",OPTS);
        assertTrue(data(d,"held").isEmpty());
        assertEquals(List.of("0.05 1 SECONDARY X 1 111 e 9e-8 1 SUPPORTED 4 4 POLYMORPHIC"),data(d,"signals"));
    }

    @Test void zeroQualifyingAndAbsentMarkersRemainDistinct() throws IOException {
        Path d = run(0,"trait chr pos id p\nX 1 111 e .05\n",OPTS);
        assertTrue(data(d,"held").isEmpty());
        assertTrue(data(d,"signals").isEmpty());
        run(2,INPUT.replace("111 e","111 absent"),OPTS);
    }

    @Test void identicalDistanceSelectsStrongerPriorAnchor() throws IOException {
        Path d = run(0,"trait chr pos id p\nX 1 30 b 1e-9\nX 1 10 a 1e-10\nX 1 20 z 2e-7\n",
                OPTS.replace("--kb 1","--kb .01"));
        assertTrue(data(d,"held").get(0).endsWith("PRIOR_REGION a a 10"));
    }

    @ParameterizedTest @ValueSource(strings={"--primary-cutoff 5e-8","--cutoff 5e-7","--prior-bp 100",
            "--prior-basis index","--prior-include all","--r2-list 0.05","--boundary strict"})
    void partialOptionsAreRejected(String missing) throws IOException {
        run(2,INPUT,OPTS.replace(missing,"").trim().replace("  "," "));
    }

    @ParameterizedTest @ValueSource(strings={"--lead-bp 1","--merge-bp 1 --gap le"})
    void cannotSilentlyChangeSupport(String other) throws IOException {
        run(2,INPUT,OPTS+" "+other);
    }

    @ParameterizedTest @ValueSource(strings={"5e-8:6e-7","5e-8:5e-7","index:nearest","all:none",
            "trait:pooled","100:-1","strict:inclusive"})
    void refuseConflictingMode(String pair) throws IOException {
        String[] edit = pair.split(":");
        run(2,INPUT,OPTS.replace(edit[0],edit[1]));
    }
}

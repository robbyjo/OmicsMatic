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

class PlinkLeadsTest {
    @TempDir Path tmp;
    private static final String HEADER = "trait chr pos id p\n";
    private static final String TWO = HEADER + "X 1 1 a 1e-10\nY 1 2 b 1e-11\n";
    private static final String LD = "--r2-list 0.9,0.6 --kb 1 --bfile ";
    private int next;

    private Path run(int expected, String input, String options) throws IOException {
        Path file = tmp.resolve("table.tsv"), dest = tmp.resolve("result" + ++next);
        Files.writeString(file, input.replace(' ', '\t'));
        var args = new ArrayList<>(List.of("leads","--input",file.toString(),"--out",dest.toString(),
                "--genome-build","GRCh37"));
        for (String arg : options.split(" ")) args.add(arg.equals("PANEL") ? tmp.resolve("p").toString() : arg);
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (var messages = new PrintStream(bytes)) {
            assertEquals(expected, PlinkClumpCli.run(args.toArray(String[]::new),messages,messages), bytes::toString);
        }
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), bytes::toString);
            assertFalse(Files.exists(dest.resolve("loci.tsv")));
        }
        return dest;
    }

    private List<String> data(Path folder, String file) throws IOException {
        return Files.readAllLines(folder.resolve(file + ".tsv")).stream().skip(1)
                .map(line -> line.replace('\t',' ')).toList();
    }

    private void panel() throws IOException {
        Files.writeString(tmp.resolve("p.fam"),"f i 0 0 1 -9\nf j 0 0 2 -9\nf k 0 0 1 -9\nf l 0 0 2 -9\n");
        Files.writeString(tmp.resolve("p.bim"),"1 a 0 1 G T\n1 b 0 2 A C\n1 c 0 1001 A C\n");
        Files.write(tmp.resolve("p.bed"), new byte[]{0x6c,0x1b,1,-16,-16,-16});
    }

    @Test void suppressOnlyWithinTraitUsingStrongestRetainedNeighbor() throws IOException {
        var d = run(0, HEADER + "X 1 10 b 1e-8\nX 1 20 c 1e-10\nX 1 1 a 1e-400\n"
                + "Y 1 10 b 1e-9\nX 2 10 d 1e-7\nX 1 30 e 1e-9\n", "--scope pooled --lead-bp 10");
        assertEquals(List.of("X 1 30 e 1e-9 6 c 10","X 1 10 b 1e-8 1 a 9"),data(d,"suppressed"));
        assertEquals(4,data(d,"membership").size());
        assertTrue(data(d,"leads").get(0).contains("1e-400"));
    }

    @Test void roundLogScaleAndExactCutoff() throws IOException {
        String table = "trait round chr pos id neg_log10_p\nX 1 1 1 a 412\nX 2 1 1 a 7.50\nX 2 1 2 b 8\n";
        String options = "--scope trait --metric neg_log10_p --round 2 --cutoff 7.5 --boundary ";
        assertEquals(List.of("X 1 2 b 8 3"),data(run(0,table,options+"strict"),"leads"));
        assertEquals(2,data(run(0,table,options+"inclusive"),"leads").size());
        run(2, table,"--scope trait --metric neg_log10_p");
        run(2, TWO,"--scope trait --round 1");
    }

    @Test void intervalsMergeTransitivelyUsingOuterEdgeAndFlank() throws IOException {
        String table = "trait chr pos id p start end\nX 1 10 a .01 3 80\nY 1 50 b .03 49 60\n"
                + "Y 1 101 c .02 100 110\nZ 1 140 d .001 130 150\n";
        String opts = "--span input --flank-bp 5 --merge-bp 10 --gap ";
        var d = run(0,table,"--scope pooled "+opts+"le");
        assertEquals(List.of("none all 1 1 1 155 Z d 140 .001 4 4 4"),data(d,"loci"));
        assertEquals(3,data(run(0,table,"--scope pooled "+opts+"lt"),"loci").size());
        assertEquals(4,data(run(0,table,"--scope trait "+opts+"le"),"loci").size());
    }

    @Test void noPassingHitsHasActionableWarning() throws IOException {
        var d = run(0,TWO,"--scope pooled --cutoff 1e-11 --boundary strict");
        assertTrue(data(d,"loci").isEmpty());
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("No qualifying leads"));
    }

    @Test void independentCutoffsTiesBimOrderAndStrictRadius() throws IOException {
        panel();
        String table = HEADER + "X 1 2 b 1e-10\nX 1 1 a 1e-10\nY 1 2 b 1e-9\nY 1 1001 c 1e-8\n";
        var d = run(0,table,"--scope pooled --span members "+LD+"PANEL");
        var members = data(d,"membership");
        assertEquals(8,members.size());
        for (String r : List.of("0.9","0.6")) {
            assertTrue(data(d,"loci").contains(r+" all 1 1 1 2 X a 1 1e-10 1 2 3"));
            assertTrue(members.contains(r+" all 1 Y 1 2 b 1e-9 3 X a 1.0 false"));
            assertTrue(members.contains(r+" all 2 Y 1 1001 c 1e-8 4 Y c 1.0 true"));
        }
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("Tied index"));
        assertEquals(4,data(run(0,table,"--scope trait "+LD+"PANEL"),"loci").size());
    }

    @Test void distinctVariantAndPairCountsSurvivePhysicalMerge() throws IOException {
        var d = run(0,TWO+"Z 1 1 a 1e-20\n","--scope pooled --merge-bp 1 --gap le");
        assertEquals(List.of("none all 1 1 1 2 Z a 1 1e-20 3 2 3"),data(d,"loci"));
        assertEquals(1,data(d,"membership").stream().filter(s -> s.endsWith(" true")).count());
    }

    @Test void missingPanelSkipsAndWrongCoordinatesFail() throws IOException {
        run(3,TWO,"--scope pooled "+LD+"PANEL");
        panel();
        run(2,TWO.replace("1 2 b","1 3 b"),"--scope pooled "+LD+"PANEL");
        run(2,TWO.replace("2 b","2 absent"),"--scope pooled "+LD+"PANEL");
    }

    @ParameterizedTest @ValueSource(strings={"X 1 1 a .5","Y 2 1 a .2","Z 23 3 z .1","Z 1 3 z NaN",
            "Z 1 3 z 0","Z 1 3 z 1.01","Z 1 3 z -1e-20","Z 1 0 z .1"})
    void invalidRecords(String bad) throws IOException {
        run(2,TWO+bad+"\n","--scope pooled");
    }

    @ParameterizedTest @ValueSource(strings={"--gap lt","--merge-bp 5","--lead-bp -1","--kb 1",
            "--span members","--span input","--cutoff .01","--boundary inclusive","--r2-list .8",
            "--r2-list 0,-0 --kb 2 --bfile PANEL", "--r2-list 0.8,.80 --kb 2 --bfile PANEL"})
    void invalidPlans(String bad) throws IOException {
        run(2,TWO,"--scope trait "+bad);
    }
}

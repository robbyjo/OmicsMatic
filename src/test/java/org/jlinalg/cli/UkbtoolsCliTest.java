/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UkbtoolsCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "ID1 ID2 Kinship\n";

    private void file(String name, String text) throws IOException {
        if (text == null) return;
        if (name.endsWith(".gz")) {
            try (var z = new GZIPOutputStream(Files.newOutputStream(tmp.resolve(name)))) {
                z.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(tmp.resolve(name),text);
    }

    private Path run(int code, String eligible, String data, String... more) throws IOException {
        Path dir = tmp.resolve("selected");
        file("pairs.gz",data);
        file("participants",eligible == null ? null : "eid\n" + eligible);
        var args = new ArrayList<>(List.of("prune","--pairs",tmp.resolve("pairs.gz").toString(),
                "--samples",tmp.resolve("participants").toString(),"--out",dir.toString()));
        Collections.addAll(args,more);
        var errors = new ByteArrayOutputStream();
        assertEquals(code,UkbtoolsCli.run(args.toArray(String[]::new),System.out,new PrintStream(errors)),errors.toString());
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(errors.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(dir.resolve("WARNINGS.md")));
            for (String f : List.of("kept","removed","summary","decisions"))
                assertFalse(Files.exists(dir.resolve(f+".tsv")));
        }
        return dir;
    }

    @Test void thresholdEligibilityAndMissingness() throws Exception {
        Path d = run(0,"001\n1\n2\n3\n4\n","ID1\tID2\tHetHet\tIBS0\tKinship\n"
                + "001 1 0 0 .0884\n1 2 0 -1 .08840001\n2 3 0 0 NA\n2 5 0 0 .4\n4 2 0 0 -.03\n");
        assertEquals("eid\n2\n",Files.readString(d.resolve("removed.tsv")));
        assertEquals("eid\n001\n1\n3\n4\n",Files.readString(d.resolve("kept.tsv")));
        assertTrue(Files.readString(d.resolve("summary.tsv")).endsWith("0.0884\t5\t5\t1\t2\t1\t1\t1\t4\n"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("missing kinship"));
    }

    @Test void firstOccurrenceChangesWhenEdgesDisappear() throws Exception {
        Path d = run(0,"10\n20\n30\n40\n41\n42\n43\n44\n45\n46\n",HEADER
                + "30 10 .1\n20 40 .1\n30 41 .1\n30 42 .1\n10 44 .1\n10 45 .1\n10 46 .1\n20 43 .1\n");
        assertEquals("eid\n10\n20\n30\n",Files.readString(d.resolve("removed.tsv")));
        assertTrue(Files.readString(d.resolve("decisions.tsv")).endsWith("3\t30\t2\tmax-degree\tID1\t3\n"));
    }

    @Test void firstColumnDominatesEarlierRowInSecondColumn() throws Exception {
        Path d = run(0,"z\na\nb\nc\nd\ne\n",HEADER+"a b .2\nc b .2\nz d .2\nz e .2\n");
        assertEquals("eid\nz\nb\n",Files.readString(d.resolve("removed.tsv")));
        assertTrue(Files.readString(d.resolve("decisions.tsv")).contains("max-degree\tID2\t1"));
    }

    @Test void triangleRespectsReorderedColumnsThenRemovesNamedID2() throws Exception {
        Path d = run(0,"X\nY\nZ\n","ID2 Kinship ID1\nY .1 X\nZ .1 Y\nX .1 Z\n");
        assertEquals("eid\nY\nX\n",Files.readString(d.resolve("removed.tsv")));
        assertEquals("eid\nZ\n",Files.readString(d.resolve("kept.tsv")));
    }

    @Test void finalPairsFollowInputOrderAndLiteralId2() throws Exception {
        Path d = run(0,"a\nb\nc\nd\ne\n",HEADER+"e d .2\nb a .2\n");
        assertEquals("eid\nd\na\n",Files.readString(d.resolve("removed.tsv")));
        assertEquals("eid\nb\nc\ne\n",Files.readString(d.resolve("kept.tsv")));
    }

    @Test void repeatedEdgesRetainMultiplicityAndSelfPairsCountBothEndpoints() throws Exception {
        Path d = run(0,"a\nb\nc\n",HEADER+"a b .2\na b .2\nc c .25\n");
        assertEquals("eid\na\nc\n",Files.readString(d.resolve("removed.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("self-pairs"));
    }

    @Test void cutoffCanLeaveNoConflictingPairs() throws Exception {
        Path d = run(0,"x\ny\n",HEADER+"x y .29\n","--cutoff",".29");
        assertEquals("eid\n",Files.readString(d.resolve("removed.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("No eligible pair"));
    }

    @Test void emptyRelationRetainsAllParticipants() throws Exception {
        Path d = run(0,"t\n",HEADER);
        assertEquals("eid\nt\n",Files.readString(d.resolve("kept.tsv")));
    }

    @Test void missingPairs() throws Exception { run(3,"x\n",null); }
    @Test void missingRoster() throws Exception { run(3,null,HEADER); }
    @Test void badCutoff() throws Exception { run(2,"a\n",HEADER,"--cutoff","NaN"); }
    @Test void duplicateLabels() throws Exception { run(2,"a\na\n",HEADER); }
    @Test void unrelatedAdditionalIdColumn() throws Exception { run(2,"a\n","ID1 ID2 Kinship GROUP\n"); }
    @Test void invalidCoefficient() throws Exception { run(2,"x\ny\n",HEADER+"x y infinity\n"); }
    @Test void jaggedTable() throws Exception { run(2,"x\n",HEADER+"x y\n"); }
    @Test void optionsAndHelp() {
        var sink = new PrintStream(OutputStream.nullOutputStream());
        assertEquals(0,UkbtoolsCli.run(new String[]{"--help"},sink,sink));
        assertEquals(2,UkbtoolsCli.run(new String[]{"prune","--order","random"},sink,sink));
        assertEquals(2,UkbtoolsCli.run(new String[]{"other"},sink,sink));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AmlComparisonTest {
    @TempDir Path tmp;
    static final String FIRST = "s1\te1\tA\t.02\t1\ns2\te2\tA\t.5\t1\n";

    private Path run(int code, int size, int controls, String data) throws IOException {
        var path = Files.createTempDirectory(tmp,"case");
        var events = path.resolve("events.tsv");
        var people = path.resolve("subjects.tsv");
        var genes = path.resolve("genes.tsv");
        var out = path.resolve("out");
        Files.writeString(events,"sample\tevent\tgene\tvaf\tprotein_altering\n" + data);
        Files.writeString(genes,"gene\texclude\tpanel\nA\t0\t1\nB\t0\t0\nC\t1\t0\n");
        StringBuilder roster = new StringBuilder("sample\tpatient\tcohort\tfrequency_only\n");
        for (int i = 1; i <= size; i++)
            roster.append("s"+i+"\tp"+i+"\tdiscovery\t"+(i == size ? 1 : 0)+"\n");
        roster.append("again\tp1\tdiscovery\t0\n");
        for (int i = 1; i <= controls; i++) roster.append("c"+i+"\tq"+i+"\tcomparison\t0\n");
        Files.writeString(people,roster);
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            String[] args = {"clone-tracking","recurrence-compare","--source","cohorts","--input",events.toString(),
                    "--subjects",people.toString(),"--genes",genes.toString(),"--out",out.toString(),"--no-log","--no-config"};
            assertEquals(code,JLinAlgCli.run(args,log,log),buffer::toString);
        }
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        if (code != 0) {
            assertTrue(warnings.contains(code == 2 ? "FAIL2" : "SKIP3"));
            for (String name : List.of("contrasts","summary","review","genes"))
                assertFalse(Files.exists(out.resolve(name+".tsv")));
        } else assertTrue(warnings.contains("unadjusted"));
        return out;
    }

    @Test void onlyDiscoverySelectsAndIndividualsCountOnce() throws IOException {
        var result = run(0,4,4,FIRST + "again\te3\tA\t.03\t1\ns4\te4\tA\t.05\t1\n"
                + "c1\te1\tB\t.1\t1\nc2\te2\tB\t.1\t1\ns1\te5\tB\t.2\t1\ns4\te6\tB\t.2\t1\n");
        var rows = Files.readAllLines(result.resolve("contrasts.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("A\t4\t3\t4\t0\t75.0\t"));
        assertEquals(1.0/7,Double.parseDouble(rows.get(1).split("\t")[6]),1e-14);
        assertEquals("B\t4\t2\t4\t2\tNA\tNA\tNOT_RECURRENT",rows.get(2));
    }

    @Test void exactBoundaryAndBelow() throws IOException {
        var pass = run(0,50,2,FIRST);
        var low = run(0,51,2,FIRST);
        assertTrue(Files.readAllLines(pass.resolve("contrasts.tsv")).get(1).endsWith("TESTED"));
        assertEquals("A\t51\t2\t2\t0\tNA\tNA\tBELOW_4_PERCENT",Files.readAllLines(low.resolve("contrasts.tsv")).get(1));
        assertTrue(Files.readString(low.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void directionAndConstantMargins() throws IOException {
        var out = run(0,4,2,FIRST+"c1\te1\tA\t.4\t1\nc2\te2\tA\t.9\t1\n"
                +"s1\te3\tB\t.02\t1\ns2\te3\tB\t.02\t1\ns3\te3\tB\t.1\t1\ns4\te3\tB\t.4\t1\n"
                +"c1\te3\tB\t.2\t1\nc2\te3\tB\t.2\t1\n");
        var rows = Files.readAllLines(out.resolve("contrasts.tsv"));
        assertTrue(rows.get(1).contains("\t-50.0\t"));
        assertEquals("B\t4\t4\t2\t2\t0.0\t1.0\tTESTED",rows.get(2));
    }

    @Test void missingComparisonSkipsWithoutPartialTables() throws IOException {
        assertTrue(Files.readString(run(3,4,0,FIRST).resolve("WARNINGS.md")).contains("comparison cohort"));
    }

    @Test void repeatedEventFails() throws IOException {
        run(2,4,2,FIRST+FIRST);
    }

    @Test void uniqueChEventsAndPatientGenePairs() throws IOException {
        var first = List.of("p1",".25","X","a");
        var rows = List.of(first, first, List.of("p1","2.5E-1","X","b"));
        var warnings = new ArrayList<String>();
        AmlComparison.tally(List.of(List.of("p1"),List.of("p2")),rows,tmp,warnings);
        assertEquals("3\t2\t1\t1\t2\t1\t0.5",Files.readAllLines(tmp.resolve("ch-summary.tsv")).get(1));
        assertEquals("X\t1",Files.readAllLines(tmp.resolve("ch-genes.tsv")).get(1));
        assertTrue(warnings.get(0).contains("Duplicate"));
    }

    @Test void conflictingOrUnknownChEventsFail() {
        var first = List.of("p1",".25","X","a");
        for (var bad : List.of(List.of("p2",".25","X","a"),List.of("p1",".2","X","a"),List.of("p1","25","X","b")))
            assertThrows(IOException.class, () -> AmlComparison.tally(List.of(List.of("p1")),
                    List.of(first,bad),tmp,new ArrayList<>()));
        assertFalse(Files.exists(tmp.resolve("ch-summary.tsv")));
    }
}

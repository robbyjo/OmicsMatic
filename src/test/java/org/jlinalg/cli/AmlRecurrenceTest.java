/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AmlRecurrenceTest {
    @TempDir Path tmp;
    private static final String PEOPLE = "sample\tpatient\tcohort\tfrequency_only\n";
    private static final String GENES = "gene\texclude\tpanel\n";
    private static final String EVENTS = "sample\tevent\tgene\tvaf\tprotein_altering\n";
    private static final String ROSTER = PEOPLE + "s1\tp1\tdiscovery\t0\ns2\tp1\tdiscovery\t0\n"
            + "s3\tp2\tdiscovery\t0\ns4\tp3\tdiscovery\t1\ns5\tp4\tdiscovery\t0\n";
    private static final String TARGETS = GENES + "A\t0\t1\nB\t0\t1\nC\t1\t0\nD\t0\t0\n";
    private static final String FIRST = "s1\te1\tA\t.02\t1\n";

    private Path run(int code, String people, String genes, String events) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"case");
        Path input = dir.resolve("events.tsv"), roster = dir.resolve("people.tsv"), panel = dir.resolve("genes.tsv");
        Path out = dir.resolve("result");
        if (people != null) Files.writeString(roster,people);
        if (genes != null) Files.writeString(panel,genes);
        if (events != null) Files.writeString(input,events);
        String[] args = {"clone-tracking","recurrence","--input",input.toString(),"--subjects",roster.toString(),
                         "--genes",panel.toString(),"--out",out.toString(),"--no-config","--no-log"};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,JLinAlgCli.run(args,stream,stream),log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(tag) && warning.contains(tag));
            for (String name : List.of("review.tsv","genes.tsv","summary.tsv","work"))
                assertFalse(Files.exists(out.resolve(name)));
        } else assertTrue(warning.contains("Churchill execution is skipped"));
        return out;
    }

    @Test void distinctPatientsAndExplicitFrequencyOnly() throws IOException {
        String events = EVENTS + FIRST + "s1\te2\tA\t.70\t1\ns2\te1\tA\t.02\t1\ns4\te1\tA\t1\t1\n"
                + "s3\te3\tA\t.019999999999999999999999\t1\ns3\te4\tA\t.6\t0\ns3\te5\tC\t.8\t1\n"
                + "s2\te6\tB\t2E-2\t1\ns3\te7\tB\t.4\t1\ns4\te8\tB\t.21\t1\n";
        Path out = run(0,ROSTER,TARGETS,events);
        var rows = Files.readAllLines(out.resolve("genes.tsv"));
        assertEquals(List.of("A\tdiscovery\t1\t4\t3\t2\t1\t0.5\tBELOW_TWO\t0\t0",
                "B\tdiscovery\t1\t4\t3\t3\t2\t0.75\tRECURRENT\t1\t1",
                "D\tdiscovery\t0\t4\t3\t0\t0\t0.0\tBELOW_TWO\t0\t0"),rows.subList(1,rows.size()));
        assertEquals("10\t1\t1\t1\t7",Files.readAllLines(out.resolve("review.tsv")).get(1));
        assertEquals("discovery\t4\t3\t3\t1\t1\t1\t1\t2\t3\t1",
                Files.readAllLines(out.resolve("summary.tsv")).get(1));
    }

    @Test void comparatorCannotSelectGenes() throws IOException {
        String roster = ROSTER + "c1\tq1\tcomparison\t0\nc2\tq2\tcomparison\t0\n";
        var out = run(0,roster,TARGETS,EVENTS+FIRST+"s3\te4\tA\t.02\t1\nc1\te5\tB\t1\t1\nc2\te2\tB\t.6\t1\n");
        var rows = Files.readAllLines(out.resolve("genes.tsv"));
        assertTrue(rows.contains("B\tcomparison\t1\t2\t2\t2\t2\t1.0\tRECURRENT\t0\t0"));
        assertTrue(rows.contains("A\tcomparison\t1\t2\t2\t0\t0\t0.0\tBELOW_TWO\t1\t0"));
        assertEquals("comparison\t2\t2\t3\t1\t1\t0\t0\t2\t2\t0",
                Files.readAllLines(out.resolve("summary.tsv")).get(2));
    }

    @Test void fourPercentThresholdUsesFullDenominator() throws IOException {
        StringBuilder roster = new StringBuilder(PEOPLE);
        for (int i=1; i<=50; i++) roster.append("s"+i+"\tp"+i+"\tdiscovery\t0\n");
        String events = EVENTS+FIRST+"s2\te1\tA\t.03\t1\n";
        var fifty = run(0,roster.toString(),TARGETS,events);
        var more = run(0,roster+"s51\tp51\tdiscovery\t1\n",TARGETS,events);
        assertTrue(Files.readAllLines(fifty.resolve("genes.tsv")).get(1).endsWith("RECURRENT\t1\t1"));
        assertTrue(Files.readAllLines(more.resolve("genes.tsv")).get(1).endsWith("RECURRENT\t1\t0"));
    }

    @Test void emptyEventsWarnAndNoPanelStaysUnknown() throws IOException {
        var out = run(0,ROSTER,GENES+"A\t0\t0\n",EVENTS);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertTrue(Files.readAllLines(out.resolve("summary.tsv")).get(1).endsWith("\t0\tNA\tNA"));
    }

    @Test void rejectAmbiguousOrIncompleteInputs() throws IOException {
        for (String row : List.of(FIRST, "s2\tNA\tA\t.1\t1\n","s2\te3\tZ\t0\t1\n",
                "bad\te1\tA\t.7\t1\n","s2\te2\tA\t.2\t-\n","s3\te4\tA\t1.01\t1\n",
                "s3\te4\tA\tNaN\t1\n","s3\te4\tA\t1e-2000000\t1\n"))
            run(2,ROSTER,TARGETS,EVENTS+FIRST+row);
        run(2,ROSTER+"s6\tp1\tcomparison\t0\n",TARGETS,EVENTS);
        run(2,ROSTER+"s6\tp1\tdiscovery\t1\n",TARGETS,EVENTS);
        run(2,ROSTER+"s1\tp7\tdiscovery\t0\n",TARGETS,EVENTS);
        run(2,ROSTER,TARGETS+"A\t1\t0\n",EVENTS);
        run(2,ROSTER,GENES+"A\t1\t0\n",EVENTS+FIRST);
        run(2,ROSTER,TARGETS,"wrong header\n");
    }

    @Test void unavailableInputs() throws IOException {
        run(3,null,TARGETS,EVENTS);
        run(3,ROSTER,null,EVENTS);
        run(3,ROSTER,TARGETS,null);
    }

    @Test void pinnedWorkbookOnly() throws IOException {
        Path input = Files.writeString(tmp.resolve("unverified.xlsx"),"other"), out=tmp.resolve("result");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(2, CloneTrackingCli.run(new String[]{"recurrence-table","--input",input.toString(),
                    "--out",out.toString()},stream,stream));
        }
        assertTrue(log.toString().contains("SHA-256"));
        assertFalse(Files.exists(out.resolve("frequencies.tsv")));
    }
}

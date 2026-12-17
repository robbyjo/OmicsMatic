/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SvRareCliTest {
    @TempDir Path dir;
    private static final String CALLS = "family\tsample\tchrom\tstart\tend\tsv_id\tcopies\tfilter\n";
    private static final String GENES = "gene\tchrom\tstart\tend\tcds_start\tcds_end\thi\n"
            +"A\tchr1\t100\t500\t220\t235\t3\nA\t1\t100\t500\t400\t420\t3\nB\t1\t15\t500\t115\t125\t2\n";

    private String save(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private Path check(int expected, String... opts) throws IOException {
        Path out = dir.resolve("out");
        var args = new ArrayList<>(List.of("inversions"));
        args.addAll(List.of(opts));
        args.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,SvRareCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")),bytes::toString);
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"),bytes::toString);
            try (var paths = Files.list(out)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private String inv(String family, String sample, int a, int b, int copies) {
        return family+"\t"+sample+"\t1\t"+a+"\t"+b+"\tMantaINV:"+a+":"+b+"\t"+copies+"\tPASS\n";
    }

    private Path run(int status, String rows) throws IOException {
        return check(status,"--calls",save("calls",CALLS+rows),"--targets",save("targets",GENES));
    }

    @Test void acFiveAndTransitiveNeighbors() throws IOException {
        // Intersection 90 / union 110 for neighbors, 80 / 120 for the endpoints.
        String calls = inv("F","p",190,290,1) + inv("F","m",200,300,2) + inv("G","q",210,310,2);
        Path out = run(0,calls);
        assertEquals("INV1\t1\t190\t310\t3\t3\t2\t5\ttrue",Files.readAllLines(out.resolve("clusters.tsv")).get(1));
        assertEquals(4,Files.readAllLines(out.resolve("prioritized.tsv")).size());
    }

    @Test void exactThresholdAndNoEndpointPadding() throws IOException {
        String calls = inv("F","p",100,200,1)+inv("G","q",100,180,1)
                +inv("H","r",200,250,1)+inv("I","s",200,239,1);
        var rows = Files.readAllLines(run(0,calls).resolve("clusters.tsv"));
        assertEquals(4,rows.size());
        assertEquals("INV1\t1\t100\t200\t2\t2\t2\t2\ttrue",rows.get(1));
    }

    @Test void countAllBeforeGeneOrSupportFiltering() throws IOException {
        String calls = inv("F","p",60,120,2)+inv("G","q",60,120,2)
                +inv("H","r",60,120,2).replace("PASS","NoPairSupport");
        Path out = run(0,calls);
        assertEquals(1,Files.readAllLines(out.resolve("prioritized.tsv")).size());
        assertEquals(3,Files.readAllLines(out.resolve("screen.tsv")).stream().filter(s -> s.endsWith("above_ac_limit")).count());
    }

    @Test void screeningUsesEachCallsOwnCoordinates() throws IOException {
        String calls = inv("F","p",1,550,1)+inv("G","q",30,100,1)
                +inv("H","r",200,234,1)+inv("I","s",220,235,1)
                +inv("I","s",400,420,1).replace("PASS","MinQUAL;NoPairSupport");
        Path out = run(0,calls);
        var rows = Files.readAllLines(out.resolve("screen.tsv"));
        assertTrue(rows.get(1).endsWith("no_target_breakpoint"));
        assertTrue(rows.get(2).endsWith("prioritized"));
        assertTrue(rows.get(3).endsWith("no_coding_exon_spanned"));
        assertTrue(rows.get(4).endsWith("prioritized"));
        assertTrue(rows.get(5).endsWith("no_pair_support"));
        assertEquals(3,Files.readAllLines(out.resolve("prioritized.tsv")).size());
    }

    @Test void sameCarrierContributesCopiesOncePerCluster() throws IOException {
        Path out = run(0,inv("F","p",190,290,2)+inv("F","p",190,280,2));
        assertEquals("INV1\t1\t190\t290\t2\t1\t1\t2\ttrue",Files.readAllLines(out.resolve("clusters.tsv")).get(1));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("each carrier once"));
    }

    @Test void conflictingDosageLeavesNoPartialOutput() throws IOException {
        run(2,inv("F","p",10,100,1)+inv("F","p",190,290,2)+inv("F","p",190,280,1));
    }

    @Test void disallowFamilyReassignment() throws IOException {
        run(2,inv("F","p",190,290,1)+inv("G","p",450,490,1));
    }

    @Test void rejectMismatchedBuild() throws IOException {
        String input = CALLS.stripTrailing()+"\tassembly\n"+inv("F","p",100,200,1).stripTrailing()+"\tGRCh37\n";
        check(2,"--calls",save("calls",input),"--targets",save("targets",GENES));
    }

    @Test void skipMissingPanel() throws IOException {
        check(3,"--calls",save("calls",CALLS+inv("F","p",100,200,1)),"--targets",dir.resolve("absent").toString());
    }
}

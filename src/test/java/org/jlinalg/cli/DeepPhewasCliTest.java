/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class DeepPhewasCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream log = new ByteArrayOutputStream();
    static final String DEFS = "phecode\tl1\tu1\tl2\tu2\tl3\tu3\tsex_num\n"
            + "5\t4\t6\t7\t7.5\t9\t10\t\n11\t0\t0\t0\t0\t0\t0\tNA\n12\t0\t0\t0\t0\t0\t0\t1\n";
    static final String EVENTS = "eid\tcode\tdate\tsource\n";

    @BeforeEach void prepare() throws IOException {
        Files.writeString(dir.resolve("people"), "eid\n001\n1\n2\n3\n4\n5\n6\n7\n8\n");
        Files.writeString(dir.resolve("defs"), DEFS);
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(dir.resolve("map.gz")))) {
            gzip.write(("ICD10,PHECODE\nA,5.0\nA,5\nA,11\nB,4\nC,6\nD,7\nE,7.5\nF,9\nG,10\n")
                    .getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Files.writeString(dir.resolve("events"), EVENTS + "001\tA\t2022-01-01\tMD\n001\tB\t2018-01-01\tICD10_1\n"
                + "001\tA\t2020-04-02\tICD10_2\n1\tA\t2021-02-03\tICD10_1\n"
                + "2\tB\t2021-01-01\tMD\n3\tC\t2021-01-01\tMD\n4\tD\t2021-01-01\tMD\n"
                + "5\tE\t2021-01-01\tMD\n6\tF\t2021-01-01\tMD\n7\tG\t2021-01-01\tMD\n"
                + "8\tA\tNA\tMD\n8\ta\t2021-01-01\tMD\n8\tA\t2021-01-01\tICD10_3\n");
    }

    Path run(int code, String selected, String... more) throws IOException {
        Path out = dir.resolve("result");
        var args = new ArrayList<>(List.of("deep", "--input", dir.resolve("events").toString(),
                "--map", dir.resolve("map.gz").toString(), "--definitions", dir.resolve("defs").toString(),
                "--roster", dir.resolve("people").toString(), "--out", out.toString(), "--phecodes", selected));
        args.addAll(List.of(more));
        try (var stream = new PrintStream(log)) {
            assertEquals(code, PhewasMapCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve("phenotypes.tsv")));
            assertFalse(Files.exists(out.resolve("summary.tsv")));
        }
        return out;
    }

    @Test void countsPrecedeAllThreeClosedExclusionRanges() throws IOException {
        Path out = run(0, "5,11");
        var rows = Files.readAllLines(out.resolve("phenotypes.tsv"));
        assertEquals(19, rows.size());
        assertEquals("5\t001\t4\t2020-04-02\t2\tcase", rows.get(1));
        assertEquals("5\t1\t2\t2021-02-03\t1\tcase", rows.get(2));
        for (int i = 2; i <= 7; i++) assertEquals("5\t" + i + "\tNA\tNA\t0\texcluded", rows.get(i+1));
        assertEquals("5\t8\t0\tNA\t0\tcontrol", rows.get(9));
        assertEquals("11\t001\t2\t2020-04-02\t2\tcase", rows.get(10));
        assertEquals("5\t2\t1\t6\t0\t3", Files.readAllLines(out.resolve("summary.tsv")).get(1));
        assertTrue(log.toString().contains("1 other-source rows, 1 incomplete rows and 1 unmapped"));
        assertTrue(log.toString().contains("Duplicate map links"));
    }

    @Test void repeatedMapLinksDoNotMeetRecordThreshold() throws IOException {
        Path out = run(0, "5.00", "--min-records", "2");
        var rows = Files.readAllLines(out.resolve("phenotypes.tsv"));
        assertEquals("5\t1\t2\t2021-02-03\t1\tbelow_threshold", rows.get(2));
        assertEquals("5\t1\t1\t6\t1\t3", Files.readAllLines(out.resolve("summary.tsv")).get(1));
    }

    @Test void absentTableSkips() throws IOException {
        Files.delete(dir.resolve("map.gz"));
        run(3, "5");
    }
    @Test void unobservedTargetsSkip() throws IOException {
        Files.writeString(dir.resolve("events"), EVENTS + "8\tB\t2021-02-03\tICD10_1\n");
        run(3, "5,11");
    }
    @ParameterizedTest @ValueSource(strings={"12","13","5,5.0","-5","5,"})
    void rejectsUnsupportedTargets(String targets) throws IOException { run(2, targets); }
    @Test void duplicateRosterFails() throws IOException {
        Files.writeString(dir.resolve("people"), "eid\n1\n1\n");
        run(2, "5");
    }
    @Test void reversedRangeFails() throws IOException {
        Files.writeString(dir.resolve("defs"), DEFS.replace("7.5", "6.5"));
        run(2, "5");
    }
    @Test void badDateFails() throws IOException {
        Files.writeString(dir.resolve("events"), EVENTS + "8\tA\t2021-02-29\tMD\n");
        run(2, "5");
    }
    @Test void unknownPersonFails() throws IOException {
        Files.writeString(dir.resolve("events"), EVENTS + "9\tA\t2021-02-28\tMD\n");
        run(2, "5");
    }
}

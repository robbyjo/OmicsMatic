/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OncodriveFmlTest {
    @TempDir Path root;
    private static final String M = "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n";
    private static final String E = "CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\n";
    private static final String OUTPUT = "oncodrivefml.tsv.gz";

    @BeforeEach void setup() throws IOException {
        file("ref.fa", ">chr1\n" + "A".repeat(100) + "\n");
        file("weights.json", "{\"AAA>C\":1,\"AAA>G\":2}");
        file("mutations", M + "1\t5\tA\tC\tx\n1\t5\tA\tC\ty\n1\t30\tA\tC\tz\n");
        file("elements", E + "1\t5\t12\tfirst\tA\n1\t28\t35\tsecond\tB\n");
        file("scores", "1\t5\tA\tC\t6\n1\t12\tA\tG\t6\n1\t30\tA\tC\t0\n1\t32\tA\tG\t2\n");
    }

    private void file(String name, String content) throws IOException {
        Files.writeString(root.resolve(name), content);
    }

    private Path run(int code, String... more) throws IOException {
        var args = new ArrayList<>(List.of("fml", "--reference", root.resolve("ref.fa").toString(),
                "--seed","17","--sampling","200","--sampling-max","200"));
        for (String k : List.of("mutations","elements","scores")) args.addAll(List.of("--"+k,root.resolve(k).toString()));
        if (!List.of(more).contains("--signature")) args.addAll(List.of("--signature",root.resolve("weights.json").toString()));
        var out = root.resolve("output");
        args.addAll(List.of("--out",out.toString()));
        args.addAll(List.of(more));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, IntogenCli.run(args.toArray(String[]::new), log, log), bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(code == 0 ? "P042" : code == 2 ? "FAIL2" : "SKIP3"));
        assertEquals(code == 0, Files.isRegularFile(out.resolve(OUTPUT)));
        assertEquals(code == 0, Files.isRegularFile(out.resolve("elements.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
        return out;
    }

    @Test void tiesCountInBothTailsAndOneEligibleGeneGetsNoCorrection() throws IOException {
        var out = run(0);
        try (var table = IntogenTables.open(out.resolve(OUTPUT),List.of("P_VALUE","SYMBOL","Q_VALUE"))) {
            var rows = table.getRecords();
            assertEquals(2, rows.size());
            var first = rows.stream().filter(r -> r.get("SYMBOL").equals("A")).findFirst().orElseThrow();
            assertEquals("2", first.get("SAMPLES"));
            assertEquals("1", first.get("MUTS_RECURRENCE"));
            assertEquals(1, Double.parseDouble(first.get("P_VALUE")));
            assertEquals(1, Double.parseDouble(first.get("P_VALUE_NEG")));
            for (var row : rows) {
                assertEquals("", row.get("Q_VALUE"));
                assertEquals("", row.get("Q_VALUE_NEG"));
            }
        }
    }

    @Test void repeatedAllelesAndPartialMultiBaseScores() throws IOException {
        file("mutations", M + "1\t5\t-\tA\tx\n1\t5\tAA\tCG\tx\n1\t6\tA\tC\ty\n1\t30\t-\tC\tz\n1\t30\tA\tC\tw\n");
        file("scores", "1\t5\tA\tC\t6\n1\t6\tA\tC\t8\n1\t30\tA\tC\t0\n1\t32\tA\tG\t2\n");
        var out = run(0);
        try (var table = IntogenTables.open(out.resolve(OUTPUT),List.of("SAMPLES","SYMBOL"))) {
            var rows = table.getRecords();
            assertEquals(2, rows.size());
            for (var row : rows) {
                assertFalse(row.get("Q_VALUE").isBlank());
                assertFalse(row.get("Q_VALUE_NEG").isBlank());
                assertEquals("2", row.get("SAMPLES"));
                assertEquals("1", row.get("SYMBOL").equals("A") ? row.get("MNP") : row.get("INDELS"));
            }
        }
        String notes = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(notes.contains("1 repetitive indels") && notes.contains("Partly scored MNPs: 1"));
    }

    @Test void noMatchingScoresReturnsExplicitlyEmptyResult() throws IOException {
        file("mutations", M + "1\t6\tA\tC\tx\n");
        var out = run(0);
        try (var reader = IntogenTables.reader(out.resolve(OUTPUT))) {
            assertEquals(1, reader.lines().count());
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No tested elements"));
        assertTrue(Files.readString(out.resolve("elements.tsv")).contains("no-scored-mutations"));
    }

    @Test void overlappingSegmentsShareMnpStateWithinAnElement() throws IOException {
        file("elements", E + "1\t4\t9\tfirst\tA\n1\t5\t12\tfirst\tA\n");
        file("mutations", M + "1\t5\tAA\tCC\tx\n");
        file("scores", "1\t5\tA\tC\t2\n1\t6\tA\tC\t3\n1\t7\tA\tC\t4\n");
        var out = run(0);
        try (var table = IntogenTables.open(out.resolve(OUTPUT), List.of("MNP", "MUTS_RECURRENCE"))) {
            var row = table.iterator().next();
            assertEquals("2", row.get("MNP"));
            assertEquals("2", row.get("MUTS_RECURRENCE"));
            assertEquals("1", row.get("SAMPLES"));
            assertEquals(1.0, Double.parseDouble(row.get("P_VALUE_NEG")));
        }
    }

    @Test void missingInputSkips() throws IOException {
        run(3, "--signature", root.resolve("missing.json").toString());
    }

    @Test void masslessSignatureFailsBeforePublication() throws IOException {
        file("weights.json","{\"TTA>G\":3}");
        var out = run(2);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("signature mass"));
    }

    @Test void repeatedSignatureKeyInvalid() throws IOException {
        file("weights.json","{\"AAA>C\":3,\"AAA>C\":1}");
        run(2);
    }
}

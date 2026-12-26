/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OncodriveClustlTest {
    @TempDir Path root;
    private static final String M = "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n";
    private static final String E = "CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\n";
    private static final String OUTPUT = "elements_results.txt";

    @BeforeEach void setup() throws IOException {
        file("ref.fa", ">chr1\n" + "A".repeat(300) + "\n");
        file("weights.json", "{\"AAA>C\":2,\"AAA>G\":3,\"AAA>T\":4}");
        file("mutations", M + "1\t80\tA\tC\ta\n1\t80\tA\tC\tb\n1\t80\tA\tC\tc\n1\t80\tA\tC\td\n1\t165\tA\tC\tx\n");
        file("regions", E + "1\t40\t120\tG1\tSAME\n1\t160\t180\tG2\tBELOW\n1\t211\t225\tG3\tEMPTY\n");
    }

    private void file(String name, String content) throws IOException {
        Files.writeString(root.resolve(name), content);
    }

    private Path run(int code, String... more) throws IOException {
        var args = new ArrayList<>(List.of("clustl", "--reference", root.resolve("ref.fa").toString(),
                "--seed","17"));
        for (String k : List.of("mutations","regions")) args.addAll(List.of("--"+k,root.resolve(k).toString()));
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
        assertEquals(code == 0, Files.isRegularFile(out.resolve("clusters_results.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
        return out;
    }

    @Test void originalRepeatedSiteAndMaskedRows() throws IOException {
        Path out = run(0);
        try (var t = IntogenTables.open(out.resolve(OUTPUT), List.of("SCORE","P_ANALYTICAL","Q_ANALYTICAL"))) {
            var rows = t.getRecords();
            assertEquals(3, rows.size());
            var top = rows.get(0);
            assertEquals("SAME", top.get("SYMBOL"));
            assertEquals("1075", top.get("SIM_CLUSTERS"));
            assertEquals("400.0", top.get("SCORE"));
            assertEquals(0.0008334681725774959, Double.parseDouble(top.get("P_ANALYTICAL")), 2e-15);
            assertEquals(top.get("P_ANALYTICAL"), top.get("Q_ANALYTICAL"));
            for (var low : rows.subList(1,3)) {
                assertEquals("", low.get("SCORE"));
                assertEquals("", low.get("P_ANALYTICAL"));
            }
        }
        assertTrue(Files.readString(out.resolve("clusters_results.tsv")).contains("\t80,80\t80\t1\t4\t4\t1.0\t400.0\t"));
        assertTrue(Files.readString(out.resolve("eligibility.tsv")).contains("\t1265576559\ttested"));
    }

    @Test void noClusterKeepsZeroAndWarnsAgainstFitting() throws IOException {
        file("mutations", M + "1\t40\tA\tT\ta\n1\t119\tA\tG\tb\n");
        var out = run(0);
        assertTrue(Files.readString(out.resolve("eligibility.tsv")).contains("no_cluster"));
        assertTrue(Files.readString(out.resolve(OUTPUT)).contains("\t2\t0\t0\t\t0.0\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No elements tested"));
    }

    @Test void noSignatureMassIsDocumentedAndMasked() throws IOException {
        file("weights.json", "{\"TTA>G\":1}");
        var out = run(0);
        assertTrue(Files.readString(out.resolve("eligibility.tsv")).contains("no_signature_mass"));
        assertEquals(1, Files.readAllLines(out.resolve("clusters_results.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero signature mass"));
    }

    @Test void missingRequiredFileSkips() throws IOException {
        run(3, "--signature", root.resolve("absent.json").toString());
    }

    @Test void invalidWeightsFail() throws IOException {
        file("weights.json", "{\"AAA>C\":-2}");
        run(2);
    }

    @Test void referenceMismatchFailsBeforePublishing() throws IOException {
        file("mutations", M + "1\t80\tG\tC\ta\n1\t80\tA\tC\tb\n");
        assertTrue(Files.readString(run(2).resolve("WARNINGS.md")).contains("REF mismatch"));
    }

    @Test void everyHundredEligibleGenesConsumeOneNewSeed() throws IOException {
        file("mutations", M + "1\t40\tA\tT\ta\n1\t119\tA\tG\tb\n");
        var intervals = new StringBuilder(E);
        for (int i = 0; i < 101; i++) intervals.append("1\t40\t120\tG").append(i).append("\tS").append(i).append('\n');
        file("regions", intervals.toString());
        var rows = Files.readAllLines(run(0).resolve("eligibility.tsv"));
        assertEquals(102, rows.size());
        assertEquals(100, rows.stream().filter(s -> s.contains("\t1265576559\t")).count());
        assertTrue(rows.get(101).endsWith("\tno_cluster"));
    }
}

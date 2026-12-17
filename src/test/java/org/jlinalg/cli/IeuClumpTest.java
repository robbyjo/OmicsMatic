/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IeuClumpTest {
    @TempDir Path tmp;
    final List<String> warnings = new ArrayList<>();
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private Path file(String text) throws IOException {
        return Files.writeString(tmp.resolve("data.tsv"), text);
    }

    private int invoke(String... args) {
        var stream = new PrintStream(messages);
        return IeuClump.run(args, stream, stream);
    }

    @Test void preservesGroupOrderRowsAndDuplicateMembership() throws Exception {
        var table = IeuClump.read(file("rsid\tpval\tid\textra\nrs8\t.4\tZ\t1\nrs9\t.5\tA\t3\n"
                + "rs8\t.2\tZ\t4\nrs0\t.1\tZ\t5\n"), true, .99, warnings);
        assertEquals(List.of("Z","A"), List.copyOf(table.groups().keySet()));
        assertEquals(1, table.groups().get("A").size());
        var leads = IeuClump.leads(file(" CHR F SNP BP P\n 1 1 rs8 123 0.2\n\n"),
                table.variants(), Set.of("rs8", "rs0"));
        assertEquals(List.of("rs8\t.4\tZ\t1","rs8\t.2\tZ\t4"), table.groups().get("Z").stream()
                .filter(r -> leads.contains(r.rsid())).map(IeuClump.Row::text).toList());
        assertTrue(warnings.isEmpty());
    }

    @Test void pAliasAddsColumnAndStableGroup() throws IOException {
        var table = IeuClump.read(file("p\trsid\n1e-09\trs5\n"), true, .99, warnings);
        assertEquals("p\trsid\tpval\tid", table.header());
        assertEquals("1e-09\trs5\t1e-09\t1", table.groups().get("1").get(0).text());
        assertEquals(2, warnings.size());
    }

    @Test void missingPUsesConfiguredP1() throws IOException {
        var table = IeuClump.read(file("rsid\tid\nrs7\tABC\n"), true, .002, warnings);
        assertEquals("rs7\tABC\t0.002", table.groups().get("ABC").get(0).text());
        assertTrue(warnings.get(0).contains("--p1"));
    }

    @Test void localPoolsAllIdsAndUsesPval() throws IOException {
        var table = IeuClump.read(file("rsid\tp\tid\tpval\nrs7\t0\tABC\t1\nrs8\t0\tXYZ\t.3\n"), false, .99, warnings);
        assertEquals(Set.of("all"), table.groups().keySet());
        assertEquals(1, table.groups().get("all").get(0).p());
        assertThrows(IOException.class, () -> IeuClump.read(file("rsid\tp\nrs1\t1\n"), false, .99, warnings));
    }

    @Test void badProbabilitiesRejected() {
        for (var bad : List.of("-0.1", "NaN", "NA", ".", " ", "1e-500", "1.2", "0x1p0", "Infinity", ""))
            assertThrows(IllegalArgumentException.class, () -> IeuClump.read(file("rsid\tpval\nrs1\t" + bad + "\n"),
                    true, .99, warnings), bad);
    }

    @Test void malformedTablesRejected() {
        for (var bad : List.of("", "rsid\tid\n", "snp\ns\n", "rsid\tid\ns1\tNA\n", "rsid\na b\n", "rsid\n.\n",
                "rsid\tpval\tpval\ns1\t0\t1\n", "rsid\tid\ns1\n", "rsid\nrs1\textra\n"))
            assertThrows(IOException.class, () -> IeuClump.read(file(bad), true, .99, warnings), bad);
    }

    @Test void countsPanelMembershipWithLiteralIdentifiers() throws IOException {
        assertEquals(Set.of("001","rs1"), IeuClump.panel(file("1 001 9 G C\n1 rs1 0 10 T A\n1 rs2 0 11 C G\n"),
                Set.of("001","1","rs1","rs3")));
        assertThrows(IOException.class, () -> IeuClump.panel(file("1 rs1 0 1 T A\n1 rs1 0 2 A C\n"), Set.of("rs1")));
        assertThrows(IOException.class, () -> IeuClump.panel(file("1 rs1\n"), Set.of("rs1")));
    }

    @Test void noHitMissingReportIsErrorInVersionOne() {
        var failure = assertThrows(IOException.class,
                () -> IeuClump.leads(tmp.resolve("missing.clumped"), Set.of("rs1"), Set.of("rs1")));
        assertTrue(failure.getMessage().contains("--p1"));
    }

    @Test void rejectsMalformedDuplicateAndForeignLeads() {
        for (var invalid : List.of("", "CHR SNP\n", "SNP SNP\nrs1 rs1\n", "SNP\nrs1\nrs1\n", "CHR SNP\n1\n",
                "CHR SNP\n1 rs2\n", "CHR SNP\n1 rs3\n", "CHR SNP\n1 rs4\n"))
            assertThrows(IOException.class, () -> IeuClump.leads(file(invalid), Set.of("rs1","rs2"), Set.of("rs1","rs3")));
    }

    private String[] args(Path input, Path output, String key, String value) {
        return new String[]{"--input", input.toString(), "--plink", tmp.resolve("missing").toString(),
                "--bfile", tmp.resolve("panel").toString(), "--out", output.toString(), key, value};
    }

    @Test void missingRuntimePublishesOnlySkipDiagnostics() throws IOException {
        Path output = tmp.resolve("out");
        assertEquals(3, invoke(args(file("rsid\tpval\nrs1\t.5\nrs2\t.1\n"), output, "--kb", "5")));
        assertTrue(messages.toString().contains("SKIP3"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--plink"));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":3"));
        assertFalse(Files.exists(output.resolve("retained.tsv")));
    }

    @Test void invalidOptionsFailBeforeRuntime() throws IOException {
        var input = file("rsid\tpval\nrs1\t.1\n");
        for (var arg : List.of("--kb", "--r2", "--p1", "--timeout-seconds", "--mode")) {
            var output = tmp.resolve("out" + arg);
            assertEquals(2, invoke(args(input, output, arg, "-1")));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
            assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":2"));
            assertFalse(Files.exists(output.resolve("groups.tsv")));
        }
    }

    @Test void helpExistingOutputAndDuplicateOptions() throws IOException {
        assertEquals(0, invoke("--help"));
        assertTrue(messages.toString().contains("0.99"));
        Path input = file("rsid\tpval\nrs1\t.3\n");
        assertEquals(2, invoke(args(input, tmp, "--kb", "10")));
        assertEquals(2, invoke(args(input, tmp.resolve("never"), "--input", "other")));
        assertEquals("rsid\tpval\nrs1\t.3\n", Files.readString(input));
        assertFalse(Files.exists(tmp.resolve("never")));
    }
}

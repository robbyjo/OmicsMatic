/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.genetics.PlinkBedLdClumper;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class PlinkClumpCliTest {
    @TempDir Path tmp;
    private static final int SAME = 0xf0; // 00 00 11 11 in sample order
    private static final int DIFFERENT = 0xcc;
    private static final int[] FOUNDERS = {0, 1, 2, 3};

    private String read(String file) throws IOException {
        return Files.readString(tmp.resolve("out").resolve(file));
    }

    private void panel(String loci, int... calls) throws IOException {
        var bim = new StringBuilder();
        for (String row : loci.split(";")) {
            String[] v = row.split(" ");
            bim.append(v[0]).append(" ").append(v[1]).append(" 0 ").append(v[2]).append(" G A\n");
        }
        Files.writeString(tmp.resolve("panel.bim"), bim);
        var fam = new StringBuilder();
        for (int i = 1; i <= 4; i++) fam.append("f i").append(i).append(" 0 0 0 -9\n");
        fam.append("f child i1 i3 1 -9\n");
        Files.writeString(tmp.resolve("panel.fam"), fam);
        var bytes = new ByteArrayOutputStream();
        bytes.write(new byte[] {0x6c, 0x1b, 1});
        for (int i = 0; i < calls.length; i++) {
            bytes.write(calls[i]);
            bytes.write(i % 2 == 0 ? 0 : 3);
        }
        Files.write(tmp.resolve("panel.bed"), bytes.toByteArray());
    }

    private String run(int expected, String report, String... options) throws IOException {
        var out = tmp.resolve("out");
        var input = tmp.resolve("assoc.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
            stream.write(report.getBytes(StandardCharsets.UTF_8));
        }
        String reports = input.toString();
        if (Files.exists(tmp.resolve("second"))) reports += "," + tmp.resolve("second");
        var args = new ArrayList<>(List.of("--bfile", tmp.resolve("panel").toString(),
                "--input", reports, "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PlinkClumpCli.run(args.toArray(String[]::new), stream, stream), bytes.toString());
        }
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("clumped.tsv")));
            assertFalse(Files.exists(out.resolve("members.tsv")));
            assertFalse(Files.exists(out.resolve("missing-index.tsv")));
            assertTrue(read("WARNINGS.md").contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return bytes.toString(StandardCharsets.UTF_8);
    }

    @Test void includesNonIndexRowsButOnlySecondarySignificantRowsInSp2() throws IOException {
        panel("1 e 99;1 a 100;1 b 101;1 c 102;1 d 103;1 f 104;1 g 105;1 absent 106",
                SAME, SAME, SAME, SAME, SAME, SAME, SAME, SAME);
        run(0, "SNP P\nb .01\nc .001\nd .0001\ne .05\nf .00009\na 0\ng 1\n");
        assertTrue(read("clumped.tsv").contains("1\t1\ta\t100\t0.0\t6\t2\t1\t1\t1\t1\tc(1),d(1),f(1)\n"));
        assertTrue(read("members.tsv").contains("a\te\t1\t99\t0.05\t1.0\t-0.001\tNSIG\tfalse"));
        assertEquals(7, read("members.tsv").lines().count());
        assertFalse(read("members.tsv").contains("absent"));
    }

    @Test void tiesUseBimOrderAndExactWindowEdgeIsOutside() throws IOException {
        panel("1 z 11;1 a 11;1 b 250010;1 c 250011;2 d 11", SAME, SAME, SAME, SAME, SAME);
        run(0, "SNP P\nd .0001\nc .0001\nb .0001\na .0001\nz .0001\n");
        assertEquals(List.of("z", "c", "d"), read("clumped.tsv").lines().skip(1).map(s -> s.split("\t")[2]).toList());
        assertTrue(read("clumped.tsv").contains("a(1),b(1)"));
        assertTrue(read("WARNINGS.md").contains("BIM order"));
    }

    @Test void firstFileEligibilityCountsRepeatedAssociations() throws IOException {
        panel("1 x 10;1 y 13;1 u 16", SAME, SAME, DIFFERENT);
        Files.writeString(tmp.resolve("second"), "rs pv\ny 0\nx 0\nu 1e-8\ny .9\n");
        run(0, "rs pv\nx 0.00008\ny .8\n", "--snp-field", "rs", "--p-field", "pv", "--index-first", "true");
        assertEquals(2, read("clumped.tsv").lines().count());
        assertTrue(read("clumped.tsv").contains("1\t1\tx\t10\t8.0E-5\t4\t2\t0\t0\t0\t2\tx(2),y(2)"));
        assertTrue(read("WARNINGS.md").contains("additional matched rows"));
    }

    @Test void repeatedLeadRowsRetainAllButOneMinimum() throws IOException {
        panel("1 x 10", SAME);
        run(0, "SNP P\nx .00001\nx .00001\nx .02\n");
        assertTrue(read("clumped.tsv").contains("\t2\t0\t1\t0\t0\t1\tx(1)"));
    }

    @Test void overlappingSecondaryCanBelongToBothClumps() throws IOException {
        panel("1 a 10;1 b 810;1 c 1610", SAME, SAME, SAME);
        run(0, "SNP P\na 0\nb .00008\nc .00009\n", "--allow-overlap", "true", "--kb", "1");
        assertEquals(2, read("clumped.tsv").lines().filter(s -> s.endsWith("b(1)")).count());
        assertEquals(3, read("clumped.tsv").lines().count());
    }

    @Test void foundersUseCompletePairsAndFiltersKeepPhysicalOrdinals() throws IOException {
        panel("1 skip 5;1 left 7;1 x 100;1 y 101;1 monomorphic 102", DIFFERENT, SAME, SAME, 0x30, 0);
        Files.writeString(tmp.resolve("ids"), "x\ny\nmonomorphic\n");
        Files.writeString(tmp.resolve("samples"), "f i1\nf i2\nf i3\nf child\n");
        run(0, "SNP P\nskip 0\nleft .9\nx 1e-8\ny .005\nmonomorphic .009\n", "--r2", ".99",
                "--extract", tmp.resolve("ids").toString(), "--keep", tmp.resolve("samples").toString());
        String[] member = read("members.tsv").lines().skip(1).findFirst().orElseThrow().split("\t");
        assertArrayEquals(new String[] {"x", "y", "1", "101", "0.005"}, Arrays.copyOf(member, 5));
        assertEquals(1, Double.parseDouble(member[5]), 1e-14);
        assertTrue(read("WARNINGS.md").contains("Undefined LD"));
        assertEquals("SNP\tP\nskip\t0.0\n", read("missing-index.tsv"));
        assertTrue(read("manifest.yaml").contains("selected_founders"));
    }

    @Test void reportsMissingIDsOnceAndPreservesPrecision() throws IOException {
        panel("1 x 4", SAME);
        run(0, "SNP P\nx 1.234567891e-7\nbad 7e-6\nbad 2e-7\nn NA\nz .5\n");
        assertTrue(read("clumped.tsv").contains("1.234567891E-7"));
        assertEquals("SNP\tP\nbad\t2.0E-7\n", read("missing-index.tsv"));
        assertTrue(read("WARNINGS.md").contains("missing P values"));
    }

    @Test void noEligibleIndexLeavesDiagnosticOnly() throws IOException {
        panel("1 x 4", SAME);
        run(0, "SNP P\nx .7\nmiss 1e-9\n");
        assertTrue(read("WARNINGS.md").contains("No eligible index"));
        assertFalse(Files.exists(tmp.resolve("out/clumped.tsv")));
        assertEquals("SNP\tP\nmiss\t1.0E-9\n", read("missing-index.tsv"));
    }

    @Test void missingRequestedComparisonStopsCleanly() throws IOException {
        panel("1 x 4", SAME);
        assertTrue(run(3, "SNP P\nx 0\n", "--compare-plink",
                tmp.resolve("missing-PLINK").toString()).contains("missing-PLINK"));
    }

    @Test void refusesUnusedTimeout() throws IOException {
        panel("1 x 4", SAME);
        run(2, "SNP P\nx 0\n", "--timeout-seconds", "30");
    }

    @Test void missingPanelIsSkipped() throws IOException {
        assertTrue(run(3, "SNP P\nx .1\n").contains("panel.bed"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"SNP P\nx -1", "SNP P\nx NaN", "SNP P\nx 1.01", "SNP P\nx 1e-400",
            "SNP P\nx a", "SNP P\nx", "SNP P P\nx 0 .3", "SNP VAL\nx .1", "SNP P\nx .001\ny Infinity"})
    void malformedReportFailsWithoutPartialTables(String report) throws IOException {
        panel("1 x 11", SAME);
        run(2, report);
    }

    @ParameterizedTest
    @ValueSource(strings = {"1 x 12;1 y 11", "1 x 11;2 y 13;1 z 14", "1 x 10;1 x 15", "23 x 11;23 y 12"})
    void refusesAmbiguousOrNonDiploidPanels(String loci) throws IOException {
        panel(loci, new int[loci.split(";").length]);
        run(2, "SNP P\nx 0\n");
    }

    @Test void requiresConsistentCutoffs() throws IOException {
        panel("1 x 5", SAME);
        run(2, "SNP P\nx 0\n", "--p1", ".1", "--p2", ".01");
    }

    @Test void invalidWindowFails() throws IOException {
        panel("1 x 5", SAME);
        run(2, "SNP P\nx 0\n", "--kb", "0.0005");
    }

    @Test void thresholdRequiresStrictlyGreaterLD() throws IOException {
        panel("1 x 5;1 y 6", SAME, DIFFERENT);
        run(0, "SNP P\nx 0\ny 1e-8\n", "--r2", "0");
        assertEquals(3, read("clumped.tsv").lines().count());
        assertEquals(1, read("members.tsv").lines().count());
    }

    @Test void undefinedPhaseAndSampleChecks() {
        byte[] heterozygotes = {(byte) 0xaa};
        assertEquals(1, PlinkBedLdClumper.packedFounderRSquared(heterozygotes, heterozygotes, FOUNDERS), 1e-14);
        assertTrue(Double.isNaN(PlinkBedLdClumper.packedFounderRSquared(new byte[]{0x55}, heterozygotes, FOUNDERS)));
        assertThrows(IllegalArgumentException.class, () ->
                PlinkBedLdClumper.packedFounderRSquared(heterozygotes, heterozygotes, new int[] {2,2}));
    }
}

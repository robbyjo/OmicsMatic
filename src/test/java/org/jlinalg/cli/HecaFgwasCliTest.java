/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class HecaFgwasCliTest {
    @TempDir Path tmp;

    private String run(int exit, String... args) {
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            int code = HecaFgwasCli.run(args, log, log);
            var text = buffer.toString(StandardCharsets.UTF_8);
            assertEquals(exit, code, text);
            return text;
        }
    }

    private Path evidence(String table, String features, String build, String prior, int code) throws IOException {
        var input = Files.writeString(tmp.resolve("data"), HecaGwas.HEADER + table);
        var loci = Files.writeString(tmp.resolve("sites"), "feature\tchrom\ttss\n" + features);
        Path dir = Files.createTempDirectory(tmp, "trial").resolve("result");
        String text = run(code, "cis-evidence", "--input", input.toString(), "--tss", loci.toString(),
                "--build", build, "--out", dir.toString(), "--prior-variance", prior, "--decay-bp", "50000");
        if (code != 0) {
            assertTrue(text.contains("FAIL2"), text);
            for (String name : List.of("associations.tsv", "regions.tsv", "work"))
                assertFalse(Files.exists(dir.resolve(name)));
        } else assertTrue(text.contains("Sensitivity analysis"));
        return dir;
    }

    private static String row(int chrom, int pos, double beta) {
        return chrom + "\t" + pos + "\t" + pos + "\tA\tG\t" + beta + "\t0.2\n";
    }

    @Test void helpAndUnknownOperation() {
        String help = run(0, "--help");
        for (var key : List.of("R004", "prepare-gwas", "cis-evidence", "forest", "SKIP3", "FAIL2"))
            assertTrue(help.contains(key));
        assertTrue(run(2, "run-unpublished").contains("FAIL2"));
    }

    @Test void mirroredEdgesAndAbsentChromosomes() throws Exception {
        String rows = row(1, 499999, 2) + row(1, 500000, .2) + row(1, 1000000, .4)
                + row(1, 1500000, .2) + row(1, 1500001, 2) + row(2, 500000, .2);
        Path dir = evidence(rows, "C\t3\t100\nB\t2\t1\nA\t1\t1000000\n", "GRCh38", ".04", 0);
        var result = Files.readAllLines(dir.resolve("regions.tsv"));
        assertTrue(result.get(1).startsWith("A\t1\t1000000\t3\t"));
        double bf = (2 * Math.exp(.25 - 10) + Math.exp(1)) / (Math.sqrt(2) * (1 + 2 * Math.exp(-10)));
        assertEquals(Math.log(bf), Double.parseDouble(result.get(1).split("\t")[4]), 1e-14);
        assertTrue(result.get(2).startsWith("B\t2\t1\t1\t"));
        assertEquals("C\t3\t100\t0\tNA", result.get(3));
        var pairs = Files.readAllLines(dir.resolve("associations.tsv"));
        assertEquals(5, pairs.size());
        assertEquals("-500000", pairs.get(1).split("\t")[4]);
        assertEquals("500000", pairs.get(3).split("\t")[4]);
    }

    @Test void overlappingWindowsAndTiedVariantsRemainDistinct() throws Exception {
        Path dir = evidence(row(1, 300, .2) + row(1, 300, -.2), "b\t1\t301\na\t1\t301\n",
                "GRCh38", ".04", 0);
        var pairs = Files.readAllLines(dir.resolve("associations.tsv"));
        assertEquals(5, pairs.size());
        assertTrue(pairs.get(1).startsWith("b\t"));
        assertTrue(pairs.get(2).startsWith("a\t"));
        assertNotEquals(pairs.get(1).split("\t")[1], pairs.get(3).split("\t")[1]);
        var regions = Files.readAllLines(dir.resolve("regions.tsv"));
        for (int i = 1; i <= 2; i++)
            assertEquals(.25 - .5 * Math.log(2), Double.parseDouble(regions.get(i).split("\t")[4]), 1e-14);
    }

    @Test void largeZStaysOnLogScale() throws Exception {
        assertEquals(2500 - Math.log(2)/2, HecaCisEvidence.logBayes(20, .2, .04), 1e-10);
        assertThrows(IOException.class, () -> HecaCisEvidence.logBayes(1, Double.MIN_VALUE, .04));
    }

    @Test void rejectsAssemblyMismatchesAmbiguousSitesAndUndeclaredWeights() throws IOException {
        String one = row(1, 15, 0);
        evidence(one, "a\t1\t15\n", "GRCh37", ".04", 2);
        evidence(one, "a\t1\t15\n", "GRCh38", "0", 2);
        evidence(one, "a\t1\t15\na\t1\t20\n", "GRCh38", ".04", 2);
        evidence(one, "a\tX\t15\n", "GRCh38", ".04", 2);
        evidence(one, "a\t2\t15\n", "GRCh38", ".04", 2);
    }

    @Test void badLateRecordDiscardsPartialProducts() throws IOException {
        for (var bad : List.of(row(1, 14, 1), "1\t17\t18\tG\tT\t1\t.5\n", "1\t18\t18\tT\tG\t0\t0\n"))
            evidence(row(1, 15, 1) + bad, "a\t1\t15\n", "GRCh38", ".04", 2);
    }

    @Test void missingDataSkipsWithAction() throws IOException {
        Path dir = tmp.resolve("skip");
        String t = run(3, "cis-evidence", "--input", tmp.resolve("missing.tsv").toString(),
                "--tss", "sites", "--build", "GRCh38", "--prior-variance", ".04",
                "--decay-bp", "50000", "--out", dir.toString());
        assertTrue(t.contains("SKIP3") && t.contains("missing.tsv"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dir.resolve("regions.tsv")));
    }
}

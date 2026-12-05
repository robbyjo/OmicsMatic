/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class CredibleSetClppCliTest {
    @TempDir Path tmp;
    private static final String Q = "tissue\tphenotype_id\tcs_id\tvariant_id\tpip\n";
    private static final String F = "trait\tregion\tcs\tchromosome\tposition\tallele1\tallele2\tcs_specific_prob\n";
    private final ByteArrayOutputStream out = new ByteArrayOutputStream();
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();

    private int run(String left, String right) throws Exception {
        Path x = tmp.resolve("x.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(x))) {
            stream.write((Q + left).getBytes(StandardCharsets.UTF_8));
        }
        Path f = tmp.resolve("f.tsv");
        Files.writeString(f, F + right);
        return JLinAlgCli.run(new String[]{"coloc-clpp", "--xqtl", x.toString(), "--finngen", f.toString(),
                "--no-config", "--no-log"}, new PrintStream(out), new PrintStream(err));
    }

    @Test void sumsProductsWithinEachPairAndRequiresStrictDecimalThreshold() throws Exception {
        assertEquals(0, run("A\tgene\t1\tchr1_2_A_C_b38\t0.1\n"
                + "A\tgene\t1\tchr1_3_G_T_b38\t0.25\n"
                + "A\tgene\t2\tchr1_2_A_C_b38\t0.1\n",
                "D\tR\t3\t1\t2\tA\tC\t0.1\nD\tR\t3.0\tchr1\t3\tG\tT\t0.4\n"
                + "D\tR\t3\t1\t2\tC\tA\t0.9\nD\tR\t-1.0\t1\t2\tA\tC\tNA\n"));
        var lines = out.toString(StandardCharsets.UTF_8).lines().toList();
        assertEquals(3, lines.size());
        assertEquals("A\tgene\t1\tD\tR\t3\t2\t0.11\ttrue", lines.get(1));
        assertEquals("A\tgene\t2\tD\tR\t3\t1\t0.01\tfalse", lines.get(2));
        assertTrue(err.toString().contains("1 unassigned"));
    }

    @Test void omitsNonoverlapAndWarnsAboutAlleles() throws Exception {
        assertEquals(0, run("A\tg\t1\tchr1_2_A_G_b38\t0.2\n", "D\tR\t1\t1\t2\tG\tA\t0.3\n"));
        assertEquals(1, out.toString().lines().count());
        assertTrue(err.toString().contains("No shared allele-exact variant"));
    }

    @Test void rejectsDuplicateMembershipWithoutEmittingPartialRows() throws Exception {
        String member = "A\tg\t1\tchr1_2_A_G_b38\t0.4\n";
        assertEquals(2, run(member + member, ""));
        assertTrue(out.toString().isEmpty());
        assertTrue(err.toString().contains("Duplicate variant"));
    }

    @Test void rejectsOutOfRangeProbabilityWithRowLocation() throws Exception {
        assertEquals(2, run("", "D\tR\t2\t1\t123\tC\tG\t1.002\n"));
        assertTrue(out.toString().isEmpty());
        assertTrue(err.toString().contains("f.tsv:2"));
    }
}

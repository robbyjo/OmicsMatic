/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class EcaviarCliTest {
    @TempDir Path dir;
    private static final String AXIS = "rsid chromosome position allele1 allele2\n";
    private static final String Z = "rsid chromosome position allele1 allele2 z\n";
    private static final String POST = "SNP_ID\tProb_in_pCausalSet\tCausal_Post._Prob.\n";
    private Path write(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content);
    }

    @Test void checksEachSignedAxisAndCrossStudyOrder() throws Exception {
        Path z = write("z", Z + "v1 1 19 C T -2\nv2 1 30 A G 3\n");
        Path axis = write("axis", AXIS + "v1 1 19 C T\nv2 1 30 A G\n");
        Path ld = write("ld", "1 -.3\n-.3 1");
        var ordered = EcaviarInputs.study(z, axis, ld, true, dir.resolve("raw.z"), dir.resolve("raw.ld"));
        assertEquals(List.of("v1\t-2.0","v2\t3.0"), Files.readAllLines(dir.resolve("raw.z")));
        assertEquals("1 -.3\n-.3 1\n", Files.readString(dir.resolve("raw.ld")).replace("\r\n", "\n"));
        Files.writeString(axis, AXIS + "v1 1 19 T C\nv2 1 30 A G\n");
        assertThrows(IOException.class, () -> EcaviarInputs.study(z, axis, ld, true, dir.resolve("bad.z"), dir.resolve("bad.ld")));
        assertThrows(IOException.class, () -> EcaviarInputs.sameAxis(ordered, List.of(ordered.get(1), ordered.get(0)), "traits"));
    }

    @Test void originalIdOnlyInputsRejectDuplicatesAndAsymmetricLd() throws Exception {
        Path z = write("z", "v1 -0.5\nv2 3\n");
        Path ids = write("ids", "v1\nv2\n");
        Path ld = write("ld", "1 .4\n.3 1\n");
        assertThrows(IOException.class, () -> EcaviarInputs.study(z, ids, ld, false, dir.resolve("raw.z"), dir.resolve("raw.ld")));
        Files.writeString(ld, "1 .4\n.4 1\n");
        assertEquals(2, EcaviarInputs.study(z, ids, ld, false, dir.resolve("raw.z"), dir.resolve("raw.ld")).size());
        Files.writeString(z, "v1 -0.5\nv1 3\n");
        assertThrows(IOException.class, () -> EcaviarInputs.study(z, ids, ld, false, dir.resolve("raw.z"), dir.resolve("raw.ld")));
    }

    @Test void reportsIndefiniteSignedLdWithoutChangingIt() throws Exception {
        String original = "1 .9 .9\n.9 1 -.9\n.9 -.9 1\n";
        Path ld = write("indefinite.ld", original);
        var warnings = new ArrayList<String>();
        var diagnostic = EcaviarInputs.spectrum(ld, 3, "gwas", warnings);
        assertEquals(1L, diagnostic.get("eigenvalues_below_minus_1e_7"));
        assertEquals(-0.8, (Double) diagnostic.get("minimum_eigenvalue"), 1e-12);
        assertFalse(warnings.isEmpty());
        assertEquals(original, Files.readString(ld));
    }

    @Test void summarizesMarginalProductsSetOverlapAndAllTies() throws Exception {
        var ids = List.of("v1", "v2");
        write("ecaviar_1_post", POST + "v1 .333333 .2\nv2 .666667 .4\n");
        write("ecaviar_2_post", POST + "v1 .666667 .4\nv2 .333333 .2\n");
        String col = "SNP_ID\tProb_in_pCausalSet\tCLPP\n";
        write("ecaviar_col", col + "v1 .5 .08\nv2 .5 .08\n");
        write("ecaviar_1_set", "v2\n");
        write("ecaviar_2_set", "v1\nv2\n");
        for (int n = 1; n <= 2; n++) {
            write("ecaviar_" + n + "_hist", ".3 .4 .3 ");
            write("ecaviar_" + n + ".log", "0.001\n");
        }
        write("ecaviar_1_hist", ".1 .3 .35 ");
        var warnings = new ArrayList<String>();
        EcaviarResults.summarize(dir, ids, 2, warnings);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("sums to 0.75")));
        assertEquals(".1 .3 .35 ", Files.readString(dir.resolve("ecaviar_1_hist")));
        assertTrue(Files.readString(dir.resolve("locus-summary.tsv")).endsWith("2\t1\t2\t1\t0.08\t2\n"));
        assertEquals("v2\ttrue\ttrue\ttrue\t0.08\ttrue", Files.readAllLines(dir.resolve("locus-variants.tsv")).get(2));
        write("ecaviar_col", col + "v1 .5 .09\nv2 .5 .08\n");
        assertThrows(IOException.class, () -> EcaviarResults.summarize(dir, ids, 2, warnings));
        write("ecaviar_col", col + "v1 .5 .08\n");
        assertThrows(IOException.class, () -> EcaviarResults.summarize(dir, ids, 2, warnings));
    }

    @Test void unavailableRuntimePublishesAnActionableSkip() throws Exception {
        var stream = new ByteArrayOutputStream();
        Path output = dir.resolve("out");
        try (var log = new PrintStream(stream)) {
            int exit = JLinAlgCli.run(new String[]{"ecaviar", "--no-config", "--gwas-z", "g", "--gwas-ld", "l",
                    "--gwas-ld-variants", "ga", "--qtl-z", "q", "--qtl-ld", "ql", "--qtl-ld-variants", "qa",
                    "--executable", dir.resolve("absent").toString(), "--out", output.toString()}, log, log);
            assertEquals(3, exit, stream::toString);
        }
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("install.py"));
        assertFalse(Files.exists(output.resolve("results")));
    }
}

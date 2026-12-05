/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class IsoTwasStagewiseTest {
    @TempDir Path dir;

    @Test void confirmsInOriginalOrderAndPreservesTheThresholdAndSingletonRule() {
        assertArrayEquals(new double[]{1, 0.02, 0.04, 0.04},
                IsoTwasStagewise.confirm(new double[]{0.901, 0.02 / 3, 0.02, 0.04 / 3}, 0.04), 1e-15);
        assertArrayEquals(new double[]{0.0}, IsoTwasStagewise.confirm(new double[]{1.0}, 0.0));
        assertArrayEquals(new double[]{0.02, 0.02, 0.02},
                IsoTwasStagewise.confirm(new double[]{0.01, 0.01, 0.01}, 0.02));
    }

    @Test void rFdrUsesCompleteFamilyAndRestoresOrder() {
        assertArrayEquals(new double[]{0.2, 0.004, 0.04, 0.04},
                IsoTwasStagewise.adjustFdr(new double[]{0.2, 0.001, 0.03, 0.02}), 1e-15);
        assertArrayEquals(new double[]{0.05}, IsoTwasStagewise.adjustFdr(new double[]{0.05}));
    }

    @Test void componentsAcceptsBurdenHeaderAndReportsOriginalEndPointWarnings() throws Exception {
        Path in = dir.resolve("in.tsv"), result = dir.resolve("components");
        Files.writeString(in, "Gene\tFeature\tZ\nA\tt2\tInf\nB\tt1\t0\nA\tt3\t-1.4\n");
        assertEquals(0, run(in, result, "components", "Z"));
        List<String> rows = Files.readAllLines(result.resolve("transcripts.tsv"));
        assertTrue(rows.get(1).startsWith("A\tt2\t0.0\t0.0"));
        assertEquals("B\tt1\t1.0\t0.0\tNA", rows.get(2));
        assertTrue(rows.get(3).startsWith("A\tt3\t"));
        String warnings = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("exactly 0") && warnings.contains("exactly 1"));
    }

    @Test void manuscriptWorkflowGatesTheSameGeneSingletonAfterCorrection() throws Exception {
        Path in = dir.resolve("in.tsv"), result = dir.resolve("paper");
        Files.writeString(in, "Gene\tTranscript\tP\tpermute.P\nA\ta\t0.001\t0.001\nB\tb\t0.70\t0.001\nC\tc1\t0.001\t0.05\nC\tc2\t0.901\t0.0001\n");
        assertEquals(0, run(in, result, "p108-fdr", "P"));
        var genes = Files.readAllLines(result.resolve("genes.tsv"));
        assertEquals(4, genes.size());
        assertEquals(0.05 * 2 / 3, Double.parseDouble(genes.get(1).split("\t")[5]));
        assertEquals("false", genes.get(2).split("\t")[4]);
        var rows = Files.readAllLines(result.resolve("transcripts.tsv"));
        assertEquals("A\ta\t0.001\t0.0\ttrue", rows.get(1));
        assertEquals("B\tb\t0.7\t1.0\tfalse", rows.get(2));
        assertTrue(rows.get(3).endsWith("\tfalse"));
    }

    @Test void mixedEndpointsDuplicatePaperTranscriptsAndMissingProbabilitiesLeaveNoResults() throws Exception {
        int caseNumber = 0;
        for (String rows : List.of("A\tt1\t0\nA\tt2\t1\n", "A\tt1\t0.2\nB\tt1\t0.4\n", "A\tt1\tNA\n")) {
            Path in = dir.resolve("in" + caseNumber), result = dir.resolve("reject" + caseNumber++);
            Files.writeString(in, "Gene\tFeature\tP\n" + rows);
            assertEquals(2, run(in, result, "p108-fdr", "P"));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(result.resolve("genes.tsv")));
            assertFalse(Files.exists(result.resolve("transcripts.tsv")));
        }
    }

    private static int run(Path in, Path out, String workflow, String mode) {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return IsoTwasStagewise.run(new String[]{"--input", in.toString(), "--out", out.toString(),
                    "--workflow", workflow, "--mode", mode}, stream, stream);
        }
    }
}

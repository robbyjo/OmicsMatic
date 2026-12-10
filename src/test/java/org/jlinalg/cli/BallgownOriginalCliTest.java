/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BallgownOriginalCliTest {
    @TempDir Path root;

    private int run(String op, String output, String... extra) throws Exception {
        var args = new ArrayList<>(List.of("--samples", root.resolve("samples.tsv").toString(),
                "--out", root.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return BallgownOriginalCli.run(op, args.toArray(String[]::new), stream, stream);
        }
    }

    private Path sampleDirectory() throws Exception {
        Files.writeString(root.resolve("samples.tsv"), "sample\tdirectory\nCase 1\tctab\n");
        return Files.createDirectory(root.resolve("ctab"));
    }

    @Test void validatesOriginalFeatureAndTestContracts() throws Exception {
        assertEquals(2, run("expression-original", "measure", "--feature", "gene", "--measure", "cov"));
        assertEquals(2, run("expression-original", "wrong", "--log", "false"));
        assertEquals(2, run("stattest-original", "variance", "--feature", "exon", "--measure", "mcov_sd"));
        assertEquals(2, run("stattest-original", "spline", "--type", "continuous", "--reference", "case"));
        assertEquals(2, run("stattest-original", "df", "--df", "2"));
    }

    @Test void rejectsInvalidVarianceCutoffsAndKeepsFilteringSpecificToModels() throws Exception {
        sampleDirectory();
        Path pheno = Files.writeString(root.resolve("phenotypes.tsv"), "sample\tcondition\nCase 1\ta\n");
        for (String cutoff : List.of("-1", "NaN", "Infinity", "word"))
            assertEquals(2, run("stattest-original", "bad-" + cutoff, "--phenotypes", pheno.toString(),
                    "--covariate", "condition", "--min-transcript-fpkm-variance", cutoff));
        assertEquals(2, run("expression-original", "accessor", "--min-transcript-fpkm-variance", "1"));
    }

    @Test void missingSourceTablesHaveActionableFailureAndNoPartialExpression() throws Exception {
        sampleDirectory();
        assertEquals(2, run("expression-original", "absent"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("e_data.ctab"));
        assertFalse(Files.exists(root.resolve("absent/expression.tsv")));
    }

    @Test void unavailableRuntimeOrLibraryHasRecoveryAndPreservesInputs() throws Exception {
        Path dir = sampleDirectory();
        for (String f : List.of("e_data.ctab","i_data.ctab","t_data.ctab","e2t.ctab","i2t.ctab"))
            Files.writeString(dir.resolve(f), "header\n");
        assertEquals(3, run("expression-original", "runtime", "--rscript", root.resolve("no-rscript").toString()));
        assertTrue(Files.readString(root.resolve("runtime/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("runtime/expression.tsv")));
        assertEquals("header\n", Files.readString(dir.resolve("t_data.ctab")));
        assertEquals(3, run("expression-original", "library", "--r-library", root.resolve("no-library").toString()));
    }

    @Test void packagedBridgeUsesTheOriginalExpressionAndModelMethods() throws Exception {
        try (var input = getClass().getResourceAsStream("/org/jlinalg/cli/ballgown/original.R")) {
            assertNotNull(input);
            var r = new String(input.readAllBytes(), StandardCharsets.UTF_8);
            for (String method : List.of("ballgown", "texpr", "gexpr", "iexpr", "eexpr", "stattest"))
                assertTrue(r.contains("ballgown::" + method + "("));
        }
    }
}

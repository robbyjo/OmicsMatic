/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GctbRcAuditTest {
    @TempDir Path root;

    private Path inputs() throws IOException {
        Path input = root.resolve("inputs");
        Files.createDirectories(input.resolve("ld"));
        Files.writeString(input.resolve("ld/snp.info"), "Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block\n"
                + "22 rs131538 0 0 16871137 A G 0.066138 378 1563\n");
        Files.writeString(input.resolve("gwas.ma"), "SNP A1 A2 freq b se p N\nrs131538 G A 0.93 0.12 0.1 0.28 378\n");
        Files.writeString(input.resolve("annotations.tsv"), "SNP Intercept Anno\nrs131538 1 0\n");
        return input;
    }

    @Test void acceptsReversedSummaryAllelesAndRequiresAnnotationMembership() throws Exception {
        Path input = inputs();
        GctbRcAudit.preflight(input);
        Files.writeString(input.resolve("annotations.tsv"), "SNP Intercept Anno\nmissing 1 0\n");
        assertThrows(GctbWorkflowRuntime.Unavailable.class, () -> GctbRcAudit.preflight(input));
    }

    @Test void rejectsReorderedColumnsAndNonfiniteEffect() throws Exception {
        Path input = inputs();
        Path gwas = input.resolve("gwas.ma");
        String orig = Files.readString(gwas);
        Files.writeString(gwas, orig.replace("freq b", "b freq"));
        assertThrows(IOException.class, () -> GctbRcAudit.preflight(input));
        Files.writeString(gwas, orig.replace("0.12", "NaN"));
        assertThrows(IOException.class, () -> GctbRcAudit.preflight(input));
    }

    @Test void zeroPrintedEffectCanHaveNonzeroPosteriorInclusion() throws Exception {
        inputs();
        Path fit = Files.createDirectory(root.resolve("worker")).resolve("fit.snpRes");
        String row = "Index Name Chrom Position A1 A2 A1Frq A1Effect SE VarExplained PEP Pi1 Pi2 Pi3 Pi4 Pi5 PIP\n"
                + "1 rs131538 22 16871137 G A 0.066138 -0.000000 0.000000 0.0 0.0 0.996884 0.003093 0.0 0.0 0.000023 0.00311589\n";
        Files.writeString(fit, row);
        // The original tutorial row passes the SNP audit before the intentionally absent parameter tables.
        assertThrows(java.nio.file.NoSuchFileException.class, () -> GctbRcAudit.check(root, true));
        Files.writeString(fit, row.replace("0.00311589", "0.0"));
        assertTrue(assertThrows(IOException.class, () -> GctbRcAudit.check(root, true)).getMessage().contains("Mixture probabilities"));
    }
}

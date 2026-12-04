/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EasyQcCliTest {
    @TempDir Path root;
    @Test void reportsTwoSidedLogTailBeyondDoubleProbabilityRange() {
        assertEquals(349.1359764636819,EasyQcDiagnostics.minusLog10Wald(4,0.1),1e-10);
        assertEquals(0,EasyQcDiagnostics.minusLog10Wald(0,0.1),1e-14);
    }
    private int invoke(String build) throws Exception {
        Files.writeString(root.resolve("gwas.tsv"),"placeholder");
        Files.writeString(root.resolve("ref.tsv"),"placeholder");
        Path study=Files.writeString(root.resolve("studies.tsv"),"study\tinput\treference\tbuild\treference_build\tn\n"+
            "test\tgwas.tsv\tref.tsv\tGRCh37\t"+build+"\t100\n");
        return EasyQcCli.run(new String[]{"--profile","P150","--studies",study.toString(),"--out",root.resolve("out").toString(),
            "--rscript",root.resolve("absent-Rscript").toString()},System.out,System.err);
    }
    @Test void mismatchedCoordinateBuildFailsBeforeRunningR() throws Exception {
        assertEquals(2,invoke("GRCh38"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Incompatible study"));
        assertFalse(Files.exists(root.resolve("out/se-n.tsv")));
    }
    @Test void missingExecutableIsAnActionableSkip() throws Exception {
        assertEquals(3,invoke("GRCh37"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Install EasyQC 23.8"));
        assertFalse(Files.exists(root.resolve("out/se-n.tsv")));
    }
}

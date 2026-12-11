/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MondrianUpstreamTest {
    @TempDir Path dir;

    @Test void missingSiblingImportHasRecoveryInstructionsAndNoScientificProducts() throws Exception {
        Path wdl = Files.createDirectories(dir.resolve("src/mondrian")).resolve("alignment.wdl");
        Files.writeString(wdl,"version 1.0\nimport \"imports/missing.wdl\" as original\n");
        Path out = dir.resolve("result");
        Path config = Files.writeString(dir.resolve("cromwell.conf"),"backend.default = Local\n");
        int rc = JLinAlgCli.run(new String[]{"mondrian","run","--no-config","--no-log","--backend-config",config.toString(),
                "--workflow","alignment","--source-dir",
                dir.resolve("src").toString(),"--out",out.toString()},System.out,System.err);
        assertEquals(3,rc);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("restore_wdls.py"));
        assertFalse(Files.exists(out.resolve("products")));
        assertFalse(Files.exists(out.resolve("work")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
    }
    @Test void unknownWorkflowIsAnInputErrorAndLeavesAnExistingOutputIntact() throws Exception {
        Path out = dir.resolve("result");
        String[] args = {"run","--workflow","other","--out",out.toString()};
        assertEquals(2,MondrianCli.run(args,System.out,System.err));
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("failed"));
        assertEquals(2,MondrianCli.run(args,System.out,System.err));
        assertEquals(status,Files.readString(out.resolve("analysis-status.json")));
    }
}

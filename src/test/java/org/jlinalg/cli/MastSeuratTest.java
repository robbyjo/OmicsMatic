/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MastSeuratTest {
    @TempDir Path dir;

    private int invoke(Path object, String option, String value) {
        return MastCli.run(new String[]{"markers-original", "--object", object.toString(), "--ident-1", "A",
                option, value, "--rscript", dir.resolve("absent-rscript").toString(),
                "--out", dir.resolve("result").toString()}, System.out, System.err);
    }

    @Test void rejectsMalformedLatentNamesBeforeRuntime() throws Exception {
        Path object = Files.writeString(dir.resolve("example.rds"), "fixture");
        assertEquals(2, invoke(object, "--latent", "batch + donor"));
        assertFalse(Files.exists(dir.resolve("result/markers.tsv")));
    }

    @Test void reportsMissingRuntimeForUnfilteredMarkerRequest() throws Exception {
        Path object = Files.writeString(dir.resolve("example.rds"), "fixture");
        assertEquals(3, invoke(object, "--logfc-threshold", "-Inf"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("result/markers.tsv")));
    }
}

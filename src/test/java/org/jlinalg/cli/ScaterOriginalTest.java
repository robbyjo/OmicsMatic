/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScaterOriginalTest {
    @TempDir Path temp;

    int run(String... options) {
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of("--out",temp.resolve("result").toString()));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return ScaterOriginal.run(args.toArray(String[]::new), stream, stream);
        }
    }
    @Test void helpIdentifiesBothRoutesAndShippedWorker() throws Exception {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(0,ScaterOriginal.run(new String[]{"umap-original","--help"},stream,stream));
        }
        assertTrue(bytes.toString().contains("--dimred"));
        assertTrue(bytes.toString().contains("pca-original"));
        try (var worker = ScaterOriginal.class.getResourceAsStream(ScaterOriginal.RESOURCE)) {
            assertNotNull(worker);
            assertTrue(worker.readAllBytes().length > 0);
        }
    }
    @Test void missingSceSkipsWithAction() throws Exception {
        assertEquals(3,run("pca-original","--sce",temp.resolve("missing.rds").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Restore the readable --sce"));
        assertFalse(Files.exists(temp.resolve("result/embedding.tsv")));
    }
    @Test void missingInterpreterIsActionable() throws Exception {
        Path input = Files.createFile(temp.resolve("input.rds"));
        assertEquals(3,run("umap-original","--sce",input.toString(),"--rscript",temp.resolve("missing").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--rscript"));
    }
    @Test void rejectsAmbiguousUmapInput() throws Exception {
        assertEquals(2,run("umap-original","--dimred","PCA","--features","genes"));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Choose --dimred"));
    }
    @Test void zeroThreadsFailsBeforeLaunchingR() throws Exception {
        assertEquals(2,run("umap-original","--threads","0","--sce","unused"));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("threads must be in"));
    }
    @Test void rejectsInvalidOptionForMethod() {
        assertEquals(2,run("pca-original","--neighbors","8"));
    }
}

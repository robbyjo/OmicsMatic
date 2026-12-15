/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class DecouplerActivityTest {
    @TempDir Path temp;

    @Test void rejectsInvalidOperationAndBatchSizeBeforeStartingPython() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        for (String invalid : new String[]{"0","-1","abc"})
            assertThrows(IllegalArgumentException.class, () -> DecouplerActivity.run("ulm",
                    Map.of("batch-size", invalid), dir, new LinkedHashMap<>(), new ArrayList<>()));
        assertThrows(IllegalArgumentException.class, () -> DecouplerActivity.run("other",
                Map.of(), dir, new LinkedHashMap<>(), new ArrayList<>()));
        try (var paths = Files.list(dir)) { assertEquals(0, paths.count()); }
    }

    @Test void unavailablePythonHasARecoveryMessageAndLeavesNoPublishedProducts() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        Path matrix = Files.writeString(temp.resolve("matrix.tsv"), "id\tgene1\nobs\t2\n");
        Path network = Files.writeString(temp.resolve("network.tsv"), "source\ttarget\tweight\nr\tgene1\t1\n");
        var manifest = new LinkedHashMap<String,Object>();
        var unavailable = assertThrows(VariantScoreAnalysis.Unavailable.class, () -> DecouplerActivity.run("mlm",
                Map.of("matrix", matrix.toString(), "network", network.toString(),
                       "python", temp.resolve("missing Python executable").toString()), dir, manifest, new ArrayList<>()));
        assertTrue(unavailable.getMessage().contains("--python"));
        assertEquals(FollowupSupport.hash(matrix), manifest.get("matrix_sha256"));
        assertEquals(FollowupSupport.hash(network), manifest.get("network_sha256"));
        try (var paths = Files.list(dir)) { assertEquals(0, paths.count()); }
    }

    @Test void missingRequiredNetworkPreservesMatrix() throws Exception {
        Path dir = Files.createDirectory(temp.resolve("work"));
        Path matrix = Files.writeString(temp.resolve("matrix.tsv"), "id\tgene1\nobs\t2\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> DecouplerActivity.run("ulm",
                Map.of("matrix", matrix.toString(),"network",temp.resolve("absent").toString()),
                dir,new LinkedHashMap<>(),new ArrayList<>()));
        assertEquals("id\tgene1\nobs\t2\n",Files.readString(matrix));
    }
}

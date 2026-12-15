/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MastOriginalTest {
    @TempDir Path temp;

    @Test void forwardsTheDesignAsDataAndPreservesFactorLabels() throws Exception {
        var q = MastOriginal.request(Map.of("covariates", "group,age (years)", "factors", "group",
                "reference-levels", "group=control + 1", "test", "groupcase=2"));
        assertEquals(List.of("group", "age (years)"), q.get("covariates"));
        assertEquals(Map.of("group", "control + 1"), q.get("references"));
        assertEquals("groupcase=2", q.get("test"));
        assertEquals("coefficient", q.get("test_type"));
        assertEquals("log", q.get("scale"));
        assertEquals("none", q.get("detection_rate"));
        assertEquals("bayesglm", q.get("method"));
        assertEquals(true, q.get("ebayes"));
    }

    @Test void acceptsPrespecifiedTermAndExplicitRawCounts() throws Exception {
        var q = MastOriginal.request(Map.of("covariates", "condition", "factors", "condition",
                "test", "condition", "test-type", "term", "scale", "counts", "detection-rate", "scaled",
                "method", "glm", "ebayes", "false", "expected-version", "1.21.3"));
        assertEquals("term", q.get("test_type"));
        assertEquals("scaled", q.get("detection_rate"));
        assertEquals(false, q.get("ebayes"));
    }

    @Test void rejectsAmbiguousOrUnsupportedModelsBeforeLaunchingR() {
        assertThrows(IOException.class, () -> MastOriginal.request(Map.of("covariates", "group,group", "test", "group")));
        assertThrows(IOException.class, () -> MastOriginal.request(Map.of("covariates", "age", "factors", "sex", "test", "age")));
        assertThrows(IOException.class, () -> MastOriginal.request(Map.of("covariates", "age", "reference-levels", "age=1", "test", "age")));
        assertThrows(IOException.class, () -> MastOriginal.request(Map.of("covariates", "age", "method", "glmer", "test", "age")));
        assertThrows(IOException.class, () -> MastOriginal.request(Map.of("covariates", "age", "scale", "cpm", "test", "age")));
    }

    @Test void missingRuntimeReturnsActionAndRetiresTransientFiles() throws Exception {
        Path assay = Files.writeString(temp.resolve("assay.tsv"), "gene\tc1\tc2\ng1\t0\t1\n");
        Path cells = Files.writeString(temp.resolve("cells.tsv"), "cell\tgroup\nc2\t1\nc1\t0\n");
        var opts = Map.of("assay", assay.toString(), "cells", cells.toString(), "covariates", "group",
                "test", "group", "rscript", temp.resolve("absent-Rscript").toString());
        var ex = assertThrows(VariantScoreAnalysis.Unavailable.class,
                () -> MastOriginal.run(opts, temp, new LinkedHashMap<>(), new ArrayList<>()));
        assertTrue(ex.getMessage().contains("Cannot start"));
        assertFalse(Files.exists(temp.resolve("worker.R")));
        assertFalse(Files.exists(temp.resolve("request.json")));
    }
}

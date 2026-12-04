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

class InferCnvCliTest {
    @TempDir Path dir;
    private int run(String name, String... options) throws Exception {
        var args = new ArrayList<>(List.of("infercnv", "--out", dir.resolve(name).toString(),
                "--rscript", dir.resolve("missing-Rscript").toString()));
        for (String key : List.of("counts", "annotations", "gene-order")) {
            Path file = Files.writeString(dir.resolve(key + ".tsv"), key + "\n");
            args.addAll(List.of("--" + key, file.toString()));
        }
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void dispatchesAndDocumentsOriginalDefaults() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"infercnv", "--help"}, out, out));
        }
        assertTrue(bytes.toString().contains("Both editions default to HMM off"));
    }

    @Test void missingHistoricalRuntimeIsActionableAndDestinationIsPreserved() throws Exception {
        Path refs = Files.writeString(dir.resolve("references"), "normal\n");
        String[] args = {"--reference-groups", refs.toString(), "--edition", "1.3.3", "--hmm", "true"};
        assertEquals(3, run("case", args));
        Path notice = dir.resolve("case/WARNINGS.md");
        String prior = Files.readString(notice);
        assertTrue(prior.contains("SKIPPED.") && prior.contains("1.3.3") && prior.contains("--rscript"));
        assertFalse(Files.exists(dir.resolve("case/results")));
        String manifest = Files.readString(dir.resolve("case/manifest.yaml"));
        assertTrue(manifest.contains(FollowupSupport.hash(refs)));
        assertTrue(manifest.contains(FollowupSupport.hash(dir.resolve("gene-order.tsv"))));
        assertEquals(2, run("case", args));
        assertEquals(prior, Files.readString(notice));
    }

    @Test void requiresAnExplicitBaselineAndCountsAxes() throws Exception {
        assertEquals(2, run("none"));
        assertEquals(2, run("both", "--reference-groups", "r", "--all-cells-reference", "true"));
        assertEquals(2, run("sparse", "--all-cells-reference", "true", "--format", "mtx"));
        assertTrue(Files.readString(dir.resolve("sparse/WARNINGS.md")).contains("--features"));
        assertEquals(2, run("dense", "--all-cells-reference", "true", "--cells", "a"));
        assertEquals(3, run("all", "--all-cells-reference", "true"));
    }

    @Test void surfacesOriginalWarningsEvenWhenRDidNotRaiseACondition() throws Exception {
        Files.writeString(dir.resolve("infercnv.log"), "INFO [t] diagnostic\nWARN [t1] sample group warning\nWARN [t2] sample group warning\n");
        InferCnvCli.promoteLoggedWarnings(dir);
        String notice = Files.readString(dir.resolve("WARNINGS.md"));
        assertEquals(notice.indexOf("sample group warning"), notice.lastIndexOf("sample group warning"));
        assertTrue(notice.contains("sample group warning"));
        assertFalse(notice.contains("INFO"));
    }

    @Test void lateFailureRetainsPartialNativeOutputAndKeepsItsFailedStatus() throws Exception {
        Path upstream = Files.createDirectories(dir.resolve("work/results/upstream"));
        Files.writeString(upstream.resolve("regions.dat"), "id\n1\n");
        Files.writeString(dir.resolve("WARNINGS.md"), "ERROR. Bayesian step failed.\n");
        var manifest = new java.util.LinkedHashMap<String,Object>();
        manifest.put("analysis_status", "failed");
        InferCnvCli.retainIncomplete(upstream, dir, manifest);
        assertEquals("failed", manifest.get("analysis_status"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Downstream filtering"));
        assertEquals("id\n1\n", Files.readString(dir.resolve("incomplete-upstream/regions.dat")));
        assertFalse(Files.exists(dir.resolve("results")));
    }

    @Test void prefersTheHistoricalRuntimeForLegacyAndHonorsExplicitOverrides() throws Exception {
        Path older = dir.resolve("1.3.3-r40/bin/Rscript");
        Files.createDirectories(older.getParent());
        Files.createFile(older);
        assertTrue(older.toFile().setExecutable(true) || Files.isExecutable(older));
        assertEquals(older.toString(), InferCnvCli.selectRscript(java.util.Map.of(), dir, "1.3.3"));
        assertEquals("Rscript", InferCnvCli.selectRscript(java.util.Map.of(), dir, "1.14.2"));
        assertEquals("custom-R", InferCnvCli.selectRscript(java.util.Map.of("rscript", "custom-R"), dir, "1.3.3"));
    }

    @Test void rejectsBadScientificOptionsBeforeRuntimeResolution() throws Exception {
        assertEquals(2, run("release", "--all-cells-reference", "true", "--edition", "latest"));
        assertEquals(2, run("hmm", "--all-cells-reference", "true", "--hmm", "yes"));
        assertEquals(2, run("p", "--all-cells-reference", "true", "--bayes-max-p-normal", "1.1"));
        assertEquals(2, run("n", "--all-cells-reference", "true", "--threads", "0"));
    }
}
